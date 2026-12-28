# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

module Critical_Energy

using StaticArrays
using LinearAlgebra: mul!, dot
using Polyester: @batch

using ......Data_Manager
using ......PeriLabExceptions: @abort
using ......Helpers: MINBATCH,
                     rotate,
                     fastdot,
                     div_in_place!,
                     mul_in_place!,
                     with_dof

export compute_model
export init_model
export fields_for_local_synchronization

using ......ParameterSpec: @params, register_damage
using ..Damage: with_critical_value, init_inverse_bond_id, COMPRESSION_MODES,
                BOND_DEFORMATION_MODES, node_rotation,
                polar_rotation, transverse
@params "Breaks a bond once its energy exceeds the critical energy release rate" struct CriticalEnergyParams
    "How a shortened bond counts: full (as a stretched one), none (skipped) or shear (only the part of its deformation transverse to the bond)"
    compression::String = opt("Compression"; default = "none", allowed = COMPRESSION_MODES)
    "Out-of-plane thickness of a 2D model, used to convert the energy release rate to a bond energy"
    thickness::Float64 = opt("Thickness"; default = 1.0, min = 0, quantity = :length)
    "Bond deformation that enters the bond energy: full (deformed minus undeformed bond) or no rotation (without the rigid rotation of the node's neighborhood, the polar decomposition of its deformation gradient, so that rotating a stressed body adds no bond energy; needs a deformation gradient, i.e. a correspondence material)"
    bond_deformation::String = opt("Bond Deformation"; default = "full",
                                   allowed = BOND_DEFORMATION_MODES)
    "Evaluate only bonds between different blocks, with their Interblock Critical Value; bonds within a block are never evaluated nor broken. Needs Interblock Damage"
    only_interblock::Bool = opt("Only Interblock Bonds"; default = false)
    "Energy of a bond: end point (half the product of the current force and deformation, exact for proportional loading) or path (work done along the deformation path, needed for inelastic materials)"
    bond_energy::String = opt("Bond Energy"; default = "end point",
                              allowed = ["end point", "path"])
end
__init__() = register_damage("Critical Energy", CriticalEnergyParams)

"""
    compute_model(nodes, p, damage, block, time, dt)

Calculates the elastic energy of each bond and compares it to a critical one. If it is exceeded, the bond damage value is set to zero.
[WillbergC2019](@cite), [FosterJT2011](@cite)

# Arguments
- `nodes::AbstractVector{Int64}`: List of block nodes.
- `p::CriticalEnergyParams`: The model parameters.
- `damage::BlockDamage`: The typed damage model of the block (`damage.base`: Critical Value, Interblock Damage).
- `block::Int64`: Block number.
- `time::Float64`: The current time.
- `dt::Float64`: The current time step.
"""
function compute_model(nodes::AbstractVector{Int64}, p::CriticalEnergyParams, damage,
                       block::Int64, time::Float64, dt::Float64)
    tension = p.compression == "none"
    shear = p.compression == "shear"
    no_rotation = p.bond_deformation == "no rotation"
    if no_rotation && !Data_Manager.has_key("Deformation Gradient")
        @abort "Critical Energy: Bond Deformation: no rotation needs the Deformation Gradient (a correspondence material in the block)"
    end
    # typed: a small union, so the call below is split at compile time, not dispatched at runtime
    F = no_rotation ?
        Data_Manager.get_field("Deformation Gradient")::NodeTensorField{Float64} : nothing
    interblock = p.only_interblock ?
                 (node = Data_Manager.get_field("Interblock Bond Node")::NodeScalarField{Bool},
                  block = Data_Manager.get_field("Block_Id")::NodeScalarField{Int64}) :
                 nothing
    path = p.bond_energy == "path" ? path_fields() : nothing
    return critical_energy_barrier!(nodes, tension, shear, F, interblock, damage, block,
                                    path)
end

# function barrier: `F` and `interblock` (each nothing or fields) are concrete here, so the
# closure is; built in compute_model it would capture the unions
function critical_energy_barrier!(nodes::AbstractVector{Int64}, tension::Bool,
                                  shear::Bool, F::G, interblock::I, damage,
                                  block::Int64, path = nothing) where {G,I}
    return with_critical_value(crit_of -> _critical_energy!(nodes, tension, shear, crit_of,
                                                            F, interblock, path),
                               damage.base.critical_value,
                               damage.base.interblock_damage !== nothing, block;
                               bonding_exponent = damage.base.interlayer_bonding ? 2 : 0)
end

# function barrier: `crit_of` has a concrete closure type here, the dof becomes `D`
function _critical_energy!(nodes::AbstractVector{Int64}, tension::Bool, shear::Bool,
                           crit_of::F, deformation_gradient, interblock = nothing,
                           path = nothing) where {F}
    with_dof(D -> _critical_energy!(nodes, tension, shear, crit_of, deformation_gradient,
                                    interblock, D, path))
end

# N and NP1 of the bond work and of the force and deformation it was integrated to. From N to NP1
# only, so a step that is evaluated repeatedly (static solver) does not add up its iterations.
function path_fields()
    return (work = (Data_Manager.get_field("Bond Work", "N"),
                    Data_Manager.get_field("Bond Work", "NP1")),
            force = (Data_Manager.get_field("Bond Work Force", "N"),
                     Data_Manager.get_field("Bond Work Force", "NP1")),
            deformation = (Data_Manager.get_field("Bond Work Deformation", "N"),
                           Data_Manager.get_field("Bond Work Deformation", "NP1")))
end

# work of one half bond at NP1 (trapezoidal rule) in the frame that rotates with the node; a skipped
# (compressed) bond does no work, but its force and deformation are kept for the next step
bond_path_work!(::Nothing, iID, jID, R, force, deformation, n, skipped, transversal) = 0.0
function bond_path_work!(path, iID, jID, R, force, deformation, n, skipped, transversal)
    f = R' * force
    u = R' * deformation
    path.force[2][iID][jID] = f
    path.deformation[2][iID][jID] = u
    mean_force = 0.5 * (path.force[1][iID][jID] + f)
    transversal && (mean_force = transverse(mean_force, R' * n))
    work = path.work[1][iID][jID]
    skipped || (work += 0.5 * dot(mean_force, u - path.deformation[1][iID][jID]))
    path.work[2][iID][jID] = work
    return work
end

# Only Interblock Bonds: skip nodes without a bond to another block and bonds within a block
skip_node(::Nothing, iID) = false
skip_node(interblock, iID) = !interblock.node[iID]
same_block(::Nothing, iID, neighborID) = false
function same_block(interblock, iID, neighborID)
    interblock.block[iID] == interblock.block[neighborID]
end

function _critical_energy!(nodes::AbstractVector{Int64}, tension::Bool, shear::Bool,
                           crit_of::F, deformation_gradient, interblock,
                           ::Val{D}, path = nothing) where {F,D}
    nlist = Data_Manager.get_nlist()::BondScalarState{Int64}
    update_list = Data_Manager.get_field("Update")::NodeScalarField{Bool}
    bond_damage = Data_Manager.get_bond_damage("NP1")::BondScalarState{Float64}
    bond_energy = Data_Manager.get_field("Bond Energy")::BondScalarState{Float64}
    undeformed_bond = Data_Manager.get_field("Bond Geometry")::BondVectorState{Float64,D}
    undeformed_bond_length = Data_Manager.get_field("Bond Length")::BondScalarState{Float64}
    bond_forces = Data_Manager.get_field("Bond Forces")::BondVectorState{Float64,D}
    deformed_bond = Data_Manager.get_field("Deformed Bond Geometry",
                                           "NP1")::BondVectorState{Float64,D}
    deformed_bond_length = Data_Manager.get_field("Deformed Bond Length",
                                                  "NP1")::BondScalarState{Float64}
    quad_horizons = Data_Manager.get_field("Quad Horizon")::NodeScalarField{Float64}
    inverse_bond_id = Data_Manager.get_field("Inverse Bond ID")::BondScalarState{Int64}
    volume = Data_Manager.get_field("Volume")::NodeScalarField{Float64}
    dissipated_energy = Data_Manager.get_field("Dissipated Energy")::NodeScalarField{Float64}

    @batch minbatch=MINBATCH for iID in nodes
        skip_node(interblock, iID) && continue
        # the bond views of the node, built once instead of per bond
        neighbors = nlist[iID]
        deformed = deformed_bond[iID]
        undeformed = undeformed_bond[iID]
        deformed_length = deformed_bond_length[iID]
        undeformed_length = undeformed_bond_length[iID]
        inverse_ids = inverse_bond_id[iID]
        forces = bond_forces[iID]
        energy = bond_energy[iID]
        damage = bond_damage[iID]
        quad_horizon = quad_horizons[iID]
        R = node_rotation(deformation_gradient, iID, Val(D))
        @inbounds for jID in eachindex(neighbors)
            same_block(interblock, iID, neighbors[jID]) && continue
            # deformation of the bond without the node's rigid rotation (R = I unless Bond Deformation: no rotation)
            relative_displacement = deformed[jID] - R * undeformed[jID]
            compressed = deformed_length[jID] < undeformed_length[jID]
            skipped = tension && compressed
            if path === nothing &&
               (skipped || dot(relative_displacement, relative_displacement) == 0)
                continue
            end
            # the bond may not exist at the neighbor, due to different horizons
            inverse_neighborID = inverse_ids[jID]
            inverse_neighborID == 0 && continue
            neighborID = neighbors[jID]

            force_difference = forces[jID] - bond_forces[neighborID][inverse_neighborID]
            n = deformed[jID] / deformed_length[jID]
            path_work = bond_path_work!(path, iID, jID, R, force_difference,
                                        relative_displacement, n, skipped,
                                        shear && compressed)
            skipped && continue
            if shear && compressed
                relative_displacement = transverse(relative_displacement, n)
                force_difference = transverse(force_difference, n)
            end
            bond_energy_j = path === nothing ?
                            0.25 * abs(dot(force_difference, relative_displacement)) :
                            path_work
            energy[jID] = bond_energy_j
            # TODO: broken bonds are flagged again every step (their zero energy forces keep
            # the energy above the limit), so their nodes are recomputed in every update pass.
            # A `damage[jID] > 0 &&` guard saves ~10% for correspondence, but changes bond
            # associated results: there a node also depends on the weighted volume of its
            # neighbors, whose changes are not flagged.
            if bond_energy_j > crit_of(iID, jID, neighborID) * quad_horizon
                damage[jID] > 0 &&
                    (dissipated_energy[iID] += bond_energy_j * volume[iID] *
                                               volume[neighborID])
                damage[jID] = 0.0
                update_list[iID] = true
            end
        end
    end
end

"""
    fields_for_local_synchronization(model::String)

Returns a user developer defined local synchronization. This happens before each model.

# Arguments
- `model::String`: The model to be synchronized.
"""
function fields_for_local_synchronization(model::String)
    download_from_cores = false
    upload_to_cores = true
    Data_Manager.set_local_synch(model, "Bond Forces", download_from_cores, upload_to_cores)
end

"""
    get_quad_horizon(horizon::Float64, dof::Int64)

Get the quadric of the horizon. The bond energy w is the half bond (one node) share, i.e.
sum_j w_ij V_j is the strain energy density and a bond pair stores 2w. A straight crack is
crossed per unit area by the bonds with int_0^delta 2 xi^2 dxi = 2 delta^3/3 (2D, per thickness),
so the critical half bond energy is w_c = 3 G/(4 delta^3 t). The former 2D value 3/(pi delta^3 t)
dissipated 4/pi G. In 3D the bonds crossing a unit area give pi delta^4/4, so w_c = 2 G/(pi delta^4); the
former 3D value 4/(pi delta^4) (Foster et al., energy per bond pair) dissipated 2 G.

# Arguments
- `horizon::Float64`: The horizon of the block.
- `dof::Int64`: The degree of freedom.
- `thickness::Float64`: The thickness of the block.
# Returns
- `quad_horizon::Float64`: The quadric of the horizon.
"""
function get_quad_horizon(horizon::Float64, dof::Int64, thickness::Float64,
                          mesh_scaling_sum::Float64)
    avg_horizon = horizon / 3 * mesh_scaling_sum
    if dof == 2
        return Float64(3 / (4 * avg_horizon^3 * thickness))
    end
    #TODO: Use average horizon
    return Float64(2 / (pi * avg_horizon^4))
end

"""
    init_model(nodes, p, damage, block)

Creates the fields of the model and the quadric horizons of the block nodes.
"""
function init_model(nodes::AbstractVector{Int64}, p::CriticalEnergyParams, damage,
                    block::Int64)
    dof = Data_Manager.get_dof()
    quad_horizons = Data_Manager.create_constant_node_scalar_field("Quad Horizon", Float64)
    horizon = Data_Manager.get_field("Horizon")
    thickness::Float64 = p.thickness
    mesh_scaling = Data_Manager.get_horizon_mesh_scaling()
    bond_energy = Data_Manager.create_constant_bond_scalar_state("Bond Energy",
                                                                 Float64)
    Data_Manager.create_constant_node_scalar_field("Dissipated Energy", Float64)
    if p.bond_energy == "path"
        Data_Manager.create_bond_scalar_state("Bond Work", Float64)
        Data_Manager.create_bond_vector_state("Bond Work Force", Float64, dof)
        Data_Manager.create_bond_vector_state("Bond Work Deformation", Float64, dof)
        # solver steps without damage models must not lose the work
        for name in ("Bond Work", "Bond Work Force", "Bond Work Deformation")
            Data_Manager.set_np1_start(name, :copy)
        end
    end
    init_inverse_bond_id()
    if p.only_interblock
        if damage.base.interblock_damage === nothing
            @abort "Critical Energy: Only Interblock Bonds needs Interblock Damage (block $block)"
        end
        block_ids = Data_Manager.get_field("Block_Id")
        nlist = Data_Manager.get_nlist()
        flag = Data_Manager.create_constant_node_scalar_field("Interblock Bond Node", Bool)
        for iID in nodes
            flag[iID] = any(j -> block_ids[j] != block_ids[iID], nlist[iID])
        end
    end
    for iID in nodes
        quad_horizons[iID] = get_quad_horizon(horizon[iID], dof, thickness,
                                              sum(inv, mesh_scaling))
    end
end
end
