# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

module Critical_Energy_Aniso
using LinearAlgebra: dot
using StaticArrays

using ......Data_Manager
using ......PeriLabExceptions: @abort
using ......Helpers: node_tensor, with_dof
using ..Damage: init_inverse_bond_id, COMPRESSION_MODES, transverse

export compute_model
export init_model
export fields_for_local_synchronization

using ......ParameterSpec: @params, register_damage
@params "Critical energy release rate with different critical values along the material axes (Anisotropic Damage)" struct CriticalEnergyAnisotropicParams
    "How a shortened bond counts: full (as a stretched one), none (skipped) or shear (only the part of its deformation transverse to the bond)"
    compression::String = opt("Compression"; default = "none", allowed = COMPRESSION_MODES)
    "Out-of-plane thickness of a 2D model, used to convert the energy release rate to a bond energy"
    thickness::Float64 = opt("Thickness"; default = 1.0, min = 0, quantity = :length)
end
__init__() = register_damage("Critical Energy Anisotropic", CriticalEnergyAnisotropicParams)
"""
    compute_model(nodes, p, damage, block, time, dt)

Calculates the elastic energy of each bond and compares it to a critical one. If it is exceeded, the bond damage value is set to zero.
[WillbergC2019](@cite), [FosterJT2011](@cite)

# Arguments
- `nodes::AbstractVector{Int64}`: List of block nodes.
- `p::CriticalEnergyAnisotropicParams`: The model parameters.
- `damage::BlockDamage`: The typed damage model of the block (`damage.base`: Critical Value, Interblock Damage, Anisotropic Damage).
- `block::Int64`: Block number.
- `time::Float64`: The current time.
- `dt::Float64`: The current time step.
"""
function compute_model(nodes::AbstractVector{Int64}, p::CriticalEnergyAnisotropicParams,
                       damage, block::Int64, time::Float64, dt::Float64)
    aniso = damage.base.anisotropic_damage
    if aniso.bond_criterion == "Energy Shares"
        linear = Data_Manager.get_block_models(block).material.base.linear_strain::Bool
        critical = share_critical_values(aniso)
        return with_dof(D -> _energy_shares!(nodes, p.compression, linear, critical, D))
    end
    return _critical_energy_aniso!(nodes, p.compression == "none",
                                   p.compression == "shear",
                                   criterion_id(aniso.bond_criterion), aniso.exponent)
end

# Bond Criterion as an integer, so that the kernel does not compare strings per bond
const AXIS, AXIS_FORCE, DIRECTIONAL, AXIS_STRETCH, DIRECTIONAL_STRETCH = 1, 2, 3, 4, 5
function criterion_id(name::String)
    # a tuple: a vector literal would be allocated in every call
    findfirst(==(name),
              ("Axis", "Axis Force", "Directional", "Axis Stretch", "Directional Stretch"))
end

function _critical_energy_aniso!(nodes::AbstractVector{Int64}, tension::Bool, shear::Bool,
                                 criterion::Int64, exponent::Float64)
    # function barrier on the dof: the fields below get concrete types
    with_dof(D -> _critical_energy_aniso!(nodes, tension, shear, criterion, exponent, D))
end

function _critical_energy_aniso!(nodes::AbstractVector{Int64}, tension::Bool, shear::Bool,
                                 criterion::Int64, exponent::Float64,
                                 ::Val{D}) where {D}
    nlist = Data_Manager.get_nlist()::BondScalarState{Int64}
    block_ids = Data_Manager.get_field("Block_Id")::NodeScalarField{Int64}
    update_list = Data_Manager.get_field("Update")::NodeScalarField{Bool}
    bond_damage = Data_Manager.get_bond_damage("NP1")::BondScalarState{Float64}
    undeformed_bond = Data_Manager.get_field("Bond Geometry")::BondVectorState{Float64,D}
    undeformed_bond_length = Data_Manager.get_field("Bond Length")::BondScalarState{Float64}
    bond_forces = Data_Manager.get_field("Bond Forces")::BondVectorState{Float64,D}
    deformed_bond = Data_Manager.get_field("Deformed Bond Geometry",
                                           "NP1")::BondVectorState{Float64,D}
    deformed_bond_length = Data_Manager.get_field("Deformed Bond Length",
                                                  "NP1")::BondScalarState{Float64}
    quad_horizons = Data_Manager.get_field("Quad Horizon")::NodeScalarField{Float64}
    inverse_bond_id = Data_Manager.get_field("Inverse Bond ID")::BondScalarState{Int64}
    rotation_tensor = Data_Manager.get_field("Rotation Tensor")::NodeTensorField{Float64}
    axis_failure = Data_Manager.get_field("Anisotropic Axis Failure")::BondVectorState{Bool,
                                                                                       D}
    volume = Data_Manager.get_field("Volume")::NodeScalarField{Float64}
    dissipated_energy = Data_Manager.get_field("Dissipated Energy")::NodeScalarField{Float64}
    aniso_crit_values = Data_Manager.get_aniso_crit_values()::Dict{Int64,Any}
    stretch_based = criterion == AXIS_STRETCH || criterion == DIRECTIONAL_STRETCH
    dominance = criterion == AXIS_FORCE || criterion == AXIS_STRETCH

    @inbounds for iID in nodes
        # the bond views of the node, built once instead of per bond
        neighbors = nlist[iID]
        deformed = deformed_bond[iID]
        undeformed = undeformed_bond[iID]
        deformed_length = deformed_bond_length[iID]
        undeformed_length = undeformed_bond_length[iID]
        inverse_ids = inverse_bond_id[iID]
        forces = bond_forces[iID]
        damage = bond_damage[iID]
        failure = axis_failure[iID]
        R = node_tensor(rotation_tensor, iID, Val(D))
        crit = SVector{D,Float64}(aniso_crit_values[block_ids[iID]]::Vector{Float64})
        # energy criteria compare with G_k * quad horizon, stretch criteria with s_k
        critical = stretch_based ? crit : crit * quad_horizons[iID]
        for jID in eachindex(neighbors)
            relative_displacement = deformed[jID] - undeformed[jID]
            compressed = deformed_length[jID] < undeformed_length[jID]
            if dot(relative_displacement, relative_displacement) == 0 ||
               (tension && compressed)
                continue
            end
            # the bond may not exist at the neighbor, due to different horizons
            inverse_neighborID = inverse_ids[jID]
            inverse_neighborID == 0 && continue
            neighborID = neighbors[jID]

            force_difference = forces[jID] - bond_forces[neighborID][inverse_neighborID]
            if shear && compressed
                n = deformed[jID] / deformed_length[jID]
                relative_displacement = transverse(relative_displacement, n)
                force_difference = transverse(force_difference, n)
            end
            bond_energy = 0.25 * abs(dot(force_difference, relative_displacement))
            # energy released per unit of lost damage
            released = bond_energy * volume[iID] * volume[neighborID]

            # bond direction in material coordinates (the rotation tensor maps material ->
            # global); squared direction cosines are sign independent and sum to one
            weights = (transpose(R) * deformed[jID] / deformed_length[jID]) .^ 2
            # bond stretch for the stretch criteria, bond energy for the energy criteria
            value = stretch_based ? deformed_length[jID] / undeformed_length[jID] - 1 :
                    bond_energy

            if criterion == DIRECTIONAL || criterion == DIRECTIONAL_STRETCH
                exceeded = criterion == DIRECTIONAL ?
                           value > directional_critical_value(critical, weights, exponent) :
                           value^2 > directional_critical_stretch2(critical, weights,
                                                         exponent)
                exceeded || continue
                damage[jID] > 0 && (dissipated_energy[iID] += released)
                damage[jID] = 0.0
                update_list[iID] = true
                continue
            end

            # axis criteria: the failure of an axis is irreversible
            failed = failure[jID]
            new_failed = failed .| (value .> critical)
            new_failed == failed && continue
            failure[jID] = new_failed
            # all axes failed: no share left (1 - sum(w) only up to round-off)
            remaining = all(new_failed) ? 0.0 : 1.0 - sum(weights .* new_failed)
            dominance && any(new_failed .& (weights .>= 0.5)) && (remaining = 0.0)
            new_damage = clamp(min(damage[jID], remaining), 0.0, 1.0)
            # the bond energy follows from the damaged bond forces: release its lost share
            damage[jID] > 0 &&
                (dissipated_energy[iID] += released * (1 - new_damage / damage[jID]))
            damage[jID] = new_damage
            update_list[iID] = true
        end
    end
end

"Critical energy release rates (x stretched, x shortened, y, z, shear) of `Energy Shares`."
function share_critical_values(aniso)
    x, y = aniso.critical_value_x, aniso.critical_value_y
    return (; x, x_compression = something(aniso.critical_value_x_compression, x), y,
            z = something(aniso.critical_value_z, y),
            shear = something(aniso.critical_value_shear, y))
end

"""
    share_length_scaling(Val(D))

Factors `(a, b)` of the critical bond energies `w_c = G q a (xi_x / delta)^2` along the material
x axis and `w_c = G q b (|xi| / delta)^2` for the other shares, `q` from `get_quad_horizon`. The
bond energy of a uniform strain grows with the same squares, so that all bonds of a uniformly
strained point fail together; the factors keep the energy of a crack at `G`
(the bonds crossing a unit area give the same integral as with constant `w_c`).
"""
share_length_scaling(::Val{2}) = (5 / 2, 5 / 3)
share_length_scaling(::Val{3}) = (3.0, 3 / 2)

"""
    bond_energy_shares(stress, shape_bond, force, relative, bond, weight)

Splits the work `force . relative` of one bond force (all in material axes) into the part of each
normal stress and the rest, the work of the shear stresses. `weight` is the influence function
times the bond damage, `shape_bond` is `K^-1 xi`. The zero energy control has no stress: its part
of the work along each axis goes to this axis with the squared direction cosine of the bond.
"""
@inline function bond_energy_shares(stress::SMatrix{D,D,Float64}, shape_bond::SVector{D},
                                    force::SVector{D}, relative::SVector{D},
                                    bond::SVector{D}, weight::Float64) where {D}
    normal = SVector(ntuple(k -> stress[k, k], Val(D)))
    control = force - weight * (stress * shape_bond)
    shares = weight * (normal .* shape_bond .* relative) +
             control .* relative .* bond .^ 2 / dot(bond, bond)
    return shares, dot(force, relative) - sum(shares)
end

"""
    _energy_shares!(nodes, compression, linear, critical, Val(D))

Bond criterion `Energy Shares`: a bond fails if

`w_x / w_xc + w_y / w_yc + w_z / w_zc + w_shear / w_sc >= 1`

with the shares of the bond energy from `bond_energy_shares`, averaged over both half bonds, and
the critical energies of `share_length_scaling`. A bond that is shortened along y or z does not
release the work of this normal stress (closed matrix crack), its shear work counts. Shortening
along x counts with its own critical value for `Compression: full`, and not at all otherwise.
"""
function _energy_shares!(nodes::AbstractVector{Int64}, compression::String, linear::Bool,
                         critical::NamedTuple, ::Val{D}) where {D}
    nlist = Data_Manager.get_nlist()::BondScalarState{Int64}
    update_list = Data_Manager.get_field("Update")::NodeScalarField{Bool}
    bond_damage = Data_Manager.get_bond_damage("NP1")::BondScalarState{Float64}
    undeformed_bond = Data_Manager.get_field("Bond Geometry")::BondVectorState{Float64,D}
    bond_forces = Data_Manager.get_field("Bond Forces")::BondVectorState{Float64,D}
    deformed_bond = Data_Manager.get_field("Deformed Bond Geometry",
                                           "NP1")::BondVectorState{Float64,D}
    influence = Data_Manager.get_field("Influence Function")::BondScalarState{Float64}
    horizon = Data_Manager.get_field("Horizon")::NodeScalarField{Float64}
    quad_horizons = Data_Manager.get_field("Quad Horizon")::NodeScalarField{Float64}
    inverse_bond_id = Data_Manager.get_field("Inverse Bond ID")::BondScalarState{Int64}
    rotation_tensor = Data_Manager.get_field("Rotation Tensor")::NodeTensorField{Float64}
    gradient = Data_Manager.get_field("Deformation Gradient")::NodeTensorField{Float64}
    inverse_shape = Data_Manager.get_field("Inverse Shape Tensor")::NodeTensorField{Float64}
    stress = Data_Manager.get_field("Cauchy Stress", "NP1")::NodeTensorField{Float64}
    volume = Data_Manager.get_field("Volume")::NodeScalarField{Float64}
    dissipated_energy = Data_Manager.get_field("Dissipated Energy")::NodeScalarField{Float64}
    full = compression == "full"
    scale_x, scale = share_length_scaling(Val(D))
    transverse_critical = SVector(ntuple(k -> k == 2 ? critical.y : critical.z, Val(D)))

    # first Piola-Kirchhoff stress in the axes R
    function piola(id, R)
        S = node_tensor(stress, id, Val(D))
        P = linear ? S : node_tensor(gradient, id, Val(D)) * S
        return transpose(R) * P * R
    end
    @inbounds for iID in nodes
        neighbors = nlist[iID]
        undeformed = undeformed_bond[iID]
        deformed = deformed_bond[iID]
        inverse_ids = inverse_bond_id[iID]
        forces = bond_forces[iID]
        damage = bond_damage[iID]
        omega = influence[iID]
        R = node_tensor(rotation_tensor, iID, Val(D))
        P = piola(iID, R)
        shape = transpose(R) * node_tensor(inverse_shape, iID, Val(D))
        q = quad_horizons[iID] / horizon[iID]^2
        for jID in eachindex(neighbors)
            damage[jID] == 0 && continue
            inverse_neighborID = inverse_ids[jID]
            inverse_neighborID == 0 && continue
            neighborID = neighbors[jID]
            bond = transpose(R) * undeformed[jID]
            relative = transpose(R) * (deformed[jID] - undeformed[jID])
            dot(relative, relative) == 0 && continue
            # the damage of this side for both: the neighbor may have lost the bond in this pass
            weight = damage[jID] * omega[jID]
            shares, shear = bond_energy_shares(P, shape * undeformed[jID],
                                               transpose(R) * forces[jID], relative, bond,
                                               weight)
            # the neighbor in its own material axes: bond and displacement change their sign
            Rj = node_tensor(rotation_tensor, neighborID, Val(D))
            shares_j, shear_j = bond_energy_shares(piola(neighborID, Rj),
                                                   -(transpose(Rj) *
                                                     (node_tensor(inverse_shape, neighborID,
                                                                  Val(D)) *
                                                      undeformed[jID])),
                                                   transpose(Rj) *
                                                   bond_forces[neighborID][inverse_neighborID],
                                                   -(transpose(Rj) *
                                                     (deformed[jID] - undeformed[jID])),
                                                   -(transpose(Rj) * undeformed[jID]),
                                                   weight)
            shares = 0.25 * (shares + shares_j)
            shear = max(0.25 * (shear + shear_j), 0.0)

            stretched = bond .* relative .> 0
            index = 0.0
            if bond[1]^2 > 1e-12 * dot(bond, bond) && (stretched[1] || full)
                G = stretched[1] ? critical.x : critical.x_compression
                index += max(shares[1], 0.0) / (G * q * scale_x * bond[1]^2)
            end
            other = shear / critical.shear
            for k in 2:D
                stretched[k] && (other += max(shares[k], 0.0) / transverse_critical[k])
            end
            # a crack along the fibres does not cut the bonds parallel to them
            across = dot(bond, bond) - bond[1]^2
            if across > 1e-12 * dot(bond, bond)
                index += other / (q * scale * dot(bond, bond))
            end
            index >= 1 || continue
            dissipated_energy[iID] += max(sum(shares) + shear, 0.0) * volume[iID] *
                                      volume[neighborID]
            damage[jID] = 0.0
            update_list[iID] = true
        end
    end
end

"""
    directional_critical_value(crit_vals, weights, exponent)

Critical value of a bond with the squared direction cosines `weights` in material
coordinates, interpolated between the axis values as G = (sum_k w_k G_k^-n)^(-1/n).
For n = 1 this is the harmonic interpolation; in 2D it is Eq. (12) of Ricoeur et al. 2024.
"""
function directional_critical_value(crit_vals, weights::AbstractVector{Float64},
                                    exponent::Float64)
    s = 0.0
    for k in eachindex(weights)
        s += weights[k] * crit_vals[k]^(-exponent)
    end
    return s^(-1 / exponent)
end

"""
    directional_critical_stretch2(crit_stretch, weights, exponent)

Squared critical stretch of a bond with the squared direction cosines `weights`:
s_c^2 = s_min^2 + sum_k (s_k^2 - s_min^2) w_k^(n/2). Bonds along the weakest axis get s_min,
bonds along axis k get s_k; a large n concentrates the higher values on bonds close to the axis.
"""
function directional_critical_stretch2(crit_stretch, weights::AbstractVector{Float64},
                                       exponent::Float64)
    s_min2 = minimum(crit_stretch)^2
    s2 = s_min2
    for k in eachindex(weights)
        s2 += (crit_stretch[k]^2 - s_min2) * weights[k]^(exponent / 2)
    end
    return s2
end

"""
    fields_for_local_synchronization(model::String)

Returns a user developer defined local synchronization. This happens before each model.



# Arguments

"""
function fields_for_local_synchronization(model::String)
    download_from_cores = false
    upload_to_cores = true
    Data_Manager.set_local_synch(model, "Bond Forces", download_from_cores, upload_to_cores)
end

"Exchange of the neighbor fields `Energy Shares` reads (stress, deformation gradient, shape tensor)."
function energy_share_synchronization(model::String)
    # created here, since the exchange needs them on every rank
    dof = Data_Manager.get_dof()
    Data_Manager.create_node_tensor_field("Cauchy Stress", Float64, dof)
    for field in ("Deformation Gradient", "Inverse Shape Tensor")
        Data_Manager.create_constant_node_tensor_field(field, Float64, dof)
    end
    for field in ("Cauchy Stress", "Deformation Gradient", "Inverse Shape Tensor")
        Data_Manager.set_local_synch(model, field, false, true)
    end
end

"`Energy Shares` needs the stress and the shape tensor of the correspondence formulation per point."
function check_share_material(block::Int64)
    material = Data_Manager.get_block_models(block).material
    if material === nothing || !material.correspondence || material.base.bond_associated ||
       material.base.horizon_partitions !== nothing
        @abort "Bond Criterion \"Energy Shares\" needs a correspondence material (not bond-associated, no Horizon Partitions) in block $block."
    end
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
function get_quad_horizon(horizon::Float64, dof::Int64, thickness::Float64)
    if dof == 2
        return Float64(3 / (4 * horizon^3 * thickness))
    end
    return Float64(2 / (pi * horizon^4))
end

"""
    init_model(nodes, p, damage, block)

Creates the fields of the model and the quadric horizons of the block nodes; needs
`Anisotropic Damage` and the Angles field; aborts with `Interlayer Bonding`.
"""
function init_model(nodes::AbstractVector{Int64}, p::CriticalEnergyAnisotropicParams,
                    damage, block::Int64)
    if damage.base.anisotropic_damage === nothing
        @abort "Critical Energy Anisotropic requires Anisotropic Damage."
    end
    if damage.base.interlayer_bonding
        @abort "Interlayer Bonding is not supported by Critical Energy Anisotropic"
    end
    dof = Data_Manager.get_dof()
    quad_horizon = Data_Manager.create_constant_node_scalar_field("Quad Horizon", Float64)
    # irreversible failure flag per material axis and bond
    Data_Manager.create_constant_bond_vector_state("Anisotropic Axis Failure", Bool, dof)
    aniso = damage.base.anisotropic_damage
    if aniso.bond_criterion == "Axis Force" && aniso.force_filter
        # marker for the correspondence model: a failed axis removes the bond force
        # component along that material axis, the other components stay
        Data_Manager.create_constant_node_scalar_field("Anisotropic Force Filter", Bool)
    end
    aniso.bond_criterion == "Energy Shares" && check_share_material(block)
    init_inverse_bond_id()
    horizon = Data_Manager.get_field("Horizon")
    thickness::Float64 = p.thickness
    for iID in nodes
        quad_horizon[iID] = get_quad_horizon(horizon[iID], dof, thickness)
    end

    if !Data_Manager.get_rotation()
        @abort "Anisotropic damage requires Angles field"
    end
end
end
