# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

module Correspondence_Plastic
using ......Data_Manager
using .......ParameterSpec: @params, Dependent, register_material, value
using ......PeriLabExceptions: @abort
using .....Material_Basis: flaw_function, hooke_matrix
using LinearAlgebra
using StaticArrays
import ..Correspondence_Law: law_fields, bond_law_fields, partition_law_fields,
                             point_stress,
                             point_stress_tangent, has_point_law
using ..Correspondence_Law: node_of, history, store_history!
using ..Fourth_Order_Tensors: FourthOrder, contract, outer, volumetric_projector,
                              deviatoric_projector
export fe_support
export init_model
export fields_for_local_synchronization

@params "Elastic-plastic correspondence material with von Mises yield criterion, see [J2 plasticity](@docs theory/theory_plastic/)" struct CorrespondencePlasticParams
    "Von Mises stress at which the material yields ([yield stress](https://en.wikipedia.org/wiki/Yield_(engineering))); a number or a table over a node field"
    yield_stress::Dependent = req("Yield Stress"; min = 0, quantity = :stress)
end
__init__() = register_material("Correspondence Plastic", CorrespondencePlasticParams)

const sqrt23::Float64 = sqrt(2 / 3)

"""
  fe_support()

Gives the information if the material supports the FEM part of PeriLab

# Arguments

# Returns
- bool: true - for FEM support; false - for no FEM support

Example:
```julia
println(fe_support())
false
```
"""
function fe_support()
    return false
end

"""
    init_model(nodes, p, material, block)

Initializes the model fields of `nodes`.

# Arguments
- `nodes::AbstractVector{Int64}`: The block nodes.
- `p`: The model parameters (the model's `@params` struct).
- `material::BlockMaterial`: The typed block material (base, moduli, symmetry).
"""
function init_model(nodes::AbstractVector{Int64}, p::CorrespondencePlasticParams, material,
                    block::Int64)
    material.moduli === nothing && init_plastic_shear_modulus(nodes, material, block)
    Data_Manager.create_node_scalar_field("von Mises Yield Stress", Float64)
    Data_Manager.create_node_scalar_field("Plastic Strain", Float64)
    if material.base.bond_associated
        Data_Manager.create_bond_scalar_state("von Mises Bond Yield Stress", Float64)
        Data_Manager.create_bond_scalar_state("Plastic Bond Strain", Float64)
    end
    partitions = material.base.horizon_partitions
    if partitions !== nothing
        # (partition, node): the partitions of a node are contiguous
        nnodes = Data_Manager.get_nnodes()
        Data_Manager.create_constant_free_size_field("von Mises Partition Yield Stress",
                                                     Float64, (partitions, nnodes))
        Data_Manager.create_free_size_field("Plastic Partition Strain", Float64,
                                            (partitions, nnodes))
    end
end

"""
    init_plastic_shear_modulus(nodes, material, block)

Anisotropic elasticity (no isotropic moduli) has no single shear modulus; the
equivalent plastic strain update takes `Shear Modulus`, else `Shear Modulus XY`, else
the in-plane shear entry of the Hooke matrix (engineering shear, C66 = G). Stored in
the node field "Plastic Shear Modulus".
"""
function init_plastic_shear_modulus(nodes, material, block::Int64)
    base = material.base
    dof = Data_Manager.get_dof()
    shear = dof == 2 ? 3 : 6
    G = Data_Manager.create_constant_node_scalar_field("Plastic Shear Modulus", Float64)
    # ponytail: a dependent Shear Modulus XY is frozen at its init value here
    for iID in nodes
        G[iID] = base.shear_modulus !== nothing ? base.shear_modulus :
                 base.shear_modulus_xy !== nothing ? value(base.shear_modulus_xy, iID) :
                 hooke_matrix(material, dof, iID)[shear, shear]
    end
    if any(iID -> !(G[iID] > 0), nodes)
        @abort "Correspondence Plastic needs a shear modulus: give \"Shear Modulus\" or \"Shear Modulus XY\""
    end
    source = base.shear_modulus !== nothing ? "Shear Modulus" :
             base.shear_modulus_xy !== nothing ? "Shear Modulus XY" : "Hooke matrix C66"
    isempty(nodes) ||
        @info "Correspondence Plastic in block $block: shear modulus $(G[first(nodes)]) from $source for the plastic strain"
end

@inline _at(x::Float64, ::Int64) = x
@inline _at(x::Vector{Float64}, id::Int64) = x[id]

has_point_law(::Type{<:CorrespondencePlasticParams}) = true

"""
    law_fields(p::CorrespondencePlasticParams, material, time, dt)

Yield stress, flaw function, shear modulus and the history fields (node fields) of the
plastic law; `bond_law_fields` with bond fields for the bond-associated formulation.
"""
function law_fields(p::CorrespondencePlasticParams, material, time::Float64, dt::Float64)
    return merge(parameter_fields(p, material),
                 (von_mises_stress = Data_Manager.get_field("von Mises Yield Stress",
                                                            "NP1")::Vector{Float64},
                  plastic_strain_N = Data_Manager.get_field("Plastic Strain",
                                                            "N")::Vector{Float64},
                  plastic_strain_NP1 = Data_Manager.get_field("Plastic Strain",
                                                              "NP1")::Vector{Float64}))
end

function bond_law_fields(p::CorrespondencePlasticParams, material, time::Float64,
                         dt::Float64)
    return merge(parameter_fields(p, material),
                 (von_mises_stress = Data_Manager.get_field("von Mises Bond Yield Stress",
                                                            "NP1")::BondScalarState{Float64},
                  plastic_strain_N = Data_Manager.get_field("Plastic Bond Strain",
                                                            "N")::BondScalarState{Float64},
                  plastic_strain_NP1 = Data_Manager.get_field("Plastic Bond Strain",
                                                              "NP1")::BondScalarState{Float64}))
end

function partition_law_fields(p::CorrespondencePlasticParams, material, time::Float64,
                              dt::Float64)
    return merge(parameter_fields(p, material),
                 (von_mises_stress = Data_Manager.get_field("von Mises Partition Yield Stress")::Matrix{Float64},
                  plastic_strain_N = Data_Manager.get_field("Plastic Partition Strain",
                                                            "N")::Matrix{Float64},
                  plastic_strain_NP1 = Data_Manager.get_field("Plastic Partition Strain",
                                                              "NP1")::Matrix{Float64}))
end

function parameter_fields(p::CorrespondencePlasticParams, material)
    return (yield_stress = p.yield_stress,
            # the base is concrete, its flaw function a small union split at the call
            material_base = material.base,
            coordinates = Data_Manager.get_field("Coordinates")::Matrix{Float64},
            shear_modulus = material.moduli === nothing ?
                            Data_Manager.get_field("Plastic Shear Modulus")::Vector{Float64} :
                            material.moduli.shear_modulus)
end

"""
    point_stress(p::CorrespondencePlasticParams, fields, point, strain_increment, stress_N, stress)

J2 radial return without hardening of the trial stress `stress` (the stress of the
preceding parts): with its deviator `s`, the stress stays if the von Mises stress
`√(3/2)|s|` is below the yield stress `σ_y` (flaw function applied), else
`σ = tr(σ)/D I + √(2/3) σ_y s/|s|`. Writes the von Mises stress and the equivalent plastic
strain of step N+1.
"""
function point_stress(p::CorrespondencePlasticParams, fields, point,
                      strain_increment::SMatrix{D,D,Float64},
                      stress_N::SMatrix{D,D,Float64},
                      stress::SMatrix{D,D,Float64}) where {D}
    yield_stress = point_yield_stress(fields, node_of(point))
    deviatoric_trial = deviator(stress)
    von_mises_trial = von_mises(deviatoric_trial)
    plastic_strain_N = history(fields.plastic_strain_N, point)
    if von_mises_trial < yield_stress
        store_history!(fields.von_mises_stress, point, von_mises_trial)
        store_history!(fields.plastic_strain_NP1, point, plastic_strain_N)
        return stress
    end
    trial_magnitude = max(1.0e-20, norm(deviatoric_trial))
    deviatoric_NP1 = (sqrt23 * yield_stress / trial_magnitude) * deviatoric_trial
    store_history!(fields.von_mises_stress, point, von_mises(deviatoric_NP1))
    increment = plastic_strain_increment(strain_increment, deviator(stress_N),
                                         deviatoric_NP1, trial_magnitude,
                                         _at(fields.shear_modulus, node_of(point)))
    store_history!(fields.plastic_strain_NP1, point, plastic_strain_N + increment)
    return deviatoric_NP1 + (tr(stress) / D) * SMatrix{D,D,Float64}(I)
end

"""
    point_stress_tangent(p::CorrespondencePlasticParams, fields, point, strain_increment, stress_N, stress, tangent)

Algorithmic tangent of the radial return: `tangent` if the trial stress is elastic, else
`(ℙᵥ + β (ℙ_dev - n ⊗ n)) : tangent` with `n = s/|s|`, `β = √(2/3) σ_y / |s|`.
"""
function point_stress_tangent(p::CorrespondencePlasticParams, fields, point,
                              strain_increment::SMatrix{D,D,Float64}, stress_N,
                              stress::SMatrix{D,D,Float64}, tangent) where {D}
    yield_stress = point_yield_stress(fields, node_of(point))
    deviatoric_trial = deviator(stress)
    von_mises(deviatoric_trial) < yield_stress && return tangent
    trial_magnitude = max(1.0e-20, norm(deviatoric_trial))
    direction = deviatoric_trial / trial_magnitude
    scale = sqrt23 * yield_stress / trial_magnitude
    return_map = volumetric_projector(Val(D)) +
                 scale * (deviatoric_projector(Val(D)) - outer(direction, direction))
    return contract(return_map, tangent)
end

function point_yield_stress(fields, i::Int64)
    return flaw_function(fields.material_base.flaw_function, view(fields.coordinates, i, :),
                         value(fields.yield_stress, i))
end

function deviator(tensor::SMatrix{D,D}) where {D}
    tensor - (tr(tensor) / D) * SMatrix{D,D,Float64}(I)
end
von_mises(deviatoric::SMatrix) = sqrt(1.5 * sum(abs2, deviatoric))

"""
    plastic_strain_increment(strain_increment, s_N, s_NP1, trial_magnitude, G)

Increment of the equivalent plastic strain (Peridigm, elastic_plastic_correspondence):
`√(2/3) max(0, (dev Δε - (s_NP1 - s_N)/2G) : (s_NP1/|s_trial| + s_N/|s_N|)/2)`.
"""
function plastic_strain_increment(strain_increment::SMatrix{D,D},
                                  deviatoric_N::SMatrix{D,D},
                                  deviatoric_NP1::SMatrix{D,D}, trial_magnitude::Float64,
                                  shear_modulus::Float64) where {D}
    magnitude_N = max(1.0e-20, norm(deviatoric_N))
    plastic_part = deviator(strain_increment) -
                   (deviatoric_NP1 - deviatoric_N) / (2 * shear_modulus)
    direction = (deviatoric_NP1 / trial_magnitude + deviatoric_N / magnitude_N) / 2
    return max(0.0, sqrt23 * sum(plastic_part .* direction))
end

"""
	fields_for_local_synchronization( model::String)

Returns a user developer defined local synchronization. This happens before each model.



# Arguments

"""
function fields_for_local_synchronization(model::String)
    #download_from_cores = false
    #upload_to_cores = true
    #Data_Manager.set_local_synch(model, "Bond Forces", download_from_cores, upload_to_cores)
end

end
