# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

module PD_Solid_Elastic

using TimerOutputs: @timeit
using Polyester: @batch
using LinearAlgebra: I
using StaticArrays: SMatrix
using ......Data_Manager
using ......ParameterSpec: @params, register_material
using ......Helpers: MINBATCH
using ....Element_Tangent: ElementTangent
import ....Element_Tangent: compute_tangent!, has_tangent, coupling_size
using ..Ordinary: calculate_symmetry_params
export fe_support
export init_model
export compute_model
export init_model
export fields_for_local_synchronization

"Parameters of PD Solid Elastic beyond the shared material keys (none)."
@params "Linear elastic ordinary state-based material" struct PDSolidElasticParams
end
__init__() = register_material("PD Solid Elastic", PDSolidElasticParams)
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
  init_model(nodes::AbstractVector{Int64}, p, material, block::Int64)

Initializes the material model.

# Arguments
  - `nodes::AbstractVector{Int64}`: List of block nodes.
  - `p`: Model parameters; `material::BlockMaterial`: typed block material (`material.base`, `material.moduli`, `material.symmetry`).
"""
function init_model(nodes::AbstractVector{Int64},
                    p::PDSolidElasticParams,
                    material,
                    block::Int64)
    Data_Manager.create_constant_node_scalar_field("Weighted Volume", Float64)
    Data_Manager.create_constant_node_scalar_field("Dilatation", Float64)
    return nothing
end

"""
    fields_for_local_synchronization(model::String)

Returns a user developer defined local synchronization. This happens before each model.



# Arguments

"""
function fields_for_local_synchronization(model::String)
    #download_from_cores = false
    #upload_to_cores = true
    #Data_Manager.set_local_synch(model, "Bond Forces", download_from_cores, upload_to_cores)
end

"""
    model_fields(p::PDSolidElasticParams, material)

Fields and moduli the bond forces and the tangent read, loaded once per call.
"""
function model_fields(p::PDSolidElasticParams, material, ::Val{D}) where {D}
    return (nlist = Data_Manager.get_nlist()::BondScalarState{Int64},
            volume = Data_Manager.get_field("Volume")::Vector{Float64},
            influence_function = Data_Manager.get_field("Influence Function")::BondScalarState{Float64},
            bond_length = Data_Manager.get_field("Bond Length")::BondScalarState{Float64},
            deformed_bond = Data_Manager.get_field("Deformed Bond Geometry",
                                                   "NP1")::BondVectorState{Float64,D},
            deformed_bond_length = Data_Manager.get_field("Deformed Bond Length",
                                                          "NP1")::BondScalarState{Float64},
            bond_damage = Data_Manager.get_bond_damage("NP1"),
            bond_force = Data_Manager.get_field("Bond Forces")::BondVectorState{Float64,D},
            weighted_volume = Data_Manager.get_field("Weighted Volume")::Vector{Float64},
            dilatation = Data_Manager.get_field("Dilatation")::Vector{Float64},
            shear_modulus = material.moduli.shear_modulus,
            bulk_modulus = material.moduli.bulk_modulus,
            symmetry = material.symmetry)
end
function model_fields(p::PDSolidElasticParams, material)
    return model_fields(p, material, Val(Data_Manager.get_dof()))
end

"""
    compute_model(nodes::AbstractVector{Int64}, p, material, block::Int64, time::Float64, dt::Float64)

Computes the bond forces of `nodes` into the field `"Bond Forces"`; the weighted volume
and the dilatation of the nodes are stored as well.

# Arguments
- `nodes::AbstractVector{Int64}`: The nodes.
- `p`: Model parameters; `material::BlockMaterial`: typed block material.
- `time::Float64`: The current time.
- `dt::Float64`: The current time step.
"""
function compute_model(nodes::AbstractVector{Int64},
                       p::PDSolidElasticParams,
                       material,
                       block::Int64,
                       time::Float64,
                       dt::Float64)
    @timeit "bond forces" compute_bond_forces!(nodes, p, material,
                                               Val(Data_Manager.get_dof()))
    return nothing
end

# function barrier: the fields are typed inside, their NamedTuple is not allocated
function compute_bond_forces!(nodes::AbstractVector{Int64}, p::PDSolidElasticParams,
                              material, dimension::Val)
    return compute_bond_forces!(nodes, p, model_fields(p, material, dimension))
end

function compute_bond_forces!(nodes::AbstractVector{Int64}, p::PDSolidElasticParams,
                              fields::NamedTuple)
    @batch minbatch=MINBATCH for i in nodes
        bond_forces!(fields.bond_force[i], p, fields, i)
    end
    return nothing
end

"""
    bond_forces!(bond_force_i, p::PDSolidElasticParams, fields, i::Int64)

Bond forces of point `i` [WillbergC2023](@cite), [BobaruF2016](@cite) (6.12),

``t_q = \\frac{d_q \\omega_q}{m_i}\\left[\\alpha (l_q - L_q) + \\left(\\kappa - \\frac{\\alpha\\gamma}{3}\\right)\\theta_i L_q\\right] n_q``

with the weighted volume `m_i`, the dilatation `θ_i` and the parameters `α`, `γ`, `κ` of
the symmetry (`calculate_symmetry_params`). Stores `m_i` and `θ_i`. A point without
intact bonds (`m_i = 0`) has no bond forces.
"""
function bond_forces!(bond_force_i::AbstractVector, p::PDSolidElasticParams, fields,
                      i::Int64)
    weighted_volume = compute_weighted_volume(fields, i)
    fields.weighted_volume[i] = weighted_volume
    if iszero(weighted_volume)
        fields.dilatation[i] = 0.0
        fill!(bond_force_i, zero(eltype(bond_force_i)))
        return nothing
    end
    dilatation = compute_dilatation(fields, i, weighted_volume)
    fields.dilatation[i] = dilatation
    alpha, gamma, kappa = symmetry_parameters(fields, i)
    # the bond arrays of point i once (indexing a VectorOfVectors inside the bond loop
    # is not hoisted and blocks vectorization); s_q as in `scalar_bond_force`
    deformed_bond = fields.deformed_bond[i]
    deformed_length = fields.deformed_bond_length[i]
    bond_length = fields.bond_length[i]
    influence_function = fields.influence_function[i]
    bond_damage = fields.bond_damage[i]
    inverse_weighted_volume = 1 / weighted_volume
    isotropic = (kappa - alpha * gamma / 3) * dilatation
    @inbounds @simd for q in eachindex(bond_force_i)
        force_length = influence_function[q] * bond_damage[q] * inverse_weighted_volume *
                       (alpha * (deformed_length[q] - bond_length[q]) +
                        isotropic * bond_length[q])
        bond_force_i[q] = (force_length / deformed_length[q]) * deformed_bond[q]
    end
    return nothing
end

"""
    compute_tangent!(tangent::ElementTangent, p::PDSolidElasticParams, fields, i::Int64)

Tangent of the bond forces of point `i` with respect to the bond displacements. The bonds
are coupled through the dilatation (`R = 1`):

- ``B_q = \\frac{d_q \\omega_q \\alpha}{m_i} n_q n_q^T + \\frac{s_q}{l_q}(I - n_q n_q^T)``, `s_q` the scalar bond force
- ``L_q = \\frac{d_q \\omega_q L_q}{m_i} n_q``, ``P = \\kappa - \\frac{\\alpha\\gamma}{3}``
- ``G_p = \\frac{3}{m_i} \\omega_p d_p L_p V_{j_p} n_p^T = \\partial\\theta_i / \\partial\\eta_p``

`bond_forces!` must have been called for the same state (it stores `m_i` and `θ_i`).
"""
function compute_tangent!(tangent::ElementTangent{D,1}, p::PDSolidElasticParams, fields,
                          i::Int64) where {D}
    weighted_volume = fields.weighted_volume[i]
    if iszero(weighted_volume)
        zero_tangent!(tangent)
        return tangent
    end
    dilatation = fields.dilatation[i]
    alpha, gamma, kappa = symmetry_parameters(fields, i)
    tangent.point_tangent = SMatrix{1,1,Float64}(kappa - alpha * gamma / 3)
    identity_matrix = SMatrix{D,D,Float64}(I)
    @inbounds for q in eachindex(tangent.bond_stiffness)
        direction = fields.deformed_bond[i][q] / fields.deformed_bond_length[i][q]
        axial = direction * direction'
        weight = bond_weight(fields, i, q) / weighted_volume
        force_length = scalar_bond_force(fields, i, q, weighted_volume, dilatation,
                                         alpha, gamma, kappa)
        tangent.bond_stiffness[q] = weight * alpha * axial +
                                    force_length / fields.deformed_bond_length[i][q] *
                                    (identity_matrix - axial)
        tangent.force_operator[q] = weight * fields.bond_length[i][q] * direction
        tangent.strain_operator[q] = 3 * weight * fields.bond_length[i][q] *
                                     fields.volume[fields.nlist[i][q]] * direction'
    end
    return tangent
end

has_tangent(::Type{PDSolidElasticParams}) = true
coupling_size(::Type{PDSolidElasticParams}) = 1

"``m_i = Σ_q ω_q d_q L_q² V_(j_q)``"
function compute_weighted_volume(fields, i::Int64)
    neighbors = fields.nlist[i]
    bond_length = fields.bond_length[i]
    influence_function = fields.influence_function[i]
    bond_damage = fields.bond_damage[i]
    volume = fields.volume
    weighted_volume = 0.0
    @inbounds for q in eachindex(neighbors)
        weighted_volume += influence_function[q] * bond_damage[q] * bond_length[q]^2 *
                           volume[neighbors[q]]
    end
    return weighted_volume
end

"``θ_i = 3/m_i Σ_q ω_q d_q L_q (l_q - L_q) V_(j_q)``"
function compute_dilatation(fields, i::Int64, weighted_volume::Float64)
    neighbors = fields.nlist[i]
    bond_length = fields.bond_length[i]
    deformed_length = fields.deformed_bond_length[i]
    influence_function = fields.influence_function[i]
    bond_damage = fields.bond_damage[i]
    volume = fields.volume
    weighted_extension = 0.0
    @inbounds for q in eachindex(neighbors)
        weighted_extension += influence_function[q] * bond_damage[q] * bond_length[q] *
                              (deformed_length[q] - bond_length[q]) * volume[neighbors[q]]
    end
    return 3 * weighted_extension / weighted_volume
end

"Scalar bond force ``s_q = d_q ω_q / m_i [α (l_q - L_q) + (κ - αγ/3) θ_i L_q]``."
@inline function scalar_bond_force(fields, i::Int64, q::Int64, weighted_volume::Float64,
                                   dilatation::Float64, alpha, gamma, kappa)
    bond_length = fields.bond_length[i][q]
    extension = fields.deformed_bond_length[i][q] - bond_length
    return bond_weight(fields, i, q) / weighted_volume *
           (alpha * extension + (kappa - alpha * gamma / 3) * dilatation * bond_length)
end

"Influence function times bond damage, ``ω_q d_q``."
@inline bond_weight(fields, i::Int64, q::Int64) = fields.influence_function[i][q] *
                                                  fields.bond_damage[i][q]

function symmetry_parameters(fields, i::Int64)
    return calculate_symmetry_params(fields.symmetry,
                                     node_value(fields.shear_modulus, i),
                                     node_value(fields.bulk_modulus, i))
end

function zero_tangent!(tangent::ElementTangent)
    fill!(tangent.bond_stiffness, zero(eltype(tangent.bond_stiffness)))
    fill!(tangent.force_operator, zero(eltype(tangent.force_operator)))
    fill!(tangent.strain_operator, zero(eltype(tangent.strain_operator)))
    tangent.point_tangent = zero(tangent.point_tangent)
    return tangent
end

node_value(value::Real, ::Int64) = value
node_value(values::AbstractVector, i::Int64) = values[i]

end
