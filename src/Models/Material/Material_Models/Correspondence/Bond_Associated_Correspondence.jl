# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

"""
    Bond_Associated_Correspondence

Bond-associated correspondence formulation [YangS2021](@cite): every bond is a point with
its own deformation gradient, strain and stress. The material laws are the laws per point
of the correspondence formulation (`Correspondence_Law`), called with a `BondPoint`.

One pass per node computes, for all bonds of the node, the bond deformation gradient, the
stress of the laws, the stress integral of the node and the bond forces.
"""
module Bond_Associated_Correspondence

using LinearAlgebra: Symmetric, eigen, Diagonal
using StaticArrays: SMatrix, SVector
using Polyester: @batch

using ........Data_Manager
using ........PeriLabExceptions: @abort
using .........ParameterSpec: model_parts
using ........Helpers: node_tensor, with_dof, MINBATCH
using ....Pre_Calculation.Pre_Bond_Associated_Correspondence: compute_weighted_volume!
using ..Correspondence_Law: BondPoint, bond_law_fields, has_point_laws, all_threaded,
                            apply_laws, point_strain, to_material_axes, to_global_axes

export fields_for_local_synchronization
export init_model
export compute_model

"""
    init_model(nodes, material)

Initializes the bond-associated correspondence fields. All material parts must be laws
per point (`has_point_law`).

- `nodes::AbstractVector{Int64}`: The block nodes.
- `material::BlockMaterial`: The typed block material (base, moduli, symmetry).
"""
function init_model(nodes::AbstractVector{Int64}, material)
    has_point_laws(model_parts(material.model)) ||
        @abort "Bond-associated correspondence needs material laws per point."
    material.base.accuracy_order === nothing ||
        Data_Manager.set_accuracy_order(material.base.accuracy_order)

    dof = Data_Manager.get_dof()
    Data_Manager.create_bond_tensor_state("Bond Strain", Float64, dof)
    Data_Manager.create_bond_tensor_state("Bond Cauchy Stress", Float64, dof)
    Data_Manager.create_constant_bond_tensor_state("Bond Strain Increment", Float64, dof)
    Data_Manager.create_constant_node_tensor_field("Integral Nodal Stress", Float64, dof)
    Data_Manager.create_bond_tensor_state("Bond Rotation Tensor", Float64, dof)

    nlist = Data_Manager.get_nlist()
    volume = Data_Manager.get_field("Volume")
    omega = Data_Manager.get_field("Influence Function")
    bond_damage = Data_Manager.get_bond_damage("NP1")
    weighted_volume = Data_Manager.create_constant_node_scalar_field("Weighted Volume",
                                                                     Float64)
    compute_weighted_volume!(weighted_volume, nodes, nlist, volume, bond_damage, omega)
end

"""
    fields_for_local_synchronization(model::String)

The bond deformation gradient and the stress integral read the weighted deformation
gradient and the weighted volume of the neighbors: both are exchanged.
"""
function fields_for_local_synchronization(model::String)
    download_from_cores = false
    upload_to_cores = true
    # created here, since the exchange needs them on every rank
    dof = Data_Manager.get_dof()
    Data_Manager.create_constant_node_tensor_field("Weighted Deformation Gradient",
                                                   Float64, dof)
    Data_Manager.create_constant_node_scalar_field("Weighted Volume", Float64)
    for field in ("Weighted Deformation Gradient", "Weighted Volume")
        Data_Manager.set_local_synch(model, field, download_from_cores, upload_to_cores)
    end
end

"""
    compute_model(nodes, material, block, time, dt)

Bond forces of `nodes`: one threaded pass per node (`compute_node!`).
"""
function compute_model(nodes::AbstractVector{Int64}, material, block::Int64,
                       time::Float64, dt::Float64)
    # with_dof: the dimension is static inside, the field bundle is concrete
    with_dof(D -> compute_nodes!(nodes, bond_point_fields(material, D, time, dt)))
    return nothing
end

"""
    bond_point_fields(material, Val(D), time, dt)

Fields of the bond-associated formulation, loaded once per call, with the material parts
and their `bond_law_fields`.
"""
function bond_point_fields(material, ::Val{D}, time::Float64, dt::Float64) where {D}
    parts = model_parts(material.model)
    return (dimension = Val(D),
            nlist = Data_Manager.get_nlist()::BondScalarState{Int64},
            volume = Data_Manager.get_field("Volume")::Vector{Float64},
            influence_function = Data_Manager.get_field("Influence Function")::BondScalarState{Float64},
            bond_damage = Data_Manager.get_bond_damage("NP1"),
            undeformed_bond = Data_Manager.get_field("Bond Geometry")::BondVectorState{Float64,
                                                                                       D},
            bond_length = Data_Manager.get_field("Bond Length")::BondScalarState{Float64},
            deformed_bond = Data_Manager.get_field("Deformed Bond Geometry",
                                                   "NP1")::BondVectorState{Float64,D},
            weighted_volume = Data_Manager.get_field("Weighted Volume")::Vector{Float64},
            gradient_weights = Data_Manager.get_field("Lagrangian Gradient Weights")::BondVectorState{Float64,
                                                                                                      D},
            weighted_deformation_gradient = Data_Manager.get_field("Weighted Deformation Gradient")::Array{Float64,
                                                                                                           3},
            deformation_gradient = bond_tensors("Bond Associated Deformation Gradient",
                                                Val(D)),
            rotation = Data_Manager.get_rotation(),
            rotation_tensor = bond_tensors("Bond Rotation Tensor", "NP1", Val(D)),
            strain_N = bond_tensors("Bond Strain", "N", Val(D)),
            strain_NP1 = bond_tensors("Bond Strain", "NP1", Val(D)),
            strain_increment = bond_tensors("Bond Strain Increment", Val(D)),
            stress_N = bond_tensors("Bond Cauchy Stress", "N", Val(D)),
            stress_NP1 = bond_tensors("Bond Cauchy Stress", "NP1", Val(D)),
            stress_integral = Data_Manager.get_field("Integral Nodal Stress")::Array{Float64,
                                                                                     3},
            bond_force = Data_Manager.get_field("Bond Forces")::BondVectorState{Float64,D},
            parts = parts,
            law_fields = map(part -> bond_law_fields(part, material, time, dt), parts))
end

function bond_tensors(name::String, ::Val{D}) where {D}
    Data_Manager.get_field(name)::BondTensorState{Float64,D,D * D}
end
function bond_tensors(name::String, time::String, ::Val{D}) where {D}
    Data_Manager.get_field(name, time)::BondTensorState{Float64,D,D * D}
end

function compute_nodes!(nodes::AbstractVector{Int64}, fields::NamedTuple)
    if all_threaded(fields.parts)
        @batch minbatch=MINBATCH for i in nodes
            compute_node!(fields, i)
        end
    else
        for i in nodes
            compute_node!(fields, i)
        end
    end
    return nothing
end

"""
    compute_node!(fields, i)

Stresses of all bonds of node `i` with the stress integral of the node
(`bond_stresses!`) and its bond forces. Writes only bond values of `i` and the stress
integral of `i`.
"""
function compute_node!(fields, i::Int64)
    integral = bond_stresses!(fields, i, fields.dimension)
    store_tensor!(fields.stress_integral, i, integral)
    bond_forces!(fields, i, integral)
    return nothing
end

"""
    bond_stresses!(fields, i, Val(D)) -> stress integral

For every bond `q` of node `i`: the bond deformation gradient, the Green-Lagrange strain
and its increment, and the stress of the laws (in the axes of the bond rotation tensor with
material orientations). Returns the stress integral of the node (`integral_term`).
"""
function bond_stresses!(fields, i::Int64, dimension::Val{D}) where {D}
    integral = zero(SMatrix{D,D,Float64,D * D})
    F_i = node_tensor(fields.weighted_deformation_gradient, i, dimension)
    # the bond arrays of node i once: indexing a VectorOfVectors inside the bond loop is
    # not hoisted by the compiler
    neighbors = fields.nlist[i]
    undeformed_bond = fields.undeformed_bond[i]
    deformed_bond = fields.deformed_bond[i]
    bond_length = fields.bond_length[i]
    bond_damage = fields.bond_damage[i]
    influence_function = fields.influence_function[i]
    deformation_gradient = fields.deformation_gradient[i]
    strain_N = fields.strain_N[i]
    stress_N = fields.stress_N[i]
    strain_NP1 = fields.strain_NP1[i]
    strain_increment = fields.strain_increment[i]
    stress_NP1 = fields.stress_NP1[i]
    inverse_weighted_volume = 0.5 / fields.weighted_volume[i]
    @inbounds for (q, j) in enumerate(neighbors)
        F_j = node_tensor(fields.weighted_deformation_gradient, j, dimension)
        F = bond_deformation_gradient(F_i, F_j, undeformed_bond[q], deformed_bond[q],
                                      bond_length[q])
        deformation_gradient[q] = F
        strain = point_strain(F, false)
        rotation = bond_rotation!(fields, i, q, F)
        increment = to_material_axes(strain - strain_N[q], rotation)
        stress_old = to_material_axes(stress_N[q], rotation)
        stress = apply_laws(fields.parts, fields.law_fields, BondPoint(i, q),
                            increment, stress_old, stress_old)
        strain_NP1[q] = strain
        strain_increment[q] = increment
        stress = to_global_axes(stress, rotation)
        stress_NP1[q] = stress
        # first Piola-Kirchhoff stress: the bond stress comes from the Green-Lagrange strain
        factor = fields.volume[j] * influence_function[q] * bond_damage[q] *
                 (inverse_weighted_volume + 0.5 / fields.weighted_volume[j])
        integral += integral_term(factor, F * stress, undeformed_bond[q], bond_length[q])
    end
    return integral
end

"""
    bond_deformation_gradient(F_i, F_j, ξ, y, L)

`F̄ + (y - F̄ ξ) ξᵀ / L²` with the mean `F̄ = (F_i + F_j)/2` of the weighted deformation
gradients of both nodes: the mean, corrected to map the bond `ξ` onto the deformed
bond `y`.
"""
@inline function bond_deformation_gradient(F_i::SMatrix{D,D,Float64},
                                           F_j::SMatrix{D,D,Float64},
                                           undeformed_bond::SVector{D,Float64},
                                           deformed_bond::SVector{D,Float64},
                                           bond_length::Float64) where {D}
    mean = 0.5 * (F_i + F_j)
    correction = (deformed_bond - mean * undeformed_bond) / (bond_length * bond_length)
    return mean + correction * undeformed_bond'
end

"""
    bond_rotation!(fields, i, q, F)

Rotation tensor `R = V⁻¹ F` of the polar decomposition of the bond deformation gradient
(stored as "Bond Rotation Tensor"), or `nothing` without material orientations.
"""
@inline function bond_rotation!(fields, i::Int64, q::Int64, F::SMatrix)
    fields.rotation || return nothing
    rotation = polar_rotation(F)
    fields.rotation_tensor[i][q] = rotation
    return rotation
end

"`R = V⁻¹ F` with the left stretch tensor `V = √(F Fᵀ)`."
function polar_rotation(F::SMatrix{D,D,Float64}) where {D}
    decomposition = eigen(Symmetric(F * F'))
    vectors = decomposition.vectors
    inverse_stretch = vectors * Diagonal(1 ./ sqrt.(decomposition.values)) * vectors'
    return inverse_stretch * F
end

"""
    integral_term(fields, i, q, j, P)

Term of bond `q` (neighbor `j`) in the stress integral of node `i`:
`V_j ω_q d_q (1/(2m_i) + 1/(2m_j)) P (I - ξ ξᵀ/L²)` with the first Piola-Kirchhoff stress
`P = F σ` of the bond and the weighted volumes `m`; zero for broken bonds.
"""
@inline function integral_term(fields, i::Int64, q::Int64, j::Int64,
                               piola::SMatrix{D,D,Float64}) where {D}
    factor = fields.volume[j] * fields.influence_function[i][q] * fields.bond_damage[i][q] *
             (0.5 / fields.weighted_volume[i] + 0.5 / fields.weighted_volume[j])
    return integral_term(factor, piola, fields.undeformed_bond[i][q],
                         fields.bond_length[i][q])
end

"`factor · P (I - ξ ξᵀ/L²)`; zero for `factor == 0` (broken bond)."
@inline function integral_term(factor::Float64, piola::SMatrix{D,D,Float64},
                               bond::SVector{D,Float64}, bond_length::Float64) where {D}
    factor == 0 && return zero(piola)
    # P (I - ξ ξᵀ/L²) = P - (P ξ) ξᵀ/L²
    return factor * (piola - (piola * bond) * (bond / (bond_length * bond_length))')
end

"""
    bond_forces!(fields, i, integral)

`t_q = S w_q + d_q ω_q/(m_i L_q²) F_q σ_q ξ_q` with the stress integral `S` of node `i` and
the Lagrangian gradient weights `w_q`; zero for broken bonds.
"""
function bond_forces!(fields, i::Int64, integral::SMatrix{D,D,Float64}) where {D}
    bond_force = fields.bond_force[i]
    bond_damage = fields.bond_damage[i]
    bond_length = fields.bond_length[i]
    influence_function = fields.influence_function[i]
    gradient_weights = fields.gradient_weights[i]
    deformation_gradient = fields.deformation_gradient[i]
    stress = fields.stress_NP1[i]
    undeformed_bond = fields.undeformed_bond[i]
    inverse_weighted_volume = 1 / fields.weighted_volume[i]
    @inbounds for q in eachindex(bond_force)
        damage = bond_damage[q]
        if damage == 0
            bond_force[q] = zero(SVector{D,Float64})
            continue
        end
        factor = damage * influence_function[q] * inverse_weighted_volume /
                 (bond_length[q] * bond_length[q])
        # F σ ξ as two matrix-vector products
        bond_force[q] = integral * gradient_weights[q] +
                        factor * (deformation_gradient[q] *
                         (stress[q] * undeformed_bond[q]))
    end
    return nothing
end

function store_tensor!(field::Array{Float64,3}, i::Int64, tensor::SMatrix{D,D}) where {D}
    @inbounds for n in 1:D, m in 1:D
        field[i, m, n] = tensor[m, n]
    end
    return nothing
end

end
