# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

# Correspondence formulation (included in module Correspondence): bond forces of one point
# from its deformation gradient and stress, including the zero energy control, and their
# tangent with respect to the bond displacements.

"""
    formulation_fields(material)

Fields of the correspondence formulation, loaded once per call. The zero energy control
fields are `nothing` without a control.
"""
function formulation_fields(material)
    has_control = Data_Manager.has_key("Zero Energy Stiffness")
    return (deformation_gradient = Data_Manager.get_field("Deformation Gradient"),
            inverse_shape_tensor = Data_Manager.get_field("Inverse Shape Tensor"),
            stress = Data_Manager.get_field("Cauchy Stress", "NP1"),
            undeformed_bond = Data_Manager.get_field("Bond Geometry"),
            deformed_bond = Data_Manager.get_field("Deformed Bond Geometry", "NP1"),
            influence_function = Data_Manager.get_field("Influence Function"),
            bond_damage = Data_Manager.get_bond_damage("NP1"),
            bond_force = Data_Manager.get_field("Bond Forces"),
            zero_energy_stiffness = has_control ?
                                    Data_Manager.get_field("Zero Energy Stiffness") :
                                    nothing,
            zero_energy_reference = Data_Manager.has_key("Zero Energy Reference") ?
                                    Data_Manager.get_field("Zero Energy Reference") :
                                    nothing,
            linear_strain = material.base.linear_strain)
end

# function barrier: the field types are concrete inside
function compute_bond_forces!(nodes::AbstractVector{Int64}, fields)
    @batch minbatch=MINBATCH for i in nodes
        bond_forces!(fields.bond_force[i], fields, i)
    end
    return nothing
end

"""
    bond_forces!(bond_force_i, fields, i::Int64)

Bond forces of point `i`,

``t_q = d_q \\omega_q P K^{-1} \\xi_q - \\omega_q Z (F \\xi_q - y_q) + \\omega_q Z r^*_q``

with the first Piola-Kirchhoff stress `P = F S` (`P = σ` with `Linear Strain`), the inverse
shape tensor `K⁻¹`, the undeformed and deformed bonds `ξ_q`, `y_q`, and the zero energy
control [WanJ2019](@cite) with the stiffness `Z` (and the reference `r*` of the static
thermo-mechanics). "Cauchy Stress" holds `S`; `P Fᵀ = F S Fᵀ` is symmetric. A singular
`F` (point without bonds) gives `P = 0`.
"""
function bond_forces!(bond_force_i::AbstractVector{<:SVector{D}}, fields,
                      i::Int64) where {D}
    deformation_gradient = node_tensor(fields.deformation_gradient, i, Val(D))
    stress_map = first_piola_stress(fields, deformation_gradient, i) *
                 node_tensor(fields.inverse_shape_tensor, i, Val(D))
    undeformed_bond = fields.undeformed_bond[i]
    influence_function = fields.influence_function[i]
    damage = fields.bond_damage[i]
    @inbounds @fastmath for q in eachindex(bond_force_i)
        bond_force_i[q] = (damage[q] * influence_function[q]) *
                          (stress_map * undeformed_bond[q])
    end
    add_zero_energy_forces!(bond_force_i, fields.zero_energy_stiffness, fields,
                            deformation_gradient, i)
    return nothing
end

function first_piola_stress(fields, deformation_gradient::SMatrix{D,D}, i::Int64) where {D}
    second_piola_stress = node_tensor(fields.stress, i, Val(D))
    # Linear Strain is geometrically linear: P = σ (F = I), consistent with the linear
    # stiffness matrix of the matrix based solvers
    fields.linear_strain && return second_piola_stress
    return deformation_gradient * second_piola_stress
end

add_zero_energy_forces!(bond_force_i, ::Nothing, fields, deformation_gradient, i) = nothing

"Zero energy control forces `-ω Z (F ξ - y) + ω Z r*` of point `i`."
function add_zero_energy_forces!(bond_force_i::AbstractVector{<:SVector{D}},
                                 zero_energy_stiffness::NodeTensorField{Float64}, fields,
                                 deformation_gradient::SMatrix{D,D}, i::Int64) where {D}
    stiffness = node_tensor(zero_energy_stiffness, i, Val(D))
    undeformed_bond = fields.undeformed_bond[i]
    deformed_bond = fields.deformed_bond[i]
    influence_function = fields.influence_function[i]
    @inbounds @fastmath for q in eachindex(bond_force_i)
        bond_force_i[q] -= influence_function[q] *
                           (stiffness *
                            (deformation_gradient * undeformed_bond[q] - deformed_bond[q]))
    end
    add_reference_forces!(bond_force_i, fields.zero_energy_reference, stiffness,
                          influence_function, i)
    return nothing
end

function add_reference_forces!(bond_force_i, ::Nothing, stiffness, influence_function,
                               i::Int64)
    nothing
end

function add_reference_forces!(bond_force_i, reference::BondField, stiffness,
                               influence_function,
                               i::Int64)
    @inbounds for q in eachindex(bond_force_i)
        bond_force_i[q] += influence_function[q] * (stiffness * reference[i][q])
    end
    return nothing
end

############################################################################################
# tangent

"""
    tangent_buffer(Val(D))

`ElementTangent` of the correspondence formulation in `D` dimensions. The point quantity is
the deformation gradient, twice: once for the stress, once for the zero energy control
(`R = 2D²`, see `compute_tangent!`).
"""
tangent_buffer(::Val{D}) where {D} = ElementTangent(Val(D), Val(2 * D * D))

"""
    tangent_available(material) -> Bool

Whether `compute_tangent!` is available for the block material: all parts are Correspondence
Elastic and the material has no orientation.
"""
function tangent_available(material)
    return !Data_Manager.get_rotation() &&
           all(part -> nameof(typeof(part)) === :CorrespondenceElasticParams,
               model_parts(material.model))
end

"""
    compute_tangent!(tangent::ElementTangent, fields, i::Int64)

Tangent of the bond forces of point `i` (`bond_forces!`) with respect to the bond
displacements `η_p`. The bonds are coupled through the deformation gradient,
`∂F/∂η_p = (·) b_pᵀ` with `b_p = ω_p d_p V_(j_p) K⁻¹ ξ_p`, i.e. `vec(dF) = G_p η_p` with
`G_p = b_p ⊗ I`. With `a_q = K⁻¹ ξ_q` and `𝔸 = ∂P/∂F`:

- `B_q = ω_q Z`
- `L_q = [d_q ω_q (a_qᵀ ⊗ I)   -ω_q (ξ_qᵀ ⊗ Z)]`, `P = diag(𝔸, I)`, `G_p = [b_p ⊗ I; b_p ⊗ I]`

Needs `fields` from `tangent_fields`; the stresses must belong to the same state as the
deformation gradient (call after `compute_model`).
"""
function compute_tangent!(tangent::ElementTangent{D}, fields, i::Int64) where {D}
    deformation_gradient = node_tensor(fields.deformation_gradient, i, Val(D))
    inverse_shape_tensor = node_tensor(fields.inverse_shape_tensor, i, Val(D))
    zero_energy_stiffness = control_stiffness(fields.zero_energy_stiffness, i, Val(D))
    stress_tangent = first_piola_tangent(fields, deformation_gradient, i)
    tangent.point_tangent = block_diagonal(stress_tangent,
                                           SMatrix{D * D,D * D,Float64}(I))
    identity_matrix = SMatrix{D,D,Float64}(I)
    neighbors = fields.nlist[i]
    @inbounds for q in eachindex(tangent.bond_stiffness)
        bond = fields.undeformed_bond[i][q]
        influence_function = fields.influence_function[i][q]
        damage = fields.bond_damage[i][q]
        shape_bond = inverse_shape_tensor * bond
        weight = influence_function * damage * fields.volume[neighbors[q]]
        tangent.bond_stiffness[q] = influence_function * zero_energy_stiffness
        tangent.force_operator[q] = hcat(damage * influence_function *
                                         kron_row(shape_bond, identity_matrix),
                                         -influence_function *
                                         kron_row(bond, zero_energy_stiffness))
        gradient_operator = kron_column(weight * shape_bond, identity_matrix)
        tangent.strain_operator[q] = vcat(gradient_operator, gradient_operator)
    end
    return tangent
end

"Fields of `formulation_fields` and those the tangent needs in addition."
function tangent_fields(material)
    return merge(formulation_fields(material),
                 (nlist = Data_Manager.get_nlist(),
                  volume = Data_Manager.get_field("Volume"),
                  material_stiffness = Data_Manager.get_field("Material Gradient")))
end

control_stiffness(::Nothing, i::Int64, ::Val{D}) where {D} = zero(SMatrix{D,D,Float64})
function control_stiffness(stiffness, i::Int64, ::Val{D}) where {D}
    node_tensor(stiffness, i,
                Val(D))
end

"""
    first_piola_tangent(fields, F, i)

`𝔸 = ∂vec(P)/∂vec(F)` (column major) of the elastic stress update `S = S_N + C : ΔE`:

- `Linear Strain` (`P = σ`): `𝔸_(ij)(kl) = C_ijkl`
- otherwise (`P = F S`, `E = ½(FᵀF - I)`): `𝔸_(ij)(kl) = δ_ik S_lj + Σ_(a,m) F_ia C_ajml F_km`
"""
function first_piola_tangent(fields, deformation_gradient::SMatrix{D,D},
                             point::Int64) where {D}
    tangent = zero(MMatrix{D * D,D * D,Float64})
    stress = node_tensor(fields.stress, point, Val(D))
    stiffness = fields.material_stiffness
    for l in 1:D, k in 1:D, j in 1:D, i in 1:D
        if fields.linear_strain
            value = elastic_modulus(stiffness, point, i, j, k, l, Val(D))
        else
            value = (i == k ? stress[l, j] : 0.0)
            for m in 1:D, a in 1:D
                value += deformation_gradient[i, a] *
                         elastic_modulus(stiffness, point, a, j, m, l, Val(D)) *
                         deformation_gradient[k, m]
            end
        end
        tangent[i + (j - 1) * D, k + (l - 1) * D] = value
    end
    return SMatrix(tangent)
end

"`C_ijkl` of point `n` from its Voigt matrix (stress = C · engineering strain)."
@inline function elastic_modulus(stiffness, n::Int64, i, j, k, l, ::Val{D}) where {D}
    return @inbounds stiffness[n, voigt_index(i, j, Val(D)), voigt_index(k, l, Val(D))]
end
@inline voigt_index(i, j, ::Val{2}) = i == j ? i : 3
@inline voigt_index(i, j, ::Val{3}) = i == j ? i : 9 - i - j

"`aᵀ ⊗ M` (`D × D²`): `vec(M X a) = (aᵀ ⊗ M) vec(X)`."
kron_row(a::SVector{D}, M::SMatrix{D,D}) where {D} = hcat(ntuple(k -> a[k] * M, Val(D))...)

"`b ⊗ M` (`D² × D`): `vec(M u bᵀ) = (b ⊗ M) u`."
function kron_column(b::SVector{D}, M::SMatrix{D,D}) where {D}
    vcat(ntuple(k -> b[k] * M,
                Val(D))...)
end

function block_diagonal(A::SMatrix{N,N}, B::SMatrix{N,N}) where {N}
    zero_block = zero(SMatrix{N,N,Float64})
    return vcat(hcat(A, zero_block), hcat(zero_block, B))
end
