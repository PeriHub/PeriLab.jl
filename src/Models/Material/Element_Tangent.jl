# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

"""
    Element_Tangent

Tangent of the bond forces of one neighborhood in factored form (see the developer page
*Material interface: forces and tangent*). For the bonds `q, p` of point `i` with the bond
displacements `η_p = u_(j_p) - u_i`

    ∂t_q/∂η_p = δ_qp B_q + L_q P G_p

- `B_q` (`bond_stiffness`, `D × D`): part of bond `q` on its own
- `L_q` (`force_operator`, `D × R`): reaction of `t_q` to the point quantity
- `P` (`point_tangent`, `R × R`): tangent of the point quantity
- `G_p` (`strain_operator`, `R × D`): derivative of the point quantity w.r.t. `η_p`

`R` is the size of the point quantity: 0 for bond-based, 1 (dilatation) for ordinary
state-based models. Volumes and bond damage of the force distribution are not part of it.
"""
module Element_Tangent

using StaticArrays: SMatrix

export ElementTangent, resize_tangent!, compute_tangent!, has_tangent, coupling_size

"""
    ElementTangent{D,R}

Buffer for the tangent of one neighborhood, reused for every point. Create it with
`ElementTangent(Val(D), Val(R))` and size it with `resize_tangent!` before
`compute_tangent!` fills it.
"""
mutable struct ElementTangent{D,R,DD,DR,RR}
    const neighbors::Vector{Int64}
    const bond_stiffness::Vector{SMatrix{D,D,Float64,DD}}
    const force_operator::Vector{SMatrix{D,R,Float64,DR}}
    const strain_operator::Vector{SMatrix{R,D,Float64,DR}}
    point_tangent::SMatrix{R,R,Float64,RR}
end

function ElementTangent(::Val{D}, ::Val{R}) where {D,R}
    return ElementTangent{D,R,D * D,D * R,R * R}(Int64[],
                                                 SMatrix{D,D,Float64,D * D}[],
                                                 SMatrix{D,R,Float64,D * R}[],
                                                 SMatrix{R,D,Float64,D * R}[],
                                                 zero(SMatrix{R,R,Float64,R * R}))
end

"""
    resize_tangent!(tangent, neighbors)

Sets the neighbors of the next point and resizes the bond parts to their number.
"""
function resize_tangent!(tangent::ElementTangent, neighbors::AbstractVector{Int64})
    number_of_bonds = length(neighbors)
    resize!(tangent.neighbors, number_of_bonds)
    copyto!(tangent.neighbors, neighbors)
    resize!(tangent.bond_stiffness, number_of_bonds)
    resize!(tangent.force_operator, number_of_bonds)
    resize!(tangent.strain_operator, number_of_bonds)
    return tangent
end

"""
    compute_tangent!(tangent, params, fields, i)

Fills `tangent` with the tangent of the bond forces of point `i`. Implemented by the
material models that have a tangent (`has_tangent`).
"""
function compute_tangent! end

"Whether the material model with parameters of type `T` implements `compute_tangent!`."
has_tangent(::Type) = false

"Size `R` of the point quantity that couples the bonds of a model (0: no coupling)."
coupling_size(::Type) = 0

end
