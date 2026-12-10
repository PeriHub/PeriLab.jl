# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

"""
    Correspondence_Law

Interface of a material law of the correspondence formulation at one point. The
formulation computes the strain increment, rotates it into the material axes, calls the
laws of all material parts in order and rotates the stress back; a law only sees tensors
in material axes.

A law (the parameter type `P` of a correspondence material part) implements

- `law_fields(p::P, material, time, dt) -> NamedTuple`: moduli, history fields and buffers,
  loaded once per call; with concrete types, so the bundle of all fields is not allocated
- `point_stress(p::P, fields, i, strain_increment, stress_N, stress) -> SMatrix`: stress of
  step N+1 of point `i` from the strain increment, the stress of step N and the stress of
  the preceding parts (`stress_N` for the first part); history variables are written to
  step N+1 only
- `point_stress_tangent(p::P, fields, i, strain_increment, stress_N, stress, tangent)
  -> FourthOrder`: algorithmic tangent `∂σ_{N+1}/∂Δε` of the part from the stress of the
  preceding parts and its tangent `tangent` (zero for the first part), consistent with
  `point_stress` of the same arguments; writes nothing
- `has_point_law(::Type{<:P}) = true`

and optionally

- `bond_law_fields(p::P, material, time, dt)`: fields for the bond-associated formulation,
  whose points are bonds (`BondPoint`); history variables are then bond fields. Laws read
  node values at `node_of(point)` and history values with `history`/`store_history!`

- `threaded_law(::Type{<:P}) = false`: the points are computed serially (laws calling
  subroutines that need not be thread safe, e.g. UMAT)
- `has_law_tangent(::Type{<:P}) = false`: no `point_stress_tangent` (e.g. VUMAT)
"""
module Correspondence_Law

using StaticArrays: SMatrix
using LinearAlgebra: I

export law_fields, bond_law_fields, partition_law_fields, point_stress,
       point_stress_tangent, has_point_law,
       threaded_law, has_law_tangent
export BondPoint, PartitionPoint, node_of, history, store_history!
export has_point_laws, all_threaded, apply_laws, chain_tangents, point_strain,
       to_material_axes, to_global_axes

function law_fields end
function point_stress end
function point_stress_tangent end

"""
    bond_law_fields(p, material, time, dt)

`law_fields` for the points of the bond-associated formulation (`BondPoint`); laws with
history variables return bond fields here. Defaults to `law_fields`.
"""
bond_law_fields(p, material, time::Float64, dt::Float64) = law_fields(p, material, time, dt)

"""
    partition_law_fields(p, material, time, dt)

`law_fields` for the points of the horizon-partition formulation (`PartitionPoint`); laws
with history variables return fields of size (partitions, nodes) here. Defaults to
`law_fields`.
"""
function partition_law_fields(p, material, time::Float64, dt::Float64)
    law_fields(p, material, time, dt)
end

"Whether the correspondence material part with parameters of type `T` is a law per point."
has_point_law(::Type) = false

"Whether the points of a law of type `T` may be computed in parallel threads."
threaded_law(::Type) = true

"Whether a law of type `T` provides `point_stress_tangent`."
has_law_tangent(::Type) = true

############################################################################################
# points

"""
    BondPoint(node, bond)

Point of the bond-associated formulation: bond `bond` of node `node`. A point of the
correspondence formulation is the node index itself.
"""
struct BondPoint
    node::Int64
    bond::Int64
end

"""
    PartitionPoint(node, partition)

Point of the horizon-partition formulation: partition `partition` of the horizon of node
`node`.
"""
struct PartitionPoint
    node::Int64
    partition::Int64
end

const Point = Union{Int64,BondPoint,PartitionPoint}

"Node of a point: moduli, coordinates and other node values are read there."
node_of(i::Int64) = i
node_of(point::BondPoint) = point.node
node_of(point::PartitionPoint) = point.node

"History value of a point (node field or bond field)."
history(field, i::Int64) = field[i]
history(field, point::BondPoint) = field[point.node][point.bond]
history(field, point::PartitionPoint) = field[point.partition, point.node]

"Stores the history value of a point."
store_history!(field, i::Int64, value) = (field[i] = value; nothing)
function store_history!(field, point::BondPoint, value)
    field[point.node][point.bond] = value
    return nothing
end
function store_history!(field, point::PartitionPoint, value)
    field[point.partition, point.node] = value
    return nothing
end

############################################################################################
# laws of all parts at one point

"Whether all material parts are laws per point (`has_point_law`)."
has_point_laws(parts::Tuple) = all(part -> has_point_law(typeof(part)), parts)

"Whether the points of all parts may be computed in parallel threads (`threaded_law`)."
all_threaded(parts::Tuple) = all(part -> threaded_law(typeof(part)), parts)

"Stress after the laws of all parts, in order; each part gets the stress of the preceding."
@inline apply_laws(::Tuple{}, ::Tuple{}, point::Point, strain_increment, stress_N,
                   stress) = stress
@inline function apply_laws(parts::Tuple, law_fields::Tuple, point::Point, strain_increment,
                            stress_N, stress)
    stress = point_stress(first(parts), first(law_fields), point, strain_increment,
                          stress_N, stress)
    return apply_laws(Base.tail(parts), Base.tail(law_fields), point, strain_increment,
                      stress_N, stress)
end

"""
    chain_tangents(parts, law_fields, point, strain_increment, stress_N, stress, tangent)

Tangent after the laws of all parts: each part gets the stress of the preceding parts and
its tangent. The stresses are recomputed with `point_stress`, which writes the same
history values of step N+1 as the stress update.
"""
function chain_tangents(::Tuple{}, ::Tuple{}, point::Point, strain_increment, stress_N,
                        stress, tangent)
    return tangent
end
function chain_tangents(parts::Tuple, law_fields::Tuple, point::Point, strain_increment,
                        stress_N, stress, tangent)
    part, part_fields = first(parts), first(law_fields)
    tangent = point_stress_tangent(part, part_fields, point, strain_increment, stress_N,
                                   stress, tangent)
    isempty(Base.tail(parts)) && return tangent
    stress = point_stress(part, part_fields, point, strain_increment, stress_N, stress)
    return chain_tangents(Base.tail(parts), Base.tail(law_fields), point, strain_increment,
                          stress_N, stress, tangent)
end

"""
    point_strain(F, linear_strain)

Green-Lagrange strain `½(FᵀF - I)`, or the linear strain `½(F + Fᵀ) - I`.
"""
@inline function point_strain(F::SMatrix{D,D,Float64}, linear_strain::Bool) where {D}
    identity = SMatrix{D,D,Float64}(I)
    linear_strain && return 0.5 * (F + F') - identity
    return 0.5 * (F' * F - identity)
end

"`R T Rᵀ`: tensor in the material axes of the rotation tensor `R`."
to_material_axes(tensor::SMatrix, ::Nothing) = tensor
to_material_axes(tensor::SMatrix, rotation::SMatrix) = rotation * tensor * rotation'

"`Rᵀ T R`: tensor of the material axes in the global axes."
to_global_axes(tensor::SMatrix, ::Nothing) = tensor
to_global_axes(tensor::SMatrix, rotation::SMatrix) = rotation' * tensor * rotation

end
