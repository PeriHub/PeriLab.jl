# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

module Helpers

using PointNeighbors: GridNeighborhoodSearch, initialize_grid!, foreach_neighbor
#using Tensors
using ProgressBars: ProgressBar
using LinearAlgebra: Adjoint, dot, det, norm, pinv, eigvals, inv, normalize, cross, diagm,
                     cholesky, tr
using StaticArrays: MMatrix, MVector, SMatrix, @SMatrix, SVector, @SVector
using ArraysOfArrays: flatview
using CDDLib
using Polyhedra: MixedMatHRep, polyhedron, vrep, hrep
using Base.Threads: @threads
using Polyester: @batch
# minimum nodes per thread of the threaded node loops; smaller blocks run serially
const MINBATCH = 64
using ..Data_Manager
using ..PeriLabExceptions: @abort
using TimerOutputs: @timeit
export qdim
export check_inf_or_nan
export compute_geometry
export find_active_nodes
export compute_label
export each_call
export node_tensor
export with_dof
export find_inverse_bond_index!
export get_active_update_nodes
export MINBATCH
export find_indices
export find_inverse_bond_id
export get_block_nodes
export matrix_style
export get_fourth_order
export progress_bar
export invert
export compute_distance_and_normals
export rotate
export sub_in_place!
export add_in_place!
export div_in_place!
export normalize_in_place!
export fastdot
export fast_mul!
export mat_mul!
export get_mapping
export get_ring
export get_hexagon
# export nearest_point_id
export get_shared_horizon
export matrix_to_voigt
export matrix_to_engineering_voigt
export voigt_to_matrix
export voigt_to_matrix!
export matrix_to_vector
export matrix_to_vector_of_vector
export vector_to_matrix
export get_update_nodes
const MAPPING_2D = @SMatrix [1 1; 2 2; 2 1]
const MAPPING_3D = @SMatrix [1 1; 2 2; 3 3; 2 3; 1 3; 1 2]

function get_update_nodes(active_list,
                          update_list,
                          nodes,
                          update_nodes,
                          active_nodes,
                          active_model_name)
    if active_model_name == "Damage Model"
        return active_nodes
    else
        return get_active_update_nodes(active_list, update_list, nodes, update_nodes)
    end
end

@inline function get_mapping(dof::Int64)
    if dof == 2
        return MAPPING_2D
    elseif dof == 3
        return MAPPING_3D
    else
        @abort "$dof is no valid mapping option."
    end
end
function get_shared_horizon(id::Int64)::Float64
    horizon::Matrix{Float64} = Data_Manager.get_field("Shared Horizon")
    return horizon[id]
end

"""
	compute_geometry(points::Union{Matrix{Float64},Matrix{Int64}})

Returns a polyhedron object in 2D or 3D. To do so the matrix form of storing the geometry is transfered in a Vector{Vector}. This form is than transformed in a V-representation of the Polyhedra.jl package.

# Arguments
- `points::Union{Matrix{Float64},Matrix{Int64}}`: Points which form the polyhedron.
# Returns
- ``: polyhedron
"""

function compute_geometry(points::Union{Matrix{Float64},Matrix{Int64}})
    return polyhedron(vrep(matrix_to_vector_of_vector(points)))
end

"""
	compute_surface_nodes_and_connections(points::Union{Matrix{Float64},Matrix{Int64}},
											   poly, free_surfaces::Vector{Int64})

Computes the points which are connected free surfaces (()).
This function is used for contact search purposes. The free surface nodes are used to compute the nearest neighbors. The connections and underlying points are needed for the contact algorithm. They are a subset of the surface points to create the polyhedron and the only ones which can be in contact.

# Arguments
- `points::Union{Matrix{Float64},Matrix{Int64}}`: Points which form the polyhedron.
- `poly`: Polyhedron object.
- `free_surfaces::Vector{Int64}`: List of the free surfaces of the polyhedron.

# Returns
- `connections`: Tthe connections to the free surfaces. There can be more surface points than connections.
"""
function compute_free_surface_nodes(points::Union{Matrix{Float64},Matrix{Int64}},
                                    ids::Vector{Int64},
                                    free_surfaces::Vector{Int64})
    poly = compute_geometry(points[ids, :])
    normals, offset = get_surface_information(poly)
    free_nodes = Vector{Int64}([])
    for pID in ids
        for id in free_surfaces
            if length(offset) < id #TODO: check this condition
                @abort "Surface ID $id is not defined"
            end
            if isapprox(dot(normals[id, :], points[pID, :]) - offset[id], 0; atol = 1e-6)
                # connections only to the free surfaces.
                append!(free_nodes, pID)
            end
        end
    end
    # not possible; deformation leads to a switch in surface numbers
    # a node on two free surfaces (an edge or corner) is one free node
    return unique!(sort!(free_nodes))
end

# taken from peridigm
function compute_distance_and_normals(p1, p2)
    distance = norm(p2 - p1)
    return distance, (p2 - p1) ./ distance
end

function get_surface_information(poly)
    h = MixedMatHRep(hrep(poly))
    normals, b = h.A, h.b
    for i in eachindex(b)
        b[i] /= norm(normals[i, :])
        normals[i, :] ./= norm(normals[i, :])
    end
    return normals, b
end

"""
	remove_ids(dict::Dict{Int64,Int64}, numbers::Vector{Int64})

Remove multiple keys in a Vector from a Dict.

# Arguments
- `dict::Dict{Int64,Int64}`: Dictionary with ids
- `numbers::Vector{Int64}`: Ids to remove
# Returns
updated dict
"""

function remove_ids(dict::Dict{Int64,Int64}, numbers::Vector{Int64})
    for num in numbers
        delete!(dict, num)
    end
end

function remove_ids(vec::Vector{Int64}, numbers::Vector{Int64})
    filter!(x -> !(x in numbers), vec)
end

"""
	get_block_nodes(block_ids, nnodes)

Returns a dictionary mapping block IDs to collections of nodes.

# Arguments
- `block_ids::Vector{Int64}`: A vector of block IDs
- `nnodes::Int64`: The number of nodes
# Returns
- `block_nodes::Dict{Int64,Vector{Int64}}`: A dictionary mapping block IDs to collections of nodes
"""
function get_block_nodes(block_ids, nnodes)
    block_nodes = Dict{Int64,Vector{Int64}}()
    for i in unique(block_ids[1:nnodes])
        block_nodes[i] = find_indices(block_ids[1:nnodes], i)
    end
    return block_nodes
end
function get_nearest_neighbors(nodes,
                               dof::Int64,
                               system_coordinates,
                               neighbor_coordinates,
                               radius::Union{Int64,Float64,Vector{Float64},Vector{Int64}},
                               neighborList,
                               diffent_lists = false;
                               mesh_scaling::Vector{Float64} = [1.0, 1.0, 1.0])
    nhs = GridNeighborhoodSearch{dof}(search_radius = maximum(radius),
                                      n_points = length(nodes))
    if mesh_scaling != [1.0, 1.0, 1.0]
        U = diagm(0 => mesh_scaling)

        coords_sys = U * system_coordinates'
        coords_nb = U * neighbor_coordinates'

    else
        coords_sys = system_coordinates'
        coords_nb = neighbor_coordinates'
    end
    # the grid holds the potential neighbors (initializing it with the system points first
    # was overwritten right away)
    initialize_grid!(nhs, coords_nb)

    # the grid is only read, every node fills its own list
    Threads.@threads for iID in nodes
        neighbors = Int64[]
        foreach_neighbor(coords_sys,# System coordinates -> must be transpose for the datamanager definition
                         coords_nb,# Potential neighbor coordinates -> must be transpose for the datamanager definition
                         nhs,
                         iID,
                         search_radius = radius isa AbstractVector ? radius[iID] : radius
                         ) do i,
                              j,
                              _,
                              L
            if i != j || diffent_lists
                push!(neighbors, j)
            end
        end
        neighborList[iID] = neighbors
    end
    return neighborList, all(iID -> isempty(neighborList[iID]), nodes)
end

# Element corners are in tensor-grid order: corner 1 + bx + 2by (+ 4bz) sits at (bx, by, bz).
# The Kuhn simplices (one per axis order) run from corner 1 to the last corner and tile the
# element exactly if its faces are planar.
const _KUHN_2D = ((1, 2), (2, 1))
const _KUHN_3D = ((1, 2, 4), (1, 4, 2), (2, 1, 4), (2, 4, 1), (4, 1, 2), (4, 2, 1))

# inside or on the simplex v0 + edges: barycentric coordinates in [0, 1] up to round-off
function _in_simplex(p::SVector{N}, v0::SVector{N}, edges::SMatrix{N,N}) where {N}
    abs(det(edges)) <= eps() * maximum(abs, edges)^N && return false
    λ = edges \ (p - v0)
    return all(>=(-1e-10), λ) && sum(λ) <= 1 + 1e-10
end

function _in_element(point, coor, topo, ::Val{N}, kuhn) where {N}
    p = SVector{N}(ntuple(i -> Float64(point[i]), N))
    corner(k) = SVector{N}(ntuple(i -> Float64(coor[topo[k], i]), N))
    v0 = corner(1)
    for order in kuhn
        offsets = cumsum(SVector(order))
        edges = SMatrix{N,N}(hcat(ntuple(j -> corner(1 + offsets[j]) - v0, N)...))
        _in_simplex(p, v0, edges) && return true
    end
    return false
end

find_point_in_polygon(point, coor, topo) = _in_element(point, coor, topo, Val(2), _KUHN_2D)

function find_point_in_hexagon(point::Vector{Float64}, coor::Matrix{Float64},
                               topo::Vector{Int64})
    return _in_element(point, coor, topo, Val(3), _KUHN_3D)
end

"""
	get_hexagon(coor::Union{Matrix{Float64},Matrix{Int64}}, topo::Vector{Int64})

Corner coordinates (8 × 3) of a hexahedral element, used to compute its centroid.
"""
function get_hexagon(coor::Matrix{T}, topo::Vector{Int64}) where {T<:Union{Int64,Float64}}
    return coor[topo[1:8], 1:3]
end

"""
	get_ring(coor::Union{Matrix{Float64},Matrix{Int64}}, topo::Vector{Int64})

Corner coordinates (4 × 2) of a quadrilateral element, used to compute its centroid.
"""
function get_ring(coor::Matrix{T}, topo::Vector{Int64}) where {T<:Union{Int64,Float64}}
    return coor[topo[1:4], 1:2]
end

# mean of the element corners
function get_centroid(corners::AbstractMatrix, dof)
    Tuple(sum(corners[:, k]) / size(corners, 1)
          for k in 1:dof)
end
"""
	create_centroid_and_search_radius(coor::Union{Matrix{Float64},Matrix{Int64}},
									  el_topology::Matrix{Int64},
									  dof::Int64,
									  fu)

Computes the centroid and Contact Radius for each element in a given mesh.

# Arguments
- `coor::Union{Matrix{Float64}, Matrix{Int64}}`:   A matrix of size `(N x dof)`, where each row represents the coordinates of a point in the space.
- `el_topology::Matrix{Int64}`:   A matrix of size `(M x num_nodes)`, where each row contains the indices of points that define an element.
- `dof::Int64`:   The number of spatial dimensions (degrees of freedom), e.g., `2` for 2D and `3` for 3D.
- `fu`:   A function of four point 2D surface or eight point 3D volume.

# Returns
- `el_centroid::Matrix{Float64}`:
  A matrix of size `(M × dof)`, where each row represents the centroid of an element.
- `search_radius::Vector{Float64}`:
  A vector of size `M`, where each entry is the maximum distance from the element centroid to any of its nodes.
"""
function create_centroid_and_search_radius(coor::Union{Matrix{Float64},Matrix{Int64}},
                                           el_topology::Matrix{Int64},
                                           dof::Int64,
                                           fu)
    el_centroid = zeros(Float64, size(el_topology)[1], dof)
    search_radius = zeros(Float64, size(el_topology)[1])
    for iel in eachindex(el_topology[:, 1])
        topo = el_topology[iel, :]
        el_centroid[iel, :] .= get_centroid(fu(coor, topo), dof)
        search_radius[iel] = maximum([norm(el_centroid[iel, :] .- p)
                                      for p in eachrow(coor[topo, :])]) * 1.01 #Increased slightly for nodes on element edges.
    end
    return el_centroid, search_radius
end

function find_point_in_element(el_topology, pd_nodes, near_points, coor, fu, coupling_type,
                               coupling_dict)
    @inbounds @fastmath for iel in axes(el_topology, 1)
        topo = el_topology[iel, :]
        for point in near_points[iel]
            pd_node_id = pd_nodes[point]
            if haskey(coupling_dict, pd_node_id)
                # only of elment per point for coupling
                continue
            end
            coupling_type[pd_node_id] = 1
            if fu(coor[pd_node_id, :], coor, topo)
                coupling_dict[pd_node_id] = iel
                coupling_type[pd_node_id] = 2
            end
        end
    end
    return coupling_dict
end

function matrix_diff!(s3::AbstractArray{Float64,3}, nodes::AbstractVector{Int64},
                      s2::AbstractArray{Float64,3},
                      s1::AbstractArray{Float64,3})
    @inbounds for iID in nodes
        @inbounds @fastmath for m in axes(s1, 2), n in axes(s1, 3)
            s3[iID, m, n] = s2[iID, m, n] - s1[iID, m, n]
        end
    end
end

@inline function fast_mul!(stress_NP1::AbstractMatrix{Float64},
                           C::AbstractMatrix{Float64},
                           strain_increment::AbstractMatrix{Float64},
                           stress_N::AbstractMatrix{Float64},
                           mapping::SMatrix)
    @inbounds @fastmath for m in axes(mapping, 1)
        i = mapping[m, 1]
        j = mapping[m, 2]
        sNP1 = stress_N[i, j]

        for k in axes(mapping, 1)
            ki = mapping[k, 1]
            kj = mapping[k, 2]
            sNP1 += C[m, k] * strain_increment[ki, kj]
        end

        stress_NP1[i, j] = sNP1
        # Only set symmetric component if i != j
        if i != j
            stress_NP1[j, i] = sNP1
        end
    end
end

function mat_mul!(C::AbstractMatrix{T}, A::AbstractMatrix{T},
                  B::AbstractMatrix{T}) where {T<:Float64}
    @inbounds @fastmath for m in axes(A, 1), n in axes(B, 2)
        Cmn = zero(T)
        for k in axes(A, 2)
            Cmn += A[m, k] * B[k, n]
        end
        C[m, n] = Cmn
    end
end

function add_in_place!(C::AbstractMatrix{T},
                       A::AbstractVector{<:AbstractVector{T}},
                       B::AbstractVector{<:AbstractVector{T}},
                       factor = 1) where {T<:Union{Int64,Float64}}
    m = length(A)
    n = length(A[1])

    for i in 1:n
        for j in 1:n
            for k in 1:m
                C[i, j] += A[k][i] * B[k][j] * factor
            end
        end
    end

    return C
end
function get_MMatrix(len::Int64)
    if len == 4
        return MMatrix{2,2}(zeros(Float64, 2, 2))
    elseif len == 9
        return MMatrix{3,3}(zeros(Float64, 3, 3))
    elseif len == 36
        return MMatrix{6,6}(zeros(Float64, 6, 6))
    else
        @abort "MMatrix length $len not pre-allocated. Please add your size to helper.jl in get_MMatrix."
    end
end
function mul_in_place!(C::Vector{T}, A::Vector{T},
                       B::Vector{Bool}) where {T<:Union{Int64,Float64,Bool}}
    # Check if dimensions match
    @assert length(C) == length(A) == length(B)

    @inbounds for i in eachindex(A)
        C[i] = A[i] * B[i]
    end
end
# one node of a vector state: C[i] = A[i] * B[i] with a scalar B[i] per bond
function mul_in_place!(C::AbstractVector{SVector{D,T}}, A::AbstractVector{SVector{D,T}},
                       B::AbstractVector{T}) where {D,T<:Union{Int64,Float64,Bool}}
    # Check if dimensions match
    @assert length(C) == length(A) == length(B)

    @inbounds for i in eachindex(A)
        C[i] = A[i] * B[i]
    end
end
function sub_in_place!(C::Vector{T}, A::Vector{T}, B::Vector{T}) where {T<:Number}
    @assert length(C) == length(A) == length(B)

    @inbounds for i in eachindex(A)
        C[i] = A[i] - B[i]
    end
end
# CSR bond fields share their offsets, so whole-field operations work on the flat data.
function sub_in_place!(C::BondField{E}, A::BondField{E}, B::BondField{E}) where {E}
    flatview(C) .= flatview(A) .- flatview(B)
end
function add_in_place!(C::BondScalarState{T}, A::BondScalarState{T},
                       B::BondScalarState{T}) where {T<:Union{Int64,Float64,Bool}}
    flatview(C) .= flatview(A) .+ flatview(B)
end
# only the bonds of `nodes`
function add_in_place!(C::BondScalarState{T}, A::BondScalarState{T}, B::BondScalarState{T},
                       nodes::AbstractVector{Int64}) where {T<:Union{Int64,Float64,Bool}}
    @batch minbatch=MINBATCH for iID in nodes
        c = C[iID]
        a = A[iID]
        b = B[iID]
        @inbounds for jID in eachindex(c)
            c[jID] = a[jID] + b[jID]
        end
    end
end
function div_in_place!(C::BondScalarState{T}, A::BondScalarState{T},
                       B::BondScalarState{T}) where {T<:Union{Int64,Float64,Bool}}
    flatview(C) .= flatview(A) ./ flatview(B)
end
function mul_in_place!(D::BondScalarState{T}, A::BondScalarState{T}, B::BondScalarState{T},
                       C::T = 1.0) where {T<:Union{Int64,Float64,Bool}}
    flatview(D) .= flatview(A) .* flatview(B) .* C
end
# B holds one value per node
function mul_in_place!(C::BondScalarState{T}, A::BondScalarState{T},
                       B::AbstractVector{T}) where {T<:Union{Int64,Float64,Bool}}
    @inbounds for i in eachindex(A)
        C[i] .= A[i] .* B[i]
    end
end
function div_in_place!(C::Vector{T}, A::Vector{T}, B::T,
                       absolute = false) where {T<:Union{Int64,Float64,Bool}}
    @inbounds for i in eachindex(A)
        if absolute
            C[i] = abs(A[i]) / B
        else
            C[i] = A[i] / B
        end
    end
end
function fastdot(a::Vector{Float64}, b::Vector{Float64}, absolute = false)
    c = zero(Float64)
    @assert length(a) == length(b)
    for i in eachindex(a, b)
        if absolute
            c += abs(a[i]) * abs(b[i])
        else
            c += a[i] * b[i]
        end
    end
    c
end
function normalize_in_place!(B::Vector{T}, A::Vector{T}) where {T<:Number}
    nrm = norm(A)
    @inbounds for i in eachindex(A)
        B[i] = A[i] / nrm
    end
end
# function fourth_order_times_second_order_tensor(C, s1, s2, s3, dof)

#     @inbounds @simd for i = 1:dof
#         for j = 1:dof
#             s1[i, j] = s3[i, j] + fastdot(C[i, j, :, :], s2[:, :])
#         end
#     end
#     return s1
# end

"""
	qdim(order::Int64, dof::Int64)

Calculate the number of terms in a polynomial expansion up to a specified accuracy order. Simplied first complex loop in Peridigm correspondence::computeLagrangianGradientWeights.
In the unit test this values where tested.

# Arguments
- `order::Int64`: The accuracy order of the polynomial expansion.

# Returns
- `Int64`: The total number of terms in the polynomial expansion.

# Description
This function calculates the number of terms in a polynomial expansion up to the specified accuracy order
using an analytical formula derived from combinatorial considerations. The function iterates over each order
from 1 to the specified `order` and calculates the sum of binomial coefficients according to the formula:
qdim(order) = Σ(i=1 to order) [(i+2)! / (2! * i!)]

"""
function qdim(order::Int64, dof::Int64)
    if order < 1
        @abort "Accuracy order must be greater than zero."
        return
    end
    return sum(binomial(i + dof - 1, dof - 1) for i in 1:order)
end

"""
	find_indices(vector, what)

Returns the indices of `vector` that are equal to `what`.

# Arguments
- `vector::Vector`: The vector to search in.
- `what`: The value to search for.
# Returns
- `indices::Vector`: The indices of `vector` that are equal to `what`.
"""
function find_indices(vector::Vector{T}, what::T) where {T<:Union{Int64,Float64,Bool}}
    return findall(==(what), vector)
end

"""
	get_active_update_nodes(active::Vector{Bool}, update_list::Vector{Bool}, nodes::Vector{Int64}, index::Vector{Int64})

Returns the active nodes and the update nodes.

# Arguments
- `active::Vector{Bool}`: The active vector.
- `update_list::Vector{Bool}`: The update vector.
- `nodes::Vector{Int64}`: The vector of nodes.
- `index::Vector{Int64}`: Pre allocated Vector.
# Returns
- `update_nodes::Vector{Int64}`: The nodes of `update` that are true.
"""
function get_active_update_nodes(active::AbstractVector{Bool},
                                 update::AbstractVector{Bool},
                                 nodes::AbstractVector{Int64}, index::Vector{Int64})
    # resize! within the capacity of the buffer does not allocate
    nodes === index || resize!(index, length(nodes))
    count::Int64 = 0
    @inbounds for node in nodes
        if active[node] && update[node]
            count += 1
            index[count] = node
        end
    end
    return resize!(index, count)
end

"The D×D tensor of node `iID` of a node tensor field, as an `SMatrix` (no allocation)."
@inline function node_tensor(A::AbstractArray{Float64,3}, iID::Int64, ::Val{D}) where {D}
    return SMatrix{D,D,Float64,D * D}(ntuple(k -> @inbounds(A[iID, (k - 1) % D + 1,
                                                              (k - 1) ÷ D + 1]),
                                             Val(D * D)))
end

"Calls `f(Val(dof))`: a function barrier that makes the dof a compile-time constant."
with_dof(f) = Data_Manager.get_dof() == 2 ? f(Val(2)) : f(Val(3))

const COMPUTE_LABELS = Dict{String,String}()

"Timer label `\"compute \$name\"`, built once instead of every step."
compute_label(name::String) = get!(() -> "compute " * name, COMPUTE_LABELS, name)

"""
    each_call(f, t::Tuple, args...)

`f(x, args...)` for every element `x` of `t`, unrolled: for a tuple of different types
(e.g. typed model or BC calls) every call is static, a loop would box the elements.
"""
@inline each_call(::F, ::Tuple{}, args...) where {F} = nothing
@inline function each_call(f::F, t::Tuple, args...) where {F}
    f(first(t), args...)
    return each_call(f, Base.tail(t), args...)
end

"""
	find_active_nodes(active, active_nodes, nodes, false_or_true = true)

Writes the nodes of `nodes` with `active[node] == false_or_true` into the buffer
`active_nodes` and returns the buffer resized to their number. `nodes` may be the buffer
itself. `resize!` within the capacity of the buffer does not allocate, and returning the
`Vector` instead of a view avoids boxing it in dynamically dispatched model calls.
"""
function find_active_nodes(active::AbstractVector{Bool},
                           active_nodes::Vector{Int64},
                           nodes::AbstractVector{Int64},
                           false_or_true::Bool = true)
    nodes === active_nodes || resize!(active_nodes, length(nodes))
    count::Int64 = 0
    @inbounds for node in nodes
        if active[node] == false_or_true
            count += 1
            active_nodes[count] = node
        end
    end
    return resize!(active_nodes, count)
end

"""
	check_inf_or_nan(array, msg)

Checks if the sum of an array is finite and has only numbers. If not, an error is raised.

# Arguments
- `array`: The array to check.
- `msg`: The error message to raise.
# Returns
- `Bool`: `true` if the scalar is finite and has only numbers, `false` otherwise.
"""
# set when a NaN/Inf check aborts the run (run summary)
const NAN_DETECTED = Ref(false)

function check_inf_or_nan(array::AbstractArray{T},
                          msg::String) where {T<:Union{Int64,Float64}}
    total = sum(array)
    isfinite(total) || (NAN_DETECTED[] = true)
    if isnan(total)
        @abort "Field ''$msg'' has NaN elements."
    elseif !isfinite(total)
        @abort "Field ''$msg'' is infinite."
    end
end
"""
	check_inf_or_nan(scalar, msg)

Checks if a scalar is finite and a number. If not, an error is raised.

# Arguments
- `scalar`: The scalar to check.
- `msg`: The error message to raise.
# Returns
- `Bool`: `true` if the scalar is finite, `false` otherwise.
"""
function check_inf_or_nan(scalar::T,
                          msg::String) where {T<:Union{Int64,Float64}}
    isfinite(scalar) || (NAN_DETECTED[] = true)
    if isnan(scalar)
        @abort "Scalar Value ''$msg'' is NaN."
    elseif !isfinite(scalar)
        @abort "Scalar value ''$msg'' is infinite."
    end
end
"""
	matrix_style(A)

Include a scalar or an array and reshape it to style needed for LinearAlgebra package

# Arguments
- `A`: The array or scalar to reshape
# Returns
- `Array`: The reshaped array
"""
function matrix_style(A::AbstractMatrix{T})::Matrix{T} where {T<:Union{Int64,Float64}}
    dim = size(A)[1]
    return reshape(A, dim, dim)
end

function matrix_style(A::T)::Matrix{T} where {T<:Union{Int64,Float64}}
    return reshape([A], 1, 1)
end

function create_permutation(nnodes::Int64, dof::Int64)
    perm = Vector{Int64}(undef, nnodes * dof)
    idx = 1
    for d in 1:dof
        for n in 1:nnodes
            old_idx = n + (d - 1) * nnodes  # Row-major: node, dann dof
            perm[idx] = old_idx
            idx += 1
        end
    end
    return perm
end

function create_permutation(nodes::AbstractVector{Int64}, dof::Int64, nnodes::Int64 = 0)
    if nnodes == 0
        @warn "Number of nodes not provided. Using maximum index of provided nodes."
        nnodes = maximum(nodes)
    end
    perm = Vector{Int}(undef, length(nodes) * dof)
    idx = 1
    for d in 1:dof
        for n in nodes
            old_idx = n + (d - 1) * nnodes  # Row-major: node, dann dof
            perm[idx] = old_idx
            idx += 1
        end
    end
    return perm
end

"""
	get_fourth_order(CVoigt, dof)

Constructs a symmetric fourth-order tensor from a Voigt notation vector. It uses Tensors.jl package.

This function takes a Voigt notation vector `CVoigt` and the degree of freedom `dof`
to create a symmetric fourth-order tensor. The `CVoigt` vector contains components
that represent the tensor in Voigt notation, and `dof` specifies the dimension
of the tensor.

# Arguments
- `CVoigt::Matrix{Float64}`: A vector containing components of the tensor in Voigt notation.
- `dof::Int64`: The dimension of the resulting symmetric fourth-order tensor.

# Returns
- `Array{Float64,4}`: A symmetric fourth-order tensor of dimension `dof`.

# Example
```julia
CVoigt = [1.0, 2.0, 3.0, 4.0, 5.0, 6.0]
dof = 3
result = get_fourth_order(CVoigt, dof)
```
"""
const GLOBAL_TENSOR_2D = zeros(Float64, 2, 2, 2, 2)
const GLOBAL_TENSOR_3D = zeros(Float64, 3, 3, 3, 3)

function get_fourth_order(CVoigt::AbstractMatrix{Float64}, dof::Int64)
    if dof == 2
        return voigt_to_tensor4_2d!(GLOBAL_TENSOR_2D, CVoigt)
    elseif dof == 3
        return voigt_to_tensor4_3d!(GLOBAL_TENSOR_3D, CVoigt)
    else
        @abort "$dof is not a valid option. Only dof 2 and 3 are supported."
    end
end

function voigt_to_tensor4_2d!(T4::Array{Float64,4}, C_voigt::AbstractMatrix{Float64})
    @inbounds begin
        T4[1, 1, 1, 1] = C_voigt[1, 1]
        T4[2, 2, 2, 2] = C_voigt[2, 2]

        T4[1, 1, 2, 2] = C_voigt[1, 2]
        T4[2, 2, 1, 1] = C_voigt[2, 1]

        c33 = C_voigt[3, 3]
        T4[1, 2, 1, 2] = T4[1, 2, 2, 1] = T4[2, 1, 1, 2] = T4[2, 1, 2, 1] = c33

        c13 = C_voigt[1, 3]
        T4[1, 1, 1, 2] = T4[1, 1, 2, 1] = c13

        c23 = C_voigt[2, 3]
        T4[2, 2, 1, 2] = T4[2, 2, 2, 1] = c23

        c31 = C_voigt[3, 1]
        T4[1, 2, 1, 1] = T4[2, 1, 1, 1] = c31

        c32 = C_voigt[3, 2]
        T4[1, 2, 2, 2] = T4[2, 1, 2, 2] = c32
    end

    return T4
end
function voigt_to_tensor4_3d!(T4::Array{Float64,4}, C_voigt::AbstractMatrix{Float64})
    @inbounds begin
        c11, c22, c33 = C_voigt[1, 1], C_voigt[2, 2], C_voigt[3, 3]
        c12, c13, c23 = C_voigt[1, 2], C_voigt[1, 3], C_voigt[2, 3]
        c44, c55, c66 = C_voigt[4, 4], C_voigt[5, 5], C_voigt[6, 6]

        T4[1, 1, 1, 1] = c11
        T4[2, 2, 2, 2] = c22
        T4[3, 3, 3, 3] = c33

        T4[1, 1, 2, 2] = T4[2, 2, 1, 1] = c12
        T4[1, 1, 3, 3] = T4[3, 3, 1, 1] = c13
        T4[2, 2, 3, 3] = T4[3, 3, 2, 2] = c23

        T4[2, 3, 2, 3] = T4[2, 3, 3, 2] = T4[3, 2, 2, 3] = T4[3, 2, 3, 2] = c44
        T4[1, 3, 1, 3] = T4[1, 3, 3, 1] = T4[3, 1, 1, 3] = T4[3, 1, 3, 1] = c55
        T4[1, 2, 1, 2] = T4[1, 2, 2, 1] = T4[2, 1, 1, 2] = T4[2, 1, 2, 1] = c66

        # always written: T4 may be the shared buffer of `get_fourth_order`, whose last
        # call may have set the coupling terms (e.g. a rotated orthotropic material)
        c14, c15, c16 = C_voigt[1, 4], C_voigt[1, 5], C_voigt[1, 6]
        c24, c25, c26 = C_voigt[2, 4], C_voigt[2, 5], C_voigt[2, 6]
        c34, c35, c36 = C_voigt[3, 4], C_voigt[3, 5], C_voigt[3, 6]
        c45, c46, c56 = C_voigt[4, 5], C_voigt[4, 6], C_voigt[5, 6]

        T4[1, 1, 2, 3] = T4[1, 1, 3, 2] = T4[2, 3, 1, 1] = T4[3, 2, 1, 1] = c14
        T4[1, 1, 1, 3] = T4[1, 1, 3, 1] = T4[1, 3, 1, 1] = T4[3, 1, 1, 1] = c15
        T4[1, 1, 1, 2] = T4[1, 1, 2, 1] = T4[1, 2, 1, 1] = T4[2, 1, 1, 1] = c16
        T4[2, 2, 2, 3] = T4[2, 2, 3, 2] = T4[2, 3, 2, 2] = T4[3, 2, 2, 2] = c24
        T4[2, 2, 1, 3] = T4[2, 2, 3, 1] = T4[1, 3, 2, 2] = T4[3, 1, 2, 2] = c25
        T4[2, 2, 1, 2] = T4[2, 2, 2, 1] = T4[1, 2, 2, 2] = T4[2, 1, 2, 2] = c26
        T4[3, 3, 2, 3] = T4[3, 3, 3, 2] = T4[2, 3, 3, 3] = T4[3, 2, 3, 3] = c34
        T4[3, 3, 1, 3] = T4[3, 3, 3, 1] = T4[1, 3, 3, 3] = T4[3, 1, 3, 3] = c35
        T4[3, 3, 1, 2] = T4[3, 3, 2, 1] = T4[1, 2, 3, 3] = T4[2, 1, 3, 3] = c36
        T4[2, 3, 1, 3] = T4[2, 3, 3, 1] = T4[3, 2, 1, 3] = T4[3, 2, 3, 1] = c45
        T4[1, 3, 2, 3] = T4[1, 3, 3, 2] = T4[3, 1, 2, 3] = T4[3, 1, 3, 2] = c45
        T4[2, 3, 1, 2] = T4[2, 3, 2, 1] = T4[3, 2, 1, 2] = T4[3, 2, 2, 1] = c46
        T4[1, 2, 2, 3] = T4[1, 2, 3, 2] = T4[2, 1, 2, 3] = T4[2, 1, 3, 2] = c46
        T4[1, 3, 1, 2] = T4[1, 3, 2, 1] = T4[3, 1, 1, 2] = T4[3, 1, 2, 1] = c56
        T4[1, 2, 1, 3] = T4[1, 2, 3, 1] = T4[2, 1, 1, 3] = T4[2, 1, 3, 1] = c56
    end

    return T4
end

"""
	find_inverse_bond_id(nlist::BondScalarState{Int64})

Finds the inverse of the bond id in the nlist.

# Arguments
- `nlist::BondScalarState{Int64}`: The nlist to find the inverse of.
# Returns
- `inverse_nlist::Vector{Dict{Int64,Int64}}`: The inverse nlist.
"""
function find_inverse_bond_id(nlist::BondScalarState{Int64})
    inverse_nlist = [Dict{Int64,Int64}() for _ in eachindex(nlist)]
    for iID in eachindex(nlist)
        neighbors = nlist[iID]
        for (jID, neighborID) in enumerate(neighbors)
            value = findfirst(isequal(iID), nlist[neighborID])
            # Check if neighbor ID is found in nlist, due to different horizons
            if isnothing(value)
                continue
            end

            inverse_nlist[neighborID][iID] = value
        end
    end
    return inverse_nlist
end

"""
	find_inverse_bond_index!(inverse_bond_id, nlist, inverse_nlist)

Bond-indexed form of `inverse_nlist`: `inverse_bond_id[iID][jID]` is the index of
`iID` in the neighborhood of its `jID`-th neighbor, 0 if the neighbor has no bond
back (different horizons). A bond loop reads it instead of two dictionary lookups.
"""
function find_inverse_bond_index!(inverse_bond_id::BondScalarState{Int64},
                                  nlist::BondScalarState{Int64},
                                  inverse_nlist::Vector{Dict{Int64,Int64}})
    for iID in eachindex(nlist), (jID, neighborID) in enumerate(nlist[iID])
        inverse_bond_id[iID][jID] = get(inverse_nlist[neighborID], iID, 0)
    end
    return inverse_bond_id
end

function invert(A::AbstractMatrix{Float64},
                error_message::String = "Matrix is singular")
    if abs(det(smat(A))) < 1e-15
        @abort "$error_message"
        return
    end
    return inv(smat(A))
end

"""
	invert(A::Union{Matrix{Float64},Matrix{Int64}}, error_message::String="Matrix is singular")

Invert a n x n matrix. Throws an error if A is singular.

# Arguments
- A::Union{Matrix{Float64},Matrix{Int64}}: A n x n matrix.
- error_message::String="Matrix is singular": The error message returned if A is singular.

# Returns
- inverted matrix or nothing if not inverable.
"""

function invert(Ainv::AbstractMatrix{Float64}, A::AbstractMatrix{Float64},
                error_message::String = "Matrix is singular")
    n = size(A, 1)
    detA::Float64 = if n == 2
        det_2x2(A)
    else  # n == 3
        det_3x3(A)
    end

    if abs(detA) < 1e-10
        #  @warn "$error_message \n - rank is $(rank(A))"
        Ainv .= pinv(smat(A))
        return
    end

    if n == 2
        inv_2x2_with_det!(Ainv, A, detA)
    else
        inv_3x3_with_det!(Ainv, A, detA)
    end
end

# Relative singularity limit of the shape tensor: below it the intact bonds of a node do not
# span all directions and its inverse shape tensor is set to zero (see `invert` below).
const SHAPE_TENSOR_RTOL = 1e-3

# the dimension as a compile time constant: determinant, inverse and, for a singular
# matrix, the pseudo inverse use static matrices (the size of `A` is not known statically,
# `smat(A)` is not type stable). Used for the shape tensor (compute_shape_tensors!).
function invert(Ainv::AbstractMatrix{Float64}, A::AbstractMatrix{Float64},
                error_message::String, ::Val{D}) where {D}
    detA::Float64 = D == 2 ? det_2x2(A) : det_3x3(A)
    # det / (tr / D)^D is 1 for an isotropic neighbourhood and 0 for a singular one. A node
    # whose intact bonds do not span all directions (relative det below the tolerance) gets
    # K^-1 = 0: its correspondence bond forces F S K^-1 xi and its zero energy forces
    # (Z = C K^-1) vanish and it moves as a detached fragment. pinv was unstable: a rank-1 F
    # gives a spurious strain of -1/2 normal to the remaining bonds, whose stress pushes the
    # node along them without bound. K = 0 (no intact bonds) and a NaN in A (the comparison
    # is false) give 0 as well.
    As = SMatrix{D,D,Float64}(A)
    scale = (tr(As) / D)^D
    if !(abs(detA) > SHAPE_TENSOR_RTOL^(D - 1) * scale)
        Ainv .= 0.0
        return
    end
    if D == 2
        inv_2x2_with_det!(Ainv, A, detA)
    else
        inv_3x3_with_det!(Ainv, A, detA)
    end
end

function determinant(A::AbstractMatrix{Float64})
    return det(smat(A))
end

function smat(A::AbstractMatrix{Float64})
    size_A = size(A)

    if size_A == (2, 2)
        return SMatrix{2,2,Float64}(A[1, 1], A[2, 1], A[1, 2], A[2, 2])
    elseif size_A == (3, 3)
        return SMatrix{3,3,Float64}(A[1, 1], A[2, 1], A[3, 1],
                                    A[1, 2], A[2, 2], A[3, 2],
                                    A[1, 3], A[2, 3], A[3, 3])
    else
        # Fallback for other sizes, returning a copy to ensure immutability
        # or you can throw an error if unsupported sizes are not allowed
        return SMatrix{size_A[1],size_A[2],Float64}(A)
    end
end

function find_local_neighbors(nID::Int64,
                              coordinates::AbstractMatrix{Float64},
                              nlist::AbstractVector{Int64},
                              bond_horizon::T) where {T<:Union{Float64,Int64}}
    # excludes right now iID node in the coordinates list. Because it is an abritrary sublist it should be fine.
    # saving faster than recalculation?
    nlist_without_neighbor = view(nlist[nlist .!= nID], :)
    data = transpose(coordinates[nlist_without_neighbor, :])
    nnodes = length(nlist_without_neighbor)
    nhs = GridNeighborhoodSearch{size(coordinates)[2]}(search_radius = bond_horizon,
                                                       n_points = nnodes)
    initialize_grid!(nhs, data)
    neighborList = []
    foreach_neighbor(coordinates[nID, :], data, nhs, 1) do i, j, _, L
        push!(neighborList, nlist_without_neighbor[j])
    end
    return neighborList
end

"""
	progress_bar(rank::Int64, nsteps::Int64, silent::Bool)

Create a progress bar if the rank is 0. The progress bar ranges from 1 to nsteps + 1.

# Arguments
- rank::Int64: An integer to determine if the progress bar should be created.
- nsteps::Int64: The total number of steps in the progress bar.
- silent::Bool: de/activates the progress bar
# Returns
- ProgressBar or UnitRange: If rank is 0, a ProgressBar object is returned. Otherwise, a range from 1 to nsteps + 1 is returned.
"""
progress_bar_stable_type(::Val{true}, nsteps::Int64) = ProgressBar(1:(nsteps + 1))  # show progress
progress_bar_stable_type(::Val{false}, nsteps::Int64) = 1:(nsteps + 1)              # silent

function progress_bar(rank::Int64, nsteps::Int64, silent::Bool)
    show_progress = rank == 0 && !silent
    return progress_bar_stable_type(Val(show_progress), nsteps)
end

using StaticArrays

@inline function det_2x2(A::AbstractMatrix{Float64})
    return A[1, 1] * A[2, 2] - A[1, 2] * A[2, 1]
end

@inline function det_3x3(A::AbstractMatrix{Float64})
    a11, a12, a13 = A[1, 1], A[1, 2], A[1, 3]
    a21, a22, a23 = A[2, 1], A[2, 2], A[2, 3]
    a31, a32, a33 = A[3, 1], A[3, 2], A[3, 3]

    return a11 * (a22 * a33 - a23 * a32) -
           a12 * (a21 * a33 - a23 * a31) +
           a13 * (a21 * a32 - a22 * a31)
end

@inline function inv_2x2_with_det!(Ainv::AbstractMatrix{Float64},
                                   A::AbstractMatrix{Float64},
                                   det::Float64)
    inv_det = 1.0 / det
    @inbounds begin
        Ainv[1, 1] = A[2, 2] * inv_det
        Ainv[1, 2] = -A[1, 2] * inv_det
        Ainv[2, 1] = -A[2, 1] * inv_det
        Ainv[2, 2] = A[1, 1] * inv_det
    end
end

@inline function inv_3x3_with_det!(Ainv::AbstractMatrix{Float64},
                                   A::AbstractMatrix{Float64},
                                   det::Float64)
    inv_det = 1.0 / det
    @inbounds begin
        a11, a12, a13 = A[1, 1], A[1, 2], A[1, 3]
        a21, a22, a23 = A[2, 1], A[2, 2], A[2, 3]
        a31, a32, a33 = A[3, 1], A[3, 2], A[3, 3]

        Ainv[1, 1] = (a22 * a33 - a23 * a32) * inv_det
        Ainv[1, 2] = (a13 * a32 - a12 * a33) * inv_det
        Ainv[1, 3] = (a12 * a23 - a13 * a22) * inv_det
        Ainv[2, 1] = (a23 * a31 - a21 * a33) * inv_det
        Ainv[2, 2] = (a11 * a33 - a13 * a31) * inv_det
        Ainv[2, 3] = (a13 * a21 - a11 * a23) * inv_det
        Ainv[3, 1] = (a21 * a32 - a22 * a31) * inv_det
        Ainv[3, 2] = (a12 * a31 - a11 * a32) * inv_det
        Ainv[3, 3] = (a11 * a22 - a12 * a21) * inv_det
    end
end

# scratch matrix for one bond tensor of `field`
tensor_buffer(::BondTensorState{T,D,L}) where {T,D,L} = zeros(MMatrix{D,D,T,L})

# the bond tensors of one node, `rot` holds a rotation tensor per bond
function rotate(bonds::AbstractVector{Int64},
                tensors::AbstractVector{SMatrix{D,D,Float64,L}},
                rot::AbstractVector{SMatrix{D,D,Float64,L}},
                back::Bool) where {D,L}
    buffer = zeros(MMatrix{D,D,Float64,L})
    for jID in bonds
        buffer .= tensors[jID]
        if D == 2
            rotate_second_order_tensor2x2(rot[jID], buffer, back)
        else
            rotate_second_order_tensor3x3(rot[jID], buffer, back)
        end
        tensors[jID] = SMatrix(buffer)
    end
end

"""
	rotate(nodes::AbstractVector{Int64}, dof::Int64, matrix::AbstractArray{Float64,3}, angles::SubArray, back::Bool)

Rotates the matrix.

# Arguments
- `nodes::AbstractVector{Int64}`: List of block nodes.
- `matrix::AbstractArray{Float64,3}`: Matrix.
- `rot::SubArray`: Rotation tensor.
- `back::Bool`: Back.
# Returns
- `matrix::SubArray`: Matrix.
"""
function rotate(nodes::AbstractVector{Int64},
                matrix::AbstractArray{Float64},
                rot::AbstractArray{Float64},
                back::Bool)
    if size(matrix, 2) == 2
        for iID in nodes
            @views rotate_second_order_tensor2x2(rot[iID, :, :], matrix[iID, :, :],
                                                 back)
        end
        return
    end
    for iID in nodes
        @views rotate_second_order_tensor3x3(rot[iID, :, :], matrix[iID, :, :],
                                             back)
    end
end

"""
	rotate_second_order_tensor2x2(R::AbstractMatrix{Float64}, tensor::AbstractMatrix{Float64},
                                    back::Bool)
Rotates the second order tensor.

# Arguments
- `R::AbstractMatrix{Float64}`: Rotation tensor.
- `tensor::AbstractMatrix{Float64}`: Second order tensor.
- `back::Bool`: Back.
# Returns

"""
function rotate_second_order_tensor2x2(R::AbstractMatrix{Float64},
                                       tensor::AbstractMatrix{Float64},
                                       back::Bool)
    # one call per case: `back ? R' : R` is a union of two views, boxed in every call
    back ? rotation2x2!(R', tensor) : rotation2x2!(R, tensor)
    return nothing
end
function rotate_second_order_tensor3x3(R::AbstractMatrix{Float64},
                                       tensor::AbstractMatrix{Float64},
                                       back::Bool)
    # one call per case: `back ? R' : R` is a union of two views, boxed in every call
    back ? rotation3x3!(R', tensor) : rotation3x3!(R, tensor)
    return nothing
end
function rotation3x3!(R::AbstractMatrix{Float64}, T::AbstractMatrix{Float64})
    t11, t12, t13 = T[1, 1], T[1, 2], T[1, 3]
    t21, t22, t23 = T[2, 1], T[2, 2], T[2, 3]
    t31, t32, t33 = T[3, 1], T[3, 2], T[3, 3]

    r11, r12, r13 = R[1, 1], R[1, 2], R[1, 3]
    r21, r22, r23 = R[2, 1], R[2, 2], R[2, 3]
    r31, r32, r33 = R[3, 1], R[3, 2], R[3, 3]

    @inbounds @fastmath begin
        T[1,
          1] = r11 * (r11 * t11 + r12 * t21 + r13 * t31) +
               r12 * (r11 * t12 + r12 * t22 + r13 * t32) +
               r13 * (r11 * t13 + r12 * t23 + r13 * t33)
        T[1,
          2] = r21 * (r11 * t11 + r12 * t21 + r13 * t31) +
               r22 * (r11 * t12 + r12 * t22 + r13 * t32) +
               r23 * (r11 * t13 + r12 * t23 + r13 * t33)
        T[1,
          3] = r31 * (r11 * t11 + r12 * t21 + r13 * t31) +
               r32 * (r11 * t12 + r12 * t22 + r13 * t32) +
               r33 * (r11 * t13 + r12 * t23 + r13 * t33)
        T[2,
          1] = r11 * (r21 * t11 + r22 * t21 + r23 * t31) +
               r12 * (r21 * t12 + r22 * t22 + r23 * t32) +
               r13 * (r21 * t13 + r22 * t23 + r23 * t33)
        T[2,
          2] = r21 * (r21 * t11 + r22 * t21 + r23 * t31) +
               r22 * (r21 * t12 + r22 * t22 + r23 * t32) +
               r23 * (r21 * t13 + r22 * t23 + r23 * t33)
        T[2,
          3] = r31 * (r21 * t11 + r22 * t21 + r23 * t31) +
               r32 * (r21 * t12 + r22 * t22 + r23 * t32) +
               r33 * (r21 * t13 + r22 * t23 + r23 * t33)
        T[3,
          1] = r11 * (r31 * t11 + r32 * t21 + r33 * t31) +
               r12 * (r31 * t12 + r32 * t22 + r33 * t32) +
               r13 * (r31 * t13 + r32 * t23 + r33 * t33)
        T[3,
          2] = r21 * (r31 * t11 + r32 * t21 + r33 * t31) +
               r22 * (r31 * t12 + r32 * t22 + r33 * t32) +
               r23 * (r31 * t13 + r32 * t23 + r33 * t33)
        T[3,
          3] = r31 * (r31 * t11 + r32 * t21 + r33 * t31) +
               r32 * (r31 * t12 + r32 * t22 + r33 * t32) +
               r33 * (r31 * t13 + r32 * t23 + r33 * t33)
    end
    return nothing
end

function rotation2x2!(R::AbstractMatrix{Float64}, T::AbstractMatrix{Float64})
    t11, t12 = T[1, 1], T[1, 2]
    t21, t22 = T[2, 1], T[2, 2]

    r11, r12 = R[1, 1], R[1, 2]
    r21, r22 = R[2, 1], R[2, 2]

    @inbounds @fastmath begin
        T[1, 1] = r11 * (r11 * t11 + r12 * t21) + r12 * (r11 * t12 + r12 * t22)
        T[1, 2] = r21 * (r11 * t11 + r12 * t21) + r22 * (r11 * t12 + r12 * t22)
        T[2, 1] = r11 * (r21 * t11 + r22 * t21) + r12 * (r21 * t12 + r22 * t22)
        T[2, 2] = r21 * (r21 * t11 + r22 * t21) + r22 * (r21 * t12 + r22 * t22)
    end
    return nothing
end

"""
	matrix_to_voigt(matrix)

Convert a 2x2 or 3x3 matrix to Voigt notation (6x1 vector)

# Arguments
- `matrix::Matrix{Float64}`: The matrix.
# Returns
- `voigt::Vector{Float64}`: The Voigt notation.
"""

function matrix_to_voigt(matrix::AbstractMatrix{Float64})
    if length(matrix) == 4
        @inbounds return @SVector [matrix[1, 1],
            matrix[2, 2],
            0.5 * (matrix[1, 2] + matrix[2, 1])]

    elseif length(matrix) == 9
        @inbounds return @SVector [matrix[1, 1],
            matrix[2, 2],
            matrix[3, 3],
            0.5 * (matrix[2, 3] + matrix[3, 2]),
            0.5 * (matrix[1, 3] + matrix[3, 1]),
            0.5 * (matrix[1, 2] + matrix[2, 1])]
    else
        @abort "Unsupported matrix size for matrix_to_voigt"
    end
end

"""
	matrix_to_engineering_voigt(matrix)

Convert a 2x2 or 3x3 symmetric matrix to Voigt notation using engineering shear strain
(gamma = 2*epsilon), the convention external material subroutines (UMAT/VUMAT) expect
for strain. `matrix_to_voigt` itself has no notion of engineering vs. tensor strain --
it is also used for stress, which needs no such factor -- so the doubling is applied
here instead of inside it.

# Arguments
- `matrix::AbstractMatrix{Float64}`: The matrix.
# Returns
- `voigt::AbstractVector{Float64}`: The Voigt notation, shear entries doubled.
"""
function matrix_to_engineering_voigt(matrix::AbstractMatrix{Float64})
    voigt = matrix_to_voigt(matrix)
    scale = length(voigt) == 3 ? (1.0, 1.0, 2.0) : (1.0, 1.0, 1.0, 2.0, 2.0, 2.0)
    return voigt .* scale
end

"""
	voigt_to_matrix(voigt::Union{Vector{Float64},Vector{Int64}})

Convert a Voigt notation (6x1 or 3x1 vector) to a 2x2 or 3x3 matrix

# Arguments
- `voigt::Vector{Float64}`: The Voigt notation.
# Returns
- `matrix::Matrix{Float64}`: The matrix.
"""
function voigt_to_matrix(voigt::Union{MVector,SVector,Vector})
    if length(voigt) == 3
        return @SMatrix [voigt[1] voigt[3]; voigt[3] voigt[2]]
    elseif length(voigt) == 6
        return @SMatrix [voigt[1] voigt[6] voigt[5]
                         voigt[6] voigt[2] voigt[4]
                         voigt[5] voigt[4] voigt[3]]
    else
        @abort "Unsupported matrix size for voigt_to_matrix"
    end
end

function voigt_to_matrix!(out::MMatrix, voigt::Union{MVector,SVector,Vector})
    if length(voigt) == 3
        out[1, 1] = voigt[1]
        out[1, 2] = voigt[3]
        out[2, 1] = voigt[3]
        out[2, 2] = voigt[2]
    elseif length(voigt) == 6
        out[1, 1] = voigt[1]
        out[1, 2] = voigt[6]
        out[1, 3] = voigt[5]
        out[2, 1] = voigt[6]
        out[2, 2] = voigt[2]
        out[2, 3] = voigt[4]
        out[3, 1] = voigt[5]
        out[3, 2] = voigt[4]
        out[3, 3] = voigt[3]
    else
        @abort "Unsupported matrix size for voigt_to_matrix"
    end
    return out
end

"""
	 matrix_to_vector_of_vector(mat::Matrix{T}) where {T<:Union{Float64,Int64}}

Transforming a matrix representation in a Vector{Vector} representation.

# Arguments
- `mat::Union{Matrix{Float64},Matrix{Int64}}`: Points which form the polyhedron.
# Returns
- ``: transformed data
"""
function matrix_to_vector_of_vector(mat::Matrix{T}) where {T<:Union{Float64,Int64}}
    return [vec(mat[i, :]) for i in eachindex(axes(mat, 1))]
end

"""
	matrix_to_vector(matrix::AbstractMatrix{Float64})

Convert a 3x3 matrix to a 6x1 vector

# Arguments
- `matrix::Matrix{Float64}`: The matrix.
# Returns
- `vector::SVector{Float64}`: The Vorigt vector.
"""
function matrix_to_vector(matrix::AbstractMatrix{Float64})
    if length(matrix) == 4
        @inbounds return @SVector [
            matrix[1, 1],
            matrix[2, 2],
            0.0,
            matrix[1, 2],
            matrix[2, 1]
        ]
    elseif length(matrix) == 9
        @inbounds return @SVector [matrix[1, 1], matrix[2, 2], matrix[3, 3],
            matrix[1, 2], matrix[2, 3], matrix[3, 1],
            matrix[2, 1], matrix[3, 2], matrix[1, 3]]
    end
end

"""
	vector_to_matrix(matrix)

Convert a 6x1 vector to a 3x3 matrix

# Arguments
- `vector::Vector{Float64}`: The vector.
# Returns
- `matrix::Matrix{Float64}`: The matrix.
"""
function vector_to_matrix(vector)
    if length(vector) == 5
        return @SMatrix [vector[1] vector[3]
                         vector[4] vector[2]]
    elseif length(vector) == 9
        return @SMatrix [vector[1] vector[4] vector[9]
                         vector[7] vector[2] vector[5]
                         vector[6] vector[8] vector[3]]
    else
        @abort "Unsupported vector size for vector_to_matrix"
        return nothing
    end
end

end
