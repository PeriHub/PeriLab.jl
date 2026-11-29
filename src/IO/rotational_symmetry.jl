# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

"""
Rotational symmetry: the mesh is one slice (angle Δθ about an axis) of a rotationally
symmetric part. Rotated images of the slice within one horizon of both cut faces are
appended as ghost nodes (responders, as MPI ghosts); they complete the neighbourhoods and
get their values from their partner in the slice.
"""
module Rotational_Symmetry
using DataFrames
using LinearAlgebra
using SparseArrays
using StaticArrays
using ...PeriLabExceptions: @abort
using ...Data_Manager

export rotation_matrix, add_rotational_ghosts, rotational_distribution, synch!, fold_matrix

"The indices of the axis and of the two coordinates of the rotation plane (right-handed)."
function axis_indices(axis::String)
    axis == "x" && return 1, 2, 3
    axis == "y" && return 2, 3, 1
    axis == "z" && return 3, 1, 2
    @abort "Rotational Symmetry: unknown axis $axis"
end

"Rotation by `angle` about the coordinate axis `axis` (\"x\", \"y\" or \"z\")."
function rotation_matrix(axis::String, angle::Float64)
    _, p, q = axis_indices(axis)
    R = MMatrix{3,3,Float64}(I)
    c, s = cos(angle), sin(angle)
    R[p, p], R[p, q], R[q, p], R[q, q] = c, -s, s, c
    return SMatrix(R)
end

"Origin of the rotation axis of the parameters `rs`."
axis_origin(rs) = SVector(rs.axis_origin_x, rs.axis_origin_y, rs.axis_origin_z)

"""
    add_rotational_ghosts(mesh, rs, horizon) -> (mesh, partner, k)

Appends to the slice `mesh` the images R(kΔθ) of its nodes within `horizon` of the cut face
they lie beyond (k > 0 beyond the face at Δθ, k < 0 beyond the face at 0). Every column is
copied, the coordinates rotated about the axis and an `Angles_<axis>` column (degrees)
increased by kΔθ. Returns the extended mesh, the slice node (`partner`) and the image
number `k` of every ghost. Aborts if a slice node lies outside [0, Δθ] about the axis.
"""
function add_rotational_ghosts(mesh::DataFrame, rs, horizon::Float64)
    _, p, q = axis_indices(rs.axis)
    dtheta = rs.sector_angle
    o = axis_origin(rs)
    cols = names(mesh)[1:3]
    X = Matrix{Float64}(mesh[!, cols])'
    r = [hypot(X[p, i] - o[p], X[q, i] - o[q]) for i in axes(X, 2)]
    phi = [atan(X[q, i] - o[q], X[p, i] - o[p]) for i in axes(X, 2)]
    tol = 1e-9 * max(1.0, dtheta)
    for i in eachindex(phi)
        -tol <= phi[i] <= dtheta + tol ||
            @abort "Rotational Symmetry: node $i lies at $(phi[i]) rad about the axis, outside the slice [0, $dtheta]."
    end
    rmin = minimum(r)
    rmin > 0 || @abort "Rotational Symmetry: a node lies on the axis."
    K = ceil(Int, horizon / (dtheta * rmin)) + 1
    partner, kk = Int64[], Int64[]
    for k in [1:K; -1:-1:(-K)], i in eachindex(phi)
        beyond = k > 0 ? phi[i] + k * dtheta - dtheta : -(phi[i] + k * dtheta)
        beyond < pi / 2 || continue
        r[i] * sin(beyond) <= horizon || continue
        push!(partner, i)
        push!(kk, k)
    end
    ghosts = mesh[partner, :]
    angle_col = "Angles_" * rs.axis
    for (g, i) in enumerate(partner)
        R = rotation_matrix(rs.axis, kk[g] * dtheta)
        x = R * (SVector{3}(X[:, i]) - o) + o
        for d in 1:3
            ghosts[g, cols[d]] = x[d]
        end
        if angle_col in names(ghosts)
            ghosts[g, angle_col] += rad2deg(kk[g] * dtheta)
        end
    end
    return vcat(mesh, ghosts), partner, kk
end

"""
    upload!(A, partner, k, R, origin, kind)

Owner → ghost: the ghost rows of the node field `A` (the last `length(partner)` rows) get
their partner's value: `:scalar` copied (also Bool), `:vector` R v, `:point` R (x - o) + o.
"""
function upload!(A::AbstractArray, partner::Vector{Int64}, k::Vector{Int64},
                 R::Dict{Int64,<:SMatrix{3,3}}, origin::SVector{3}, kind::Symbol)
    ns = size(A, 1) - length(partner)
    for (g, p) in enumerate(partner)
        if kind === :scalar
            A[ns + g, ntuple(_ -> Colon(), ndims(A) - 1)...] = A[p,
                                                                 ntuple(_ -> Colon(),
                                                                        ndims(A) - 1)...]
        elseif kind === :vector
            A[ns + g, :] = R[k[g]] * SVector{3}(view(A, p, :))
        elseif kind === :point
            A[ns + g, :] = R[k[g]] * (SVector{3}(view(A, p, :)) - origin) + origin
        else
            @abort "Rotational symmetry: unknown transfer kind $kind"
        end
    end
    return A
end

"""
    download!(A, partner, k, R, kind)

Ghost → owner: the value a model wrote to a ghost row of `A` is added to its partner,
`:vector` rotated back (Rᵀ v), `:scalar` as it is; the ghost rows are reset to zero.
"""
function download!(A::AbstractArray, partner::Vector{Int64}, k::Vector{Int64},
                   R::Dict{Int64,<:SMatrix{3,3}}, kind::Symbol)
    ns = size(A, 1) - length(partner)
    for (g, p) in enumerate(partner)
        if kind === :scalar
            A[p] += A[ns + g]
            A[ns + g] = 0
        elseif kind === :vector
            A[p, :] += R[k[g]]' * SVector{3}(view(A, ns + g, :))
            A[ns + g, :] .= 0
        else
            @abort "Rotational symmetry: unknown transfer kind $kind"
        end
    end
    return A
end

# the neighbour fields of the supported models (audit, see the plan): field, state, kind
const UPLOAD = (("Deformed Coordinates", "NP1", :point), ("Displacements", "NP1", :vector),
                ("Displacements", "N", :vector), ("Temperature", "NP1", :scalar),
                ("Temperature", "N", :scalar))
const DOWNLOAD = (("Force Densities", "NP1", :vector), ("Heat Flow", "NP1", :scalar))

"""
    synch!(direction)

Rotational symmetry (no-op otherwise): `:upload` gives the ghosts their partner's
neighbour fields before a model evaluation, `:download` adds what the models wrote to the
ghosts (force densities, heat flow) to their partners after it.
"""
function synch!(direction::Symbol)
    Data_Manager.has_rotational_symmetry() || return nothing
    map = Data_Manager.rotational_ghosts()
    list = direction === :upload ? UPLOAD : DOWNLOAD
    for (name, time, kind) in list
        Data_Manager.has_key(name * time) || continue
        A = Data_Manager.get_field(name, time)
        direction === :upload ? upload!(A, map.partner, map.k, map.R, map.origin, kind) :
        download!(A, map.partner, map.k, map.R, kind)
    end
    return nothing
end

"""
    fold_matrix(K, nslice, partner, k, R, dof)

Stiffness matrix of the slice dofs: K over slice + ghost nodes (block style index
(d - 1) N + node) folded with the ghosts' dependence u_g = R u_partner, Gᵀ K G.
"""
function fold_matrix(K::SparseMatrixCSC{Float64,Int64}, nslice::Int64,
                     partner::Vector{Int64}, k::Vector{Int64},
                     R::Dict{Int64,<:SMatrix{3,3}}, dof::Int64)
    isempty(partner) && return K
    N = nslice + length(partner)
    rows, cols, vals = Int64[], Int64[], Float64[]
    for d in 1:dof, i in 1:nslice
        push!(rows, (d - 1) * N + i)
        push!(cols, (d - 1) * nslice + i)
        push!(vals, 1.0)
    end
    for (g, p) in enumerate(partner), d in 1:dof, e in 1:dof
        push!(rows, (d - 1) * N + nslice + g)
        push!(cols, (e - 1) * nslice + p)
        push!(vals, R[k[g]][d, e])
    end
    G = sparse(rows, cols, vals, N * dof, nslice * dof)
    return G' * K * G
end

"Serial distribution of `nslice` slice nodes (controllers) and `nghost` ghosts (responders)."
function rotational_distribution(nslice::Int64, nghost::Int64)
    n = nslice + nghost
    return [collect(1:n)], ones(Int64, n),
           Dict("controllers" => [nslice], "responder" => [nghost])
end

end
