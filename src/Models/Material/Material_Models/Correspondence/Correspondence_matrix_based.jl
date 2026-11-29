# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

module Correspondence_matrix_based
using LinearAlgebra
using SparseArrays
using StaticArrays: SMatrix
using TimerOutputs: @timeit
using ...Data_Manager
using ...PeriLabExceptions: @abort
using ....Helpers: get_fourth_order, find_active_nodes, get_active_update_nodes
using ..Zero_Energy_Control

export init_model
export compute_model
export init_matrix
export build_mass_matrix
export rebuild_matrix!

function build_mass_matrix(density::Vector{Float64}, nnodes::Int64, dof::Int64)
    M = zeros(Float64, nnodes * dof)
    @inbounds for d in 1:dof
        off = (d - 1) * nnodes
        for i in 1:nnodes
            M[off+i] = density[i]
        end
    end
    return M
end

# =============================================================================
# Type-stable helper functions
# =============================================================================

@inline function get_dof_index_block_style(node_id::Int, dof_component::Int,
                                           nnodes::Int, ::Int)
    return (dof_component - 1) * nnodes + node_id
end

# =============================================================================
# Tensor computation kernels
# =============================================================================

# CB[m, n, q] = Σ_{o,p} C[m, n, o, p] B[o, p, q], i.e. the product of C as an
# (N² × N²) matrix with B as an (N² × N) matrix
function contraction!(C::Array{Float64,4}, B::Array{Float64,3}, dof::Int64,
                      CB::AbstractArray{Float64,3})
    if dof == 2
        _contraction!(C, B, CB, Val(2))
    elseif dof == 3
        _contraction!(C, B, CB, Val(3))
    end
end

function _contraction!(C, B, CB, ::Val{N}) where {N}
    Cm = SMatrix{N * N,N * N}(ntuple(i -> @inbounds(C[i]), Val(N^4)))
    Bm = SMatrix{N * N,N}(ntuple(i -> @inbounds(B[i]), Val(N^3)))
    R = Cm * Bm
    @inbounds for q in 1:N, n in 1:N, m in 1:N
        CB[m, n, q] = R[m + N * (n - 1), q]
    end
    return nothing
end

function create_B_tensor!(D_inv::AbstractMatrix{Float64}, X_ik::AbstractVector{Float64},
                          ::Val{2},
                          B_tensor::Array{Float64,3})
    factor = 0.5
    X_x = X_ik[1]
    X_y = X_ik[2]
    B1_1 = D_inv[1, 1] * X_x + D_inv[2, 1] * X_y
    B1_2 = D_inv[1, 2] * X_x + D_inv[2, 2] * X_y
    B2_1 = D_inv[1, 1] * X_x + D_inv[1, 2] * X_y
    B2_2 = D_inv[2, 1] * X_x + D_inv[2, 2] * X_y
    B_tensor[1, 1, 1] = factor * (B1_1 + B2_1)
    B_tensor[1, 1, 2] = 0.0
    B_tensor[1, 2, 1] = factor * B1_2
    B_tensor[1, 2, 2] = factor * B2_1
    B_tensor[2, 1, 1] = factor * B2_2
    B_tensor[2, 1, 2] = factor * B1_1
    B_tensor[2, 2, 1] = 0.0
    B_tensor[2, 2, 2] = factor * (B1_2 + B2_2)
    return nothing
end

function create_B_tensor!(D_inv::AbstractMatrix{Float64}, X_ik::AbstractVector{Float64},
                          ::Val{3},
                          B_tensor::Array{Float64,3})
    factor = 0.5
    X_x = X_ik[1]
    X_y = X_ik[2]
    X_z = X_ik[3]
    B1_1 = D_inv[1, 1] * X_x + D_inv[2, 1] * X_y + D_inv[3, 1] * X_z
    B1_2 = D_inv[1, 2] * X_x + D_inv[2, 2] * X_y + D_inv[3, 2] * X_z
    B1_3 = D_inv[1, 3] * X_x + D_inv[2, 3] * X_y + D_inv[3, 3] * X_z
    B2_1 = D_inv[1, 1] * X_x + D_inv[1, 2] * X_y + D_inv[1, 3] * X_z
    B2_2 = D_inv[2, 1] * X_x + D_inv[2, 2] * X_y + D_inv[2, 3] * X_z
    B2_3 = D_inv[3, 1] * X_x + D_inv[3, 2] * X_y + D_inv[3, 3] * X_z
    B_tensor[1, 1, 1] = factor * (B1_1 + B2_1)
    B_tensor[1, 1, 2] = 0.0
    B_tensor[1, 1, 3] = 0.0
    B_tensor[1, 2, 1] = factor * B1_2
    B_tensor[1, 2, 2] = factor * B2_1
    B_tensor[1, 2, 3] = 0.0
    B_tensor[1, 3, 1] = factor * B1_3
    B_tensor[1, 3, 2] = 0.0
    B_tensor[1, 3, 3] = factor * B2_1
    B_tensor[2, 1, 1] = factor * B2_2
    B_tensor[2, 1, 2] = factor * B1_1
    B_tensor[2, 1, 3] = 0.0
    B_tensor[2, 2, 1] = 0.0
    B_tensor[2, 2, 2] = factor * (B1_2 + B2_2)
    B_tensor[2, 2, 3] = 0.0
    B_tensor[2, 3, 1] = 0.0
    B_tensor[2, 3, 2] = factor * B1_3
    B_tensor[2, 3, 3] = factor * B2_2
    B_tensor[3, 1, 1] = factor * B2_3
    B_tensor[3, 1, 2] = 0.0
    B_tensor[3, 1, 3] = factor * B1_1
    B_tensor[3, 2, 1] = 0.0
    B_tensor[3, 2, 2] = factor * B2_3
    B_tensor[3, 2, 3] = factor * B1_2
    B_tensor[3, 3, 1] = 0.0
    B_tensor[3, 3, 2] = 0.0
    B_tensor[3, 3, 3] = factor * (B1_3 + B2_3)
    return nothing
end

function compute_stiffness_contribution!(CB_k::Array{Float64,4},
                                         k_idx::Int,
                                         D_inv_i::AbstractMatrix{Float64},
                                         X_ij::AbstractVector{Float64},
                                         omega_ij::Float64,
                                         omega_ik::Float64,
                                         V_k::Float64,
                                         dof::Int,
                                         K_block::Matrix{Float64})
    if dof == 2
        DX_1 = D_inv_i[1, 1] * X_ij[1] + D_inv_i[1, 2] * X_ij[2]
        DX_2 = D_inv_i[2, 1] * X_ij[1] + D_inv_i[2, 2] * X_ij[2]
        factor = omega_ij * omega_ik * V_k
        @inbounds begin
            K_block[1,
                    1] = factor *
                         (CB_k[k_idx, 1, 1, 1] * DX_1 + CB_k[k_idx, 1, 2, 1] * DX_2)
            K_block[1,
                    2] = factor *
                         (CB_k[k_idx, 1, 1, 2] * DX_1 + CB_k[k_idx, 1, 2, 2] * DX_2)
            K_block[2,
                    1] = factor *
                         (CB_k[k_idx, 2, 1, 1] * DX_1 + CB_k[k_idx, 2, 2, 1] * DX_2)
            K_block[2,
                    2] = factor *
                         (CB_k[k_idx, 2, 1, 2] * DX_1 + CB_k[k_idx, 2, 2, 2] * DX_2)
        end
    elseif dof == 3
        DX_1 = D_inv_i[1, 1] * X_ij[1] + D_inv_i[1, 2] * X_ij[2] + D_inv_i[1, 3] * X_ij[3]
        DX_2 = D_inv_i[2, 1] * X_ij[1] + D_inv_i[2, 2] * X_ij[2] + D_inv_i[2, 3] * X_ij[3]
        DX_3 = D_inv_i[3, 1] * X_ij[1] + D_inv_i[3, 2] * X_ij[2] + D_inv_i[3, 3] * X_ij[3]
        factor = omega_ij * omega_ik * V_k
        @inbounds begin
            K_block[1,
                    1] = factor *
                         (CB_k[k_idx, 1, 1, 1] * DX_1 + CB_k[k_idx, 1, 2, 1] * DX_2 +
                          CB_k[k_idx, 1, 3, 1] * DX_3)
            K_block[1,
                    2] = factor *
                         (CB_k[k_idx, 1, 1, 2] * DX_1 + CB_k[k_idx, 1, 2, 2] * DX_2 +
                          CB_k[k_idx, 1, 3, 2] * DX_3)
            K_block[1,
                    3] = factor *
                         (CB_k[k_idx, 1, 1, 3] * DX_1 + CB_k[k_idx, 1, 2, 3] * DX_2 +
                          CB_k[k_idx, 1, 3, 3] * DX_3)
            K_block[2,
                    1] = factor *
                         (CB_k[k_idx, 2, 1, 1] * DX_1 + CB_k[k_idx, 2, 2, 1] * DX_2 +
                          CB_k[k_idx, 2, 3, 1] * DX_3)
            K_block[2,
                    2] = factor *
                         (CB_k[k_idx, 2, 1, 2] * DX_1 + CB_k[k_idx, 2, 2, 2] * DX_2 +
                          CB_k[k_idx, 2, 3, 2] * DX_3)
            K_block[2,
                    3] = factor *
                         (CB_k[k_idx, 2, 1, 3] * DX_1 + CB_k[k_idx, 2, 2, 3] * DX_2 +
                          CB_k[k_idx, 2, 3, 3] * DX_3)
            K_block[3,
                    1] = factor *
                         (CB_k[k_idx, 3, 1, 1] * DX_1 + CB_k[k_idx, 3, 2, 1] * DX_2 +
                          CB_k[k_idx, 3, 3, 1] * DX_3)
            K_block[3,
                    2] = factor *
                         (CB_k[k_idx, 3, 1, 2] * DX_1 + CB_k[k_idx, 3, 2, 2] * DX_2 +
                          CB_k[k_idx, 3, 3, 2] * DX_3)
            K_block[3,
                    3] = factor *
                         (CB_k[k_idx, 3, 1, 3] * DX_1 + CB_k[k_idx, 3, 2, 3] * DX_2 +
                          CB_k[k_idx, 3, 3, 3] * DX_3)
        end
    end
end

"""
    k_loop!(K_local, K_block, CB_k_i, D_inv_i, X_ij,
                    ω_ij, V_i, V_j, mj, dof,
                    nj, iID, volume, omega, bond_damage, j_idx)

Inner k-loop: computes and scatters normal stiffness contributions
K^□_ijk for all neighbors k of node i, given a fixed bond (i,j).

All buffers (K_local, K_block) are mutated in-place.
"""
function k_loop!(K_local::Matrix{Float64},
                 K_block::Matrix{Float64},
                 CB_k_i::Array{Float64,4},
                 inverse_shape_tensor::Array{Float64,3},
                 X_ij::AbstractVector{Float64},
                 ω_ij::Float64,
                 V_i::Float64,
                 V_j::Float64,
                 mj::Int64,
                 dof::Int64,
                 nj::AbstractVector{Int64},
                 iID::Int64,
                 volume::Vector{Float64},
                 omega::BondScalarState{Float64},
                 bond_damage::BondScalarState{Float64},
                 j_idx::Int64)
    omega_i = omega[iID]
    damage_i = bond_damage[iID]
    D_inv_i = @view inverse_shape_tensor[iID, :, :]
    @inbounds for k_idx in 1:mj
        damage_i[k_idx] == 0.0 && continue
        kID = nj[k_idx]
        ω_ik = omega_i[k_idx] * damage_i[k_idx]
        V_k = volume[kID]
        compute_stiffness_contribution!(CB_k_i, k_idx, D_inv_i, X_ij,
                                        ω_ij, ω_ik, V_k, dof, K_block)
        for o in 1:dof
            col_ii = (o - 1) * (mj + 1) + (mj + 1)
            col_ik = (o - 1) * (mj + 1) + k_idx
            for m in 1:dof
                val = K_block[m, o]
                fwd = val * V_j
                bwd = val * V_i
                # local rows of i and j for component m
                row_i = m * (mj + 1)
                row_j = (m - 1) * (mj + 1) + j_idx
                K_local[row_i, col_ii] += fwd
                K_local[row_i, col_ik] -= fwd
                K_local[row_j, col_ii] -= bwd
                K_local[row_j, col_ik] += bwd
            end
        end
    end
end

function precompute_CB_tensors!(CB_k::AbstractArray{Float64,4},
                                C_tensor::Array{Float64,4},
                                D_inv::AbstractMatrix{Float64},
                                neighbors::AbstractVector{Int64},
                                volume::Vector{Float64},
                                bond_geometry_i::AbstractVector{<:AbstractVector{Float64}},
                                omega_i::AbstractVector{Float64},
                                bond_damage_i::AbstractVector{Float64},
                                dof::Int64,
                                B_ik::Array{Float64,3})
    @inbounds for (k_idx, k) in enumerate(neighbors)
        V_k = volume[k]
        omega_ik = omega_i[k_idx] * bond_damage_i[k_idx]
        X_ik = bond_geometry_i[k_idx]
        create_B_tensor!(D_inv, X_ik, Val(dof), B_ik)
        @views contraction!(C_tensor, B_ik, dof, CB_k[k_idx, :, :, :])
    end
    return nothing
end

function precompute_CB_all_nodes!(all_CB_tensors::Vector{Array{Float64,4}},
                                  nodes::AbstractVector{Int64},
                                  C_Voigt::Array{Float64,3},
                                  inverse_shape_tensor::Array{Float64,3},
                                  nlist::BondScalarState{Int64},
                                  volume::Vector{Float64},
                                  bond_geometry::BondVectorState{Float64},
                                  omega::BondScalarState{Float64},
                                  bond_damage::BondScalarState{Float64},
                                  dof::Int64)
    B_temp = dof == 2 ? zeros(2, 2, 2) : zeros(3, 3, 3)
    @inbounds for i in nodes
        D_inv = @view inverse_shape_tensor[i, :, :]
        C_tensor = get_fourth_order(@view(C_Voigt[i, :, :]), dof)
        ni = nlist[i]
        CB_k = @view all_CB_tensors[i][eachindex(ni), :, :, :]
        @views precompute_CB_tensors!(CB_k, C_tensor, D_inv, ni, volume,
                                      bond_geometry[i], omega[i], bond_damage[i],
                                      dof, B_temp)
    end
    return nothing
end

# =============================================================================
# NZVal index map — built once, reused every assembly call
# =============================================================================

"""
    build_sparsity_and_map(nodes, nlist, nnodes, dof)

Builds the stiffness matrix's sparsity pattern, node by node first and expanded to
degrees of freedom only once at the end.

The shape-tensor assembly (`k_loop!`) couples every pair of nodes in a node's own family
(its neighbours plus itself), so the sparsity pattern needs a slot for every such pair --
building it degree-of-freedom by degree-of-freedom, as an earlier version of this
function did, repeats that union `dof^2` times over (once per row/column component pair)
for no different result, since which nodes couple does not depend on which component is
asked about. Deduplicating once per node pair instead and expanding to the `dof x dof`
block only for the final, already-deduplicated result cuts the number of set insertions
by `dof^2` -- decisive in 3D, where both the typical neighbour count and `dof` are larger
than in 2D, and this step's cost had become dominant.

# Arguments
- `nodes::AbstractVector{Int64}`: Nodes whose families are included
- `nlist::Vector{Vector{Int64}}`: Neighbour list per node
- `nnodes::Int64`: Total number of nodes
- `dof::Int64`: Degrees of freedom per node
# Returns
- `K::SparseMatrixCSC`: Zero-valued sparse matrix with the pattern, size `dof*nnodes`
- `colptr::Vector{Int64}`, `rowval::Vector{Int64}`: `K`'s CSC structure, cached
  separately since the caller's fast index lookup (`searchsortedfirst`) needs them
  outside a `SparseMatrixCSC` too
"""
function build_sparsity_and_map(nodes::AbstractVector{Int64},
                                nlist::BondScalarState{Int64}, nnodes::Int64,
                                dof::Int64)
    n = dof * nnodes

    # Node-level sparsity: which node couples to which, deduplicated once regardless of
    # dof.
    node_cols = [Set{Int64}() for _ in 1:nnodes]
    @inbounds for iID in nodes
        nj = nlist[iID]
        # family of iID: its neighbours plus iID itself
        for row_node in nj
            push!(node_cols[row_node], iID)
            union!(node_cols[row_node], nj)
        end
        push!(node_cols[iID], iID)
        union!(node_cols[iID], nj)
    end

    sorted_node_cols = Vector{Vector{Int64}}(undef, nnodes)
    @inbounds for node in 1:nnodes
        v = collect(node_cols[node])
        sort!(v)
        sorted_node_cols[node] = v
    end

    # Expand to the full dof x dof structure. Column gcol = (o-1)*nnodes+col_node has the
    # same row node set for every component o of col_node, repeated for every row
    # component m -- the m-blocks come out in ascending order since row indices within a
    # block are already sorted and every entry of block m is below every entry of block
    # m+1, so rowval ends up sorted per column without an extra sort.
    colptr = Vector{Int64}(undef, n + 1)
    colptr[1] = 1
    @inbounds for o in 1:dof, col_node in 1:nnodes
        gcol = (o - 1) * nnodes + col_node
        colptr[gcol + 1] = colptr[gcol] + length(sorted_node_cols[col_node]) * dof
    end

    nnz_total = colptr[end] - 1
    rowval = Vector{Int64}(undef, nnz_total)
    nzval_arr = fill(eps(), nnz_total)

    @inbounds for o in 1:dof, col_node in 1:nnodes
        gcol = (o - 1) * nnodes + col_node
        rows_for_col = sorted_node_cols[col_node]
        idx = colptr[gcol]
        for m in 1:dof, row_node in rows_for_col
            rowval[idx] = (m - 1) * nnodes + row_node
            idx += 1
        end
    end

    K = SparseMatrixCSC(n, n, colptr, rowval, nzval_arr)

    return K, colptr, rowval
end

# =============================================================================
# Main assembly
# =============================================================================
function assemble_stiffness_with_zero_energy(K::SparseMatrixCSC{Float64,Int64},
                                             K_colptr::Vector{Int64},
                                             K_rowval::Vector{Int64},
                                             all_CB_tensors::Vector{Array{Float64,4}},
                                             nodes::AbstractVector{Int64},
                                             active_nodes::AbstractVector{Int64},
                                             dof::Int64,
                                             C_Voigt::Array{Float64,3},
                                             inverse_shape_tensor::Array{Float64,3},
                                             number_of_neighbors::Vector{Int64},
                                             nlist::BondScalarState{Int64},
                                             volume::Vector{Float64},
                                             bond_geometry::BondVectorState{Float64},
                                             omega::BondScalarState{Float64},
                                             bond_damage::BondScalarState{Float64},
                                             zStiff::Array{Float64,3}; sign = 1)
    nnodes::Int = maximum(nodes)
    max_neighbors = maximum(number_of_neighbors)

    # CB tensors allocated once externally, reused across calls
    @timeit "precompute_CB" precompute_CB_all_nodes!(all_CB_tensors, nodes, C_Voigt,
                                                     inverse_shape_tensor, nlist, volume,
                                                     bond_geometry, omega, bond_damage, dof)

    # Pre-allocated buffers — sized for max_neighbors, reused every iID iteration
    K_block = zeros(dof, dof)
    D_inv_X = Vector{Float64}(undef, dof)
    ldof = (max_neighbors + 1) * dof
    K_local = zeros(ldof, ldof)
    local_nzidx = zeros(Int, max_neighbors + 1, max_neighbors + 1)

    nzval = K.nzval   # direct reference — avoids repeated field access

    @timeit "assembly" begin
        @inbounds for iID in active_nodes
            nj = nlist[iID]
            mj = length(nj)
            D_inv_i = @view inverse_shape_tensor[iID, :, :]
            CB_k_i = all_CB_tensors[iID]
            Z_i = @view zStiff[iID, :, :]
            V_i = volume[iID]

            fill!(@view(K_local[1:((mj + 1) * dof), 1:((mj + 1) * dof)]), 0.0)

            for (j_idx, jID) in enumerate(nj)
                bond_damage[iID][j_idx] == 0.0 && continue

                ω_ij = omega[iID][j_idx] * bond_damage[iID][j_idx]
                V_j = volume[jID]
                X_ij = bond_geometry[iID][j_idx]

                # D_inv_X = D_i^{-1} * X_ij — computed once per j,
                # shared by normal k-loop and ZE k-loop
                mul!(D_inv_X, D_inv_i, X_ij)

                # ── Normal stiffness: merged fwd + bwd, all k ─────────────────
                k_loop!(K_local, K_block, CB_k_i, inverse_shape_tensor, X_ij, ω_ij, V_i,
                        V_j, mj, dof, nj, iID, volume, omega, bond_damage, j_idx)

                # ── Zero-energy stabilization: unified loop over all k ────────
                # Diagonal (k==j) and cross terms (k≠j) share the same scatter
                # pattern; they differ only in the scalar prefactor.
                # For k==j: dot_k = X_ij^T D_i^{-1} X_ij = dot_XDX
                #           → f_fwd = ω_ij*γ_fwd*V_j, f_bwd = -ω_ij*γ_bwd*V_i
                # For k≠j:  dot_k = X_ik^T D_i^{-1} X_ij  (reuses D_inv_X)
                # Both cases reduce to the same two lines below.
                for (k_idx, kID) in enumerate(nj)
                    bond_damage[iID][k_idx] == 0.0 && continue

                    ω_ik = omega[iID][k_idx] * bond_damage[iID][k_idx]
                    V_k = volume[kID]
                    dot_k = dot(bond_geometry[iID][k_idx], D_inv_X)

                    # Unified prefactors (covers k==j and k≠j):
                    #   f_fwd =  ω_ij * V_j * (δ_{kj} - ω_ik * V_k * dot_k)
                    #   f_bwd = -ω_ij * V_i * (δ_{kj} - ω_ik * V_k * dot_k)
                    base = ω_ij * ω_ik * V_k * dot_k
                    f_fwd = kID == jID ? ω_ij * V_j * (1.0 - ω_ij * V_j * dot_k) :
                            -base * V_j
                    f_bwd = kID == jID ? -ω_ij * V_i * (1.0 - ω_ij * V_j * dot_k) :
                            base * V_i

                    for o in 1:dof
                        col_ii = (o - 1) * (mj + 1) + (mj + 1)
                        col_ik = (o - 1) * (mj + 1) + k_idx
                        for m in 1:dof
                            Zmo = Z_i[m, o]
                            row_i = m * (mj + 1)
                            row_j = (m - 1) * (mj + 1) + j_idx
                            vf = f_fwd * Zmo
                            vb = f_bwd * Zmo
                            K_local[row_i, col_ii] += vf
                            K_local[row_i, col_ik] -= vf
                            K_local[row_j, col_ii] += vb
                            K_local[row_j, col_ik] -= vb
                        end
                    end
                end  # ze_loop
            end  # j_loop

            # ── FLUSH: K_local → K.nzval ──────────────────────────────────────
            # Every column of K (`build_sparsity_and_map`) holds the sorted row nodes of
            # its column node once per row component m, at the same offsets for every
            # column component o. So the position of a row node is searched once per
            # (row node, column node) pair, not once per dof pair.
            blk1 = mj + 1
            @inbounds for c in 1:blk1
                col_node = c <= mj ? nj[c] : iID
                lo = K_colptr[col_node]
                hi = lo + (K_colptr[col_node + 1] - lo) ÷ dof - 1
                for r in 1:blk1
                    row_node = r <= mj ? nj[r] : iID
                    local_nzidx[r, c] = searchsortedfirst(K_rowval, row_node, lo, hi,
                                                          Base.Order.Forward) - lo
                end
            end
            @inbounds for c in 1:blk1, o in 1:dof
                col_node = c <= mj ? nj[c] : iID
                gcol = (o - 1) * nnodes + col_node
                base = K_colptr[gcol]
                len = (K_colptr[gcol + 1] - base) ÷ dof
                for r in 1:blk1, m in 1:dof
                    val = K_local[(m - 1) * blk1 + r, (o - 1) * blk1 + c]
                    abs(val) <= 1e-14 && continue
                    nzval[base + (m - 1) * len + local_nzidx[r, c]] += sign * val
                end
            end
        end  # iID loop
    end  # assembly

    return K
end

# =============================================================================
# Voigt rotation helpers
# =============================================================================

function rotation_voigt_3D(R::AbstractMatrix{Float64}, C::AbstractMatrix{Float64})
    l1, m1, n1 = R[1, 1], R[1, 2], R[1, 3]
    l2, m2, n2 = R[2, 1], R[2, 2], R[2, 3]
    l3, m3, n3 = R[3, 1], R[3, 2], R[3, 3]
    M = [l1^2 m1^2 n1^2 2m1*n1 2l1*n1 2l1*m1;
         l2^2 m2^2 n2^2 2m2*n2 2l2*n2 2l2*m2;
         l3^2 m3^2 n3^2 2m3*n3 2l3*n3 2l3*m3;
         l2*l3 m2*m3 n2*n3 m2 * n3+m3 * n2 l2 * n3+l3 * n2 l2 * m3+l3 * m2;
         l1*l3 m1*m3 n1*n3 m1 * n3+m3 * n1 l1 * n3+l3 * n1 l1 * m3+l3 * m1;
         l1*l2 m1*m2 n1*n2 m1 * n2+m2 * n1 l1 * n2+l2 * n1 l1 * m2+l2 * m1]
    return M * C * M'
end

function rotation_voigt_2D(R::AbstractMatrix{Float64}, C::AbstractMatrix{Float64})
    l1, m1 = R[1, 1], R[1, 2]
    l2, m2 = R[2, 1], R[2, 2]
    M = [l1^2 m1^2 2l1*m1; l2^2 m2^2 2l2*m2; l1*l2 m1*m2 l1 * m2+l2 * m1]
    return M * C * M'
end

# =============================================================================
# Public interface
# =============================================================================

# `distributed`: the matrix lives in PD_Matrix (Matrix Backend CPU/GPU/Mixed), which runs
# with MPI; the serial SparseMatrixCSC path does not
function init_model(nodes::AbstractVector{Int64}, material, block_id::Int64;
                    distributed::Bool = false)
    Zero_Energy_Control.init_model(nodes, material, block_id)

    update_list = Data_Manager.get_field("Update")
    update_list .= true
    if Data_Manager.get_max_rank() > 1 && !distributed
        @abort "Correspondence matrix based with Matrix Backend: SparseArrays is not implemented for parallel runs."
    end
end

"""
    init_matrix(use_block_style = true, include_zero_energy = true; pattern = true, assemble = pattern)

Sets up the fields of the stiffness matrix (old states, zero energy stiffness), its
sparsity pattern and CB tensors (`pattern`) and assembles every node into it (`assemble`).
`pattern = false` is for a run whose matrix comes from elsewhere (a loaded reduced matrix),
`assemble = false` for one that assembles only some nodes with [`rebuild_matrix!`](@ref).
"""
function init_matrix(use_block_style::Bool = true, include_zero_energy::Bool = true;
                     pattern::Bool = true, assemble::Bool = pattern)
    # the stiffness update compares the bond damage of N and NP1
    Data_Manager.track_bond_damage_N()
    nodes = collect(1:Data_Manager.get_nnodes())
    dof::Int64 = Data_Manager.get_dof()
    nnodes = length(nodes)
    # rotational symmetry: the matrix has rows and columns of the ghosts as well (folded
    # onto the slice by the solver); only the slice nodes assemble their families
    matrix_nodes = collect(1:matrix_node_count())

    bond_geometry = Data_Manager.get_field("Bond Geometry")
    inverse_shape_tensor = Data_Manager.get_field("Inverse Shape Tensor")
    # Create a constant node tensor field for the old inverse shape tensor
    # TODO maybe later an N; NP1 field
    inverse_shape_tensorN = Data_Manager.create_constant_node_tensor_field("Old Inverse Shape Tensor",
                                                                           Float64, dof)
    inverse_shape_tensorN .= inverse_shape_tensor
    nlist = Data_Manager.get_nlist()
    number_of_neighbors = Data_Manager.get_field("Number of Neighbors")
    volume = Data_Manager.get_field("Volume")
    omega = Data_Manager.get_field("Influence Function")
    C_voigt = Data_Manager.get_field("Material Gradient")

    for iID in nodes
        if sum(C_voigt[iID, :, :]) == 0.0
            blockIDs = Data_Manager.get_field("Block_Id")
            @abort "Material gradient is zero; Please check if a correspondence material is active for block $(blockIDs[iID])."
        end
    end
    C_voigt_old = Data_Manager.create_constant_node_tensor_field("Old Material Gradient",
                                                                 Float64,
                                                                 Int64((dof *
                                                                        (dof +
                                                                         1)) /
                                                                       2))
    bond_damage = Data_Manager.get_field("Bond Damage", "NP1")

    C_voigt_trafo = _apply_rotation(C_voigt, dof, length(matrix_nodes))
    C_voigt_old .= C_voigt_trafo

    use_zero_energy,
    zStiff = _setup_zero_energy(nodes, dof, C_voigt_trafo,
                                inverse_shape_tensor,
                                include_zero_energy)
    zStiffOld = include_zero_energy ?
                Data_Manager.create_constant_node_tensor_field("Old Zero Energy Stiffness",
                                                               Float64, dof) : nothing
    zStiffOld .= zStiff
    pattern || return nothing
    # Build sparsity pattern + nzval map ONCE and store in Data_Manager
    @timeit "build_sparsity" begin
        @info "Build sparsity pattern"
        K_sparse, K_colptr,
        K_rowval = build_sparsity_and_map(nodes, nlist,
                                          length(matrix_nodes),
                                          dof)
    end
    Data_Manager.set_stiffness_matrix(K_sparse)
    Data_Manager.set_nzval_map(K_colptr, K_rowval)

    # Allocate CB tensors once with exact neighbor count — cached in Data_Manager
    all_CB_tensors = [zeros(Float64, number_of_neighbors[i], dof, dof, dof)
                      for i in matrix_nodes]
    Data_Manager.set_cb_tensors(all_CB_tensors)
    assemble || return nothing
    @info "Assemble matrix"
    @timeit "assemble" assemble_stiffness_with_zero_energy(K_sparse, K_colptr, K_rowval,
                                                           all_CB_tensors, matrix_nodes,
                                                           nodes,
                                                           dof, C_voigt_trafo,
                                                           inverse_shape_tensor,
                                                           number_of_neighbors, nlist,
                                                           volume,
                                                           bond_geometry, omega,
                                                           bond_damage, zStiff)

    Data_Manager.set_stiffness_matrix(K_sparse)
end

function compute_model(nodes::AbstractVector{Int64},
                       use_block_style::Bool = true,
                       include_zero_energy::Bool = true)
    unodes = get_stiffness_update_nodes(nodes)

    dof = Data_Manager.get_dof()
    all_nodes = collect(1:matrix_node_count())

    bond_geometry = Data_Manager.get_field("Bond Geometry")
    inverse_shape_tensor = Data_Manager.get_field("Inverse Shape Tensor")
    nlist = Data_Manager.get_nlist()
    volume = Data_Manager.get_field("Volume")
    number_of_neighbors = Data_Manager.get_field("Number of Neighbors")
    omega = Data_Manager.get_field("Influence Function")
    bond_damageN = Data_Manager.get_field("Bond Damage", "N")
    bond_damageNP1 = Data_Manager.get_field("Bond Damage", "NP1")
    C_voigt = Data_Manager.get_field("Material Gradient")

    zStiff = include_zero_energy ?
             Data_Manager.get_field("Zero Energy Stiffness") : nothing

    if include_zero_energy && zStiff !== nothing
        Zero_Energy_Control.create_zero_energy_mode_stiffness!(nodes, dof,
                                                               zero_energy_gradient(C_voigt),
                                                               inverse_shape_tensor, zStiff)
    end

    # Reuse existing K, colptr and rowval — sparsity pattern does not change
    K_sparse = Data_Manager.get_stiffness_matrix()
    K_colptr, K_rowval = Data_Manager.get_nzval_map()

    # Reuse CB tensors allocated in init_matrix — no allocation
    all_CB_tensors = Data_Manager.get_cb_tensors()
    inverse_shape_tensorN = Data_Manager.get_field("Old Inverse Shape Tensor")
    C_voigtN = Data_Manager.get_field("Old Material Gradient")
    zStiffN = include_zero_energy ?
              Data_Manager.get_field("Old Zero Energy Stiffness") : nothing

    if "Additive Model" in keys(Data_Manager.get_active_models())
        fill!(K_sparse.nzval, 0.0)
        assemble_stiffness_with_zero_energy(K_sparse, K_colptr, K_rowval,
                                            all_CB_tensors, all_nodes,
                                            nodes,
                                            dof, C_voigt,
                                            inverse_shape_tensor,
                                            number_of_neighbors, nlist,
                                            volume,
                                            bond_geometry, omega,
                                            bond_damageNP1, zStiff)

    else
        @timeit "assemble" begin
            assemble_stiffness_with_zero_energy(K_sparse, K_colptr, K_rowval,
                                                all_CB_tensors, all_nodes,
                                                unodes,
                                                dof, C_voigtN,
                                                inverse_shape_tensorN,
                                                number_of_neighbors, nlist,
                                                volume,
                                                bond_geometry, omega,
                                                bond_damageN, zStiffN;
                                                sign = -1.0)

            assemble_stiffness_with_zero_energy(K_sparse, K_colptr, K_rowval,
                                                all_CB_tensors, all_nodes,
                                                unodes,
                                                dof, C_voigt,
                                                inverse_shape_tensor,
                                                number_of_neighbors, nlist,
                                                volume,
                                                bond_geometry, omega,
                                                bond_damageNP1, zStiff)
        end
    end

    @views inverse_shape_tensorN[unodes, :, :] .= inverse_shape_tensor[unodes, :, :]
    @views C_voigtN[unodes, :, :] .= C_voigt[unodes, :, :]
    if include_zero_energy
        @views zStiffN[unodes, :, :] .= zStiff[unodes, :, :]
    end
    Data_Manager.set_stiffness_matrix(K_sparse)
end

"""
    rebuild_matrix!(active_nodes; include_zero_energy = true)

Rebuilds the stiffness matrix from a blank slate, assembling only `active_nodes` as the
active row -- the sparsity pattern is kept, every stored value starts at zero. Unlike
`compute_model`, which always subtracts an old state and adds the current one back (a
no-op when the two are equal, as they are at this point in the setup), this discards
whatever was assembled before and replaces it with exactly one pass over `active_nodes`.

Used once at setup to exclude material point nodes from the matrix-based stiffness before
a model reduction: `init_matrix` assembles every node, PD ones included, because it runs
before the reduction blocks (and therefore the PD node set) are known; this call
re-assembles from scratch with them left out, since PD nodes get their force from the
regular, damage-aware material point Verlet computation instead.

# Arguments
- `active_nodes::AbstractVector{Int64}`: Nodes assembled into the matrix
# Keywords
- `include_zero_energy::Bool`: Whether the zero energy stiffness participates
"""
function rebuild_matrix!(active_nodes::AbstractVector{Int64},
                         include_zero_energy::Bool = true)
    dof = Data_Manager.get_dof()
    all_nodes = collect(1:matrix_node_count())

    bond_geometry = Data_Manager.get_field("Bond Geometry")
    inverse_shape_tensor = Data_Manager.get_field("Inverse Shape Tensor")
    nlist = Data_Manager.get_nlist()
    volume = Data_Manager.get_field("Volume")
    number_of_neighbors = Data_Manager.get_field("Number of Neighbors")
    omega = Data_Manager.get_field("Influence Function")
    bond_damageNP1 = Data_Manager.get_field("Bond Damage", "NP1")
    C_voigt = Data_Manager.get_field("Material Gradient")
    zStiff = include_zero_energy ?
             Data_Manager.get_field("Zero Energy Stiffness") : nothing

    K_sparse = Data_Manager.get_stiffness_matrix()
    K_colptr, K_rowval = Data_Manager.get_nzval_map()
    all_CB_tensors = Data_Manager.get_cb_tensors()

    fill!(K_sparse.nzval, 0.0)
    assemble_stiffness_with_zero_energy(K_sparse, K_colptr, K_rowval,
                                        all_CB_tensors, all_nodes, active_nodes,
                                        dof, C_voigt, inverse_shape_tensor,
                                        number_of_neighbors, nlist, volume,
                                        bond_geometry, omega,
                                        bond_damageNP1, zStiff)

    Data_Manager.set_stiffness_matrix(K_sparse)
end

# =============================================================================
# Private helpers
# =============================================================================

"""
    rebuild_matrix_with_moduli!(active_nodes)

Full rebuild after the Hooke matrices (`Material Gradient`) changed, e.g. a Young's
modulus over the temperature: zero-energy stiffness from the new moduli, assembly from a
blank slate, and the "Old" fields of the incremental update follow (`compute_model`
subtracts the old contributions with them).
"""
function rebuild_matrix_with_moduli!(active_nodes::AbstractVector{Int64})
    dof = Data_Manager.get_dof()
    C_voigt = Data_Manager.get_field("Material Gradient")
    inverse_shape_tensor = Data_Manager.get_field("Inverse Shape Tensor")
    zero_energy = Data_Manager.has_key("Zero Energy Stiffness")
    if zero_energy
        zStiff = Data_Manager.get_field("Zero Energy Stiffness")
        Zero_Energy_Control.create_zero_energy_mode_stiffness!(active_nodes, dof,
                                                               zero_energy_gradient(C_voigt),
                                                               inverse_shape_tensor, zStiff)
        Data_Manager.get_field("Old Zero Energy Stiffness")[active_nodes, :,
                                                            :] .= zStiff[active_nodes,
                                                                         :,
                                                                         :]
    end
    rebuild_matrix!(active_nodes, zero_energy)
    Data_Manager.get_field("Old Material Gradient")[active_nodes, :,
                                                    :] .= C_voigt[active_nodes,
                                                                  :, :]
    Data_Manager.get_field("Old Inverse Shape Tensor")[active_nodes, :,
                                                       :] .= inverse_shape_tensor[active_nodes,
                                                                                  :,
                                                                                  :]
    return nothing
end

function _apply_rotation(C_voigt::Array{Float64,3}, dof::Int, nnodes::Int)
    if !Data_Manager.get_rotation()
        return C_voigt
    end
    C_trafo = similar(C_voigt)
    R = Data_Manager.get_field("Rotation Tensor")
    if dof == 2
        for i in 1:nnodes
            @views C_trafo[i, :, :] = rotation_voigt_2D(R[i, :, :], C_voigt[i, :, :])
        end
    else
        for i in 1:nnodes
            @views C_trafo[i, :, :] = rotation_voigt_3D(R[i, :, :], C_voigt[i, :, :])
        end
    end
    return C_trafo
end

function _setup_zero_energy(nodes, dof, C_voigt_trafo, inverse_shape_tensor,
                            include_zero_energy)
    use_zero_energy = false
    zStiff = nothing
    block = Data_Manager.analysis_model_block("Zero Energy Control Model")
    block === nothing && return use_zero_energy, zStiff
    material = Data_Manager.get_block_models(block).material
    if material !== nothing && material.base.zero_energy_control !== nothing
        if material.base.zero_energy_control == "Global"
            use_zero_energy = include_zero_energy
            if use_zero_energy
                zStiff = Data_Manager.create_constant_node_tensor_field("Zero Energy Stiffness",
                                                                        Float64, dof)
                Zero_Energy_Control.create_zero_energy_mode_stiffness!(nodes, dof,
                                                                       C_voigt_trafo,
                                                                       inverse_shape_tensor,
                                                                       zStiff)
            end
        end
    end
    return use_zero_energy, zStiff
end

"The Hooke matrices of the zero energy control: with material rotation its rotated copy."
function zero_energy_gradient(C_voigt)
    Data_Manager.has_key("Zero Energy Material Gradient") ?
    Data_Manager.get_field("Zero Energy Material Gradient") :
    C_voigt
end

"Nodes of the stiffness matrix: the local nodes, with rotational symmetry also the ghosts."
function matrix_node_count()
    n = Data_Manager.get_nnodes()
    return Data_Manager.has_rotational_symmetry() ? n + Data_Manager.get_num_responder() : n
end

function get_stiffness_update_nodes(nodes::AbstractVector{Int64})
    active_list = Data_Manager.get_field("Active")
    update_list = Data_Manager.get_field("Update")
    update_nodes = Data_Manager.get_field("Update Nodes")

    return get_active_update_nodes(active_list, update_list, nodes, update_nodes)
end

end # module
