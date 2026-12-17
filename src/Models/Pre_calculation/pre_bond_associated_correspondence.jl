# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

module Pre_Bond_Associated_Correspondence

using .......Data_Manager
using .......Geometry: compute_weighted_deformation_gradient
using StaticArrays: @MVector, MVector, SVector
using LinearAlgebra: det, tr
using .......PeriLabExceptions: @abort
export fields_for_local_synchronization
export init_model
export compute_model

using ......ParameterSpec: @params, register_pre_calculation
"Switch only: this pre-calculation has no parameters."
@params "Computes the shape tensor and deformation gradient of each bond for bond-associated correspondence materials" struct BondAssociatedCorrespondenceParams
end
function __init__()
    register_pre_calculation("Bond Associated Correspondence",
                             BondAssociatedCorrespondenceParams)
end

using .......Helpers: invert, qdim

"""
    init_model(nodes, p, pre_calculation, block)

Inits the bond deformation gradient calculation.

# Arguments
- `nodes::AbstractVector{Int64}`: List of block nodes.
- `p::BondAssociatedCorrespondenceParams`: The model parameters.
- `pre_calculation`: `nothing` (pre-calculations have no shared parameters).
- `block::Int64`: The current block.

"""
function init_model(nodes::AbstractVector{Int64}, p::BondAssociatedCorrespondenceParams,
                    pre_calculation, block::Int64)
    dof = Data_Manager.get_dof()
    Data_Manager.create_constant_bond_tensor_state("Bond Associated Deformation Gradient",
                                                   Float64, dof)
    Data_Manager.create_constant_node_tensor_field("Deformation Gradient", Float64, dof)
    Data_Manager.create_constant_bond_vector_state("Lagrangian Gradient Weights", Float64,
                                                   dof)
    Data_Manager.create_constant_node_tensor_field("Weighted Deformation Gradient",
                                                   Float64, dof)

    #https://arxiv.org/pdf/2004.11477
    # maybe as static array

    accuracy_order = Data_Manager.get_accuracy_order()
    dim = qdim(accuracy_order, dof)
    if "Q Vector" in Data_Manager.get_all_field_keys()
        return
    end
    Data_Manager.create_constant_free_size_field("Q Vector", Float64, (dim,);
                                                 default_value = 1)
    Data_Manager.create_constant_free_size_field("Minv Matrix", Float64, (dim, dim))
    Data_Manager.create_constant_free_size_field("M temporary Matrix", Float64, (dim, dim))
end

"""
    compute_model(nodes, p, pre_calculation, block, time, dt)

Compute the bond deformation gradient.

# Arguments
- `nodes`: List of nodes.
- `p::BondAssociatedCorrespondenceParams`: The model parameters.
- `pre_calculation`: `nothing` (pre-calculations have no shared parameters).
- `block::Int64`: The current block.
- `time::Float64`: The current time.
- `dt::Float64`: The current time step.
"""

function compute_model(nodes::AbstractVector{Int64}, p::BondAssociatedCorrespondenceParams,
                       pre_calculation, block::Int64, time::Float64, dt::Float64)
    dof = Data_Manager.get_dof()
    nlist = Data_Manager.get_nlist()
    volume = Data_Manager.get_field("Volume")
    omega = Data_Manager.get_field("Influence Function")
    bond_damage = Data_Manager.get_bond_damage("NP1")
    bond_geometry = Data_Manager.get_field("Bond Geometry")
    deformation_gradient = Data_Manager.get_field("Deformation Gradient")
    displacement = Data_Manager.get_field("Displacements", "NP1")
    gradient_weights = Data_Manager.get_field("Lagrangian Gradient Weights")
    weighted_volume = Data_Manager.get_field("Weighted Volume")
    bond_length = Data_Manager.get_field("Bond Length")
    deformation_gradient = Data_Manager.get_field("Weighted Deformation Gradient")
    horizon = Data_Manager.get_field("Horizon")
    ba_deformation_gradient = Data_Manager.get_field("Bond Associated Deformation Gradient")
    ba_rotation_tensor = Data_Manager.get_field("Bond Rotation Tensor", "NP1")
    accuracy_order = Data_Manager.get_accuracy_order()

    Q = Data_Manager.get_field("Q Vector")
    Minv = Data_Manager.get_field("Minv Matrix")
    M = Data_Manager.get_field("M temporary Matrix")

    compute_weighted_volume!(weighted_volume, nodes, nlist, volume, bond_damage, omega)

    compute_Lagrangian_gradient_weights(nodes,
                                        dof,
                                        accuracy_order,
                                        volume,
                                        nlist,
                                        horizon,
                                        bond_damage,
                                        omega,
                                        Q,
                                        M,
                                        Minv,
                                        bond_geometry,
                                        gradient_weights)
    compute_weighted_deformation_gradient(nodes,
                                          nlist,
                                          volume,
                                          gradient_weights,
                                          displacement,
                                          deformation_gradient)
end

function compute_weighted_volume!(weighted_volume::Vector{Float64},
                                  nodes::AbstractVector{Int64},
                                  nlist::Union{BondScalarState{Int64},SubArray},
                                  volume::Vector{Float64},
                                  bond_damage::BondScalarState{Float64},
                                  omega::BondScalarState{Float64})
    for iID in nodes
        weighted_volume[iID] = 0
        @fastmath @inbounds @simd for jID in eachindex(nlist[iID])
            weighted_volume[iID] += bond_damage[iID][jID] * omega[iID][jID] *
                                    volume[nlist[iID][jID]]
        end
    end
end

"""
accuracy_order::Int64 - needs a number of bonds which are linear independent

"""

function calculate_Q(accuracy_order::Int64,
                     dof::Int64,
                     bond_geometry::AbstractVector{Float64},
                     horizon::Union{Int64,Float64},
                     Q::Vector{Float64})
    counter = 0
    # the exponents as an immutable SVector: no heap allocation per bond
    for this_order in 1:accuracy_order
        for p1 in this_order:-1:0
            if dof == 3
                for p2 in (this_order - p1):-1:0
                    # Calculate the product for Q[counter]
                    counter += 1
                    Q[counter] = prod_Q(bond_geometry, horizon,
                                        SVector(p1, p2, this_order - p1 - p2), Q[counter])
                end
            else
                counter += 1
                Q[counter] = prod_Q(bond_geometry, horizon, SVector(p1, this_order - p1),
                                    Q[counter])
            end
        end
    end
    return Q
end

function prod_Q(bond_geometry, horizon, p, Q)
    Q = 1
    @inbounds @fastmath for m in axes(p, 1)
        @views @inbounds @fastmath for pc in 1:p[m]
            Q *= bond_geometry[m] / horizon
        end
    end
    return Q
end

function compute_Lagrangian_gradient_weights(nodes::AbstractVector{Int64},
                                             dof::Int64,
                                             accuracy_order::Int64,
                                             volume::AbstractVector{Float64},
                                             nlist::Union{BondScalarState{Int64},SubArray},
                                             horizon::Union{SubArray,Vector{Float64}},
                                             bond_damage::Union{SubArray,
                                                                BondScalarState{Float64}},
                                             omega::Union{SubArray,
                                                          BondScalarState{Float64}},
                                             Q,
                                             M,
                                             Minv,
                                             bond_geometry,
                                             gradient_weights)
    for iID in nodes
        M .= 0
        # bg = @view bond_geometry[iID]
        for (jID, nID) in enumerate(nlist[iID])
            Q = calculate_Q(accuracy_order, dof, bond_geometry[iID][jID], horizon[iID], Q)
            QTQ!(M, omega[iID][jID], bond_damage[iID][jID], volume[nID], Q)
        end

        # M scales with (omega * volume)^n, i.e. with the units and the mesh size; the
        # singularity check runs on M / (tr(M) / n), so only the bond geometry decides
        scale = tr(M) / size(M, 1)
        if !(scale > 0)
            moment_matrix_singular(iID, M, accuracy_order, dof, bond_damage)
            return
        end
        M ./= scale
        # in place and without allocations (the size of M is only known at run time)
        if abs(invert_in_place!(Minv, M)) < 1e-12
            moment_matrix_singular(iID, M, accuracy_order, dof, bond_damage)
            return
        end
        Minv ./= scale

        @fastmath @inbounds @simd for jID in eachindex(nlist[iID])
            Q = calculate_Q(accuracy_order, dof, bond_geometry[iID][jID], horizon[iID], Q)
            # this comes from Eq(19) in 10.1007/s40571-019-00266-9
            # or example 1 in https://arxiv.org/pdf/2004.11477
            # Eq (3) flowing
            compute_gradient_weights!(gradient_weights,
                                      dof,
                                      omega,
                                      bond_damage,
                                      horizon,
                                      Minv,
                                      Q,
                                      iID,
                                      jID)
        end
    end
end
"""
    invert_in_place!(Ainv, A)

Writes the inverse of the square matrix `A` into `Ainv` (Gauss-Jordan elimination with
partial pivoting) and returns the determinant of `A`; `A` is overwritten. Returns 0 without
a valid `Ainv` if a pivot is zero. Allocates nothing.
"""
function invert_in_place!(Ainv::AbstractMatrix{Float64}, A::AbstractMatrix{Float64})
    n = size(A, 1)
    fill!(Ainv, 0.0)
    @inbounds for i in 1:n
        Ainv[i, i] = 1.0
    end
    determinant = 1.0
    @inbounds for k in 1:n
        pivot_row = k
        largest = abs(A[k, k])
        for i in (k + 1):n
            if abs(A[i, k]) > largest
                largest = abs(A[i, k])
                pivot_row = i
            end
        end
        if pivot_row != k
            for j in 1:n
                A[k, j], A[pivot_row, j] = A[pivot_row, j], A[k, j]
                Ainv[k, j], Ainv[pivot_row, j] = Ainv[pivot_row, j], Ainv[k, j]
            end
            determinant = -determinant
        end
        pivot = A[k, k]
        determinant *= pivot
        pivot == 0 && return 0.0
        inverse_pivot = 1 / pivot
        for j in 1:n
            A[k, j] *= inverse_pivot
            Ainv[k, j] *= inverse_pivot
        end
        for i in 1:n
            i == k && continue
            factor = A[i, k]
            factor == 0 && continue
            for j in 1:n
                A[i, j] -= factor * A[k, j]
                Ainv[i, j] -= factor * Ainv[k, j]
            end
        end
    end
    return determinant
end

function moment_matrix_singular(iID, M, accuracy_order, dof, bond_damage)
    bonds = count(!iszero, bond_damage[iID])
    @abort "Bond associated correspondence: the moment matrix of node $iID is singular. " *
           "Accuracy Order $accuracy_order in $(dof)D needs at least $(size(M, 1)) bonds " *
           "in linearly independent directions (more for a well conditioned matrix); " *
           "the node has $bonds unbroken bonds. Increase the horizon (about 2.5 dx or " *
           "more for Accuracy Order 1, larger for higher orders) or lower the Accuracy " *
           "Order. Nodes at corners, next to a bond filter or at a crack have the fewest bonds."
end

function QTQ!(M, omega, bond_damage, volume, Q)
    # each operation does not need the sum. It's an integral over all neighbor nodes.
    @inbounds @fastmath for m in axes(M, 1)
        @inbounds @fastmath for n in axes(M, 2)
            M[m, n] += omega * bond_damage * volume * Q[m] * Q[n]
        end
    end
end

function compute_gradient_weights!(gradient_weights,
                                   dof,
                                   omega,
                                   bond_damage,
                                   horizon,
                                   Minv,
                                   Q,
                                   iID,
                                   jID)
    gradient_weights[iID][jID] = gradient_weight(eltype(gradient_weights[iID]),
                                                 omega[iID][jID], bond_damage[iID][jID],
                                                 horizon[iID], Minv, Q)
end

function gradient_weight(::Type{SVector{D,T}}, omega, bond_damage, horizon, Minv,
                         Q) where {D,T}
    return SVector{D,T}(ntuple(Val(D)) do idof # Eq (3) flowing
                            weight = zero(T)
                            @inbounds @fastmath for m in axes(Minv, 2)
                                weight += omega * bond_damage /
                                          horizon *
                                          Minv[idof, m] *
                                          Q[m]
                            end
                            weight
                        end)
end

"""
    fields_for_local_synchronization(model::String)

Returns a user developer defined local synchronization. This happens before each model.



# Arguments

"""
function fields_for_local_synchronization(model::String)
    # download_from_cores = false
    # upload_to_cores = true
    # Data_Manager.set_local_synch(model, "Bond Forces", download_from_cores, upload_to_cores)
end

end
