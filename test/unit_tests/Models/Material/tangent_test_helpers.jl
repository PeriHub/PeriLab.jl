# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

using LinearAlgebra: norm
using StaticArrays: SVector, SMatrix

"""
    tangent_matrix(tangent) -> Matrix{Float64}

Dense `n·D × n·D` matrix `K_qp = δ_qp B_q + L_q P G_p` of an `ElementTangent` with `n`
bonds, bond `q` in rows `(q-1)D+1 : qD`.
"""
function tangent_matrix(tangent)
    number_of_bonds = length(tangent.neighbors)
    D = size(eltype(tangent.bond_stiffness), 1)
    K = zeros(number_of_bonds * D, number_of_bonds * D)
    rows(q) = ((q - 1) * D + 1):(q * D)
    for q in 1:number_of_bonds
        K[rows(q), rows(q)] .+= tangent.bond_stiffness[q]
        for p in 1:number_of_bonds
            K[rows(q), rows(p)] .+= tangent.force_operator[q] * tangent.point_tangent *
                                    tangent.strain_operator[p]
        end
    end
    return K
end

"""
    numerical_bond_tangent(bond_forces, η; step = 1e-7) -> Matrix{Float64}

Central finite differences of `bond_forces(η)::Vector{SVector{D}}` with respect to the bond
displacements `η::Vector{SVector{D}}`, in the layout of `tangent_matrix`.
"""
function numerical_bond_tangent(bond_forces, η::Vector{SVector{D,Float64}};
                                step = 1e-7) where {D}
    number_of_bonds = length(η)
    K = zeros(number_of_bonds * D, number_of_bonds * D)
    flat(forces) = reduce(vcat, Vector.(forces))
    for p in 1:number_of_bonds, m in 1:D
        unit = SVector{D,Float64}(ntuple(k -> k == m ? step : 0.0, D))
        η_plus = copy(η)
        η_minus = copy(η)
        η_plus[p] += unit
        η_minus[p] -= unit
        K[:, (p - 1) * D + m] = (flat(bond_forces(η_plus)) - flat(bond_forces(η_minus))) /
                                (2 * step)
    end
    return K
end

"""
    bond_element_setup(dof, number_of_neighbors)

One point (node 1) with `number_of_neighbors` bonds to nodes `2, 3, …`; random undeformed
bonds, the first bond broken. Returns the undeformed bonds.
"""
function bond_element_setup(dof::Int64, number_of_neighbors::Int64)
    nnodes = number_of_neighbors + 1
    PeriLab.Data_Manager.initialize_data()
    PeriLab.Data_Manager.set_num_controller(nnodes)
    PeriLab.Data_Manager.set_dof(dof)
    neighbors = PeriLab.Data_Manager.create_constant_node_scalar_field("Number of Neighbors",
                                                                       Int64)
    neighbors .= 1
    neighbors[1] = number_of_neighbors
    nlist = PeriLab.Data_Manager.create_constant_bond_scalar_state("Neighborhoodlist",
                                                                   Int64)
    nlist[1] .= 2:nnodes
    horizon = PeriLab.Data_Manager.create_constant_node_scalar_field("Horizon", Float64)
    horizon .= 2.0
    volume = PeriLab.Data_Manager.create_constant_node_scalar_field("Volume", Float64)
    volume .= 0.1 .+ 0.01 .* (1:nnodes)
    PeriLab.Data_Manager.create_constant_bond_vector_state("Bond Forces", Float64, dof)
    _, damage = PeriLab.Data_Manager.create_bond_scalar_state("Bond Damage", Float64;
                                                              default_value = 1)
    damage[1][1] = 0.0
    PeriLab.Data_Manager.create_bond_vector_state("Deformed Bond Geometry", Float64, dof)
    PeriLab.Data_Manager.create_bond_scalar_state("Deformed Bond Length", Float64)
    omega = PeriLab.Data_Manager.create_constant_bond_scalar_state("Influence Function",
                                                                   Float64)
    omega[1] .= 1.0
    bond = PeriLab.Data_Manager.create_constant_bond_vector_state("Bond Geometry", Float64,
                                                                  dof)
    bond_length = PeriLab.Data_Manager.create_constant_bond_scalar_state("Bond Length",
                                                                         Float64)
    for q in 1:number_of_neighbors
        bond[1][q] = SVector{dof,Float64}(0.3 .+ rand(dof))
        bond_length[1][q] = norm(bond[1][q])
    end
    return bond[1]
end

"Sets the deformed bonds of node 1 to `ξ + η`."
function set_bond_displacements!(undeformed_bond, η)
    deformed_bond = PeriLab.Data_Manager.get_field("Deformed Bond Geometry", "NP1")
    deformed_length = PeriLab.Data_Manager.get_field("Deformed Bond Length", "NP1")
    for q in eachindex(η)
        deformed_bond[1][q] = undeformed_bond[q] + η[q]
        deformed_length[1][q] = norm(deformed_bond[1][q])
    end
end
