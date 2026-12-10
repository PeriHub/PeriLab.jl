# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

#using Test
# include("../../../../../../src/PeriLab.jl")
# using .PeriLab

using StaticArrays: SMatrix, SVector
using LinearAlgebra: I

const BA = PeriLab.Solver_Manager.Model_Factory.Material.Correspondence.Bond_Associated_Correspondence

@testset "ut_bond_deformation_gradient" begin
    # homogeneous deformation: the bond deformation gradient is F itself
    F = SMatrix{2,2}(1.1, 0.2, -0.1, 0.9)
    bond = SVector(0.3, -0.4)
    @test BA.bond_deformation_gradient(F, F, bond, F * bond, sqrt(sum(abs2, bond))) ≈ F
    # the bond is always mapped onto the deformed bond
    F_j = SMatrix{2,2}(1.0, 0.0, 0.3, 1.2)
    deformed = SVector(0.5, -0.2)
    F_q = BA.bond_deformation_gradient(F, F_j, bond, deformed, sqrt(sum(abs2, bond)))
    @test F_q * bond ≈ deformed
end

@testset "ut_polar_rotation" begin
    R = SMatrix{2,2}(cos(0.3), sin(0.3), -sin(0.3), cos(0.3))
    U = SMatrix{2,2}(1.2, 0.1, 0.1, 0.9)
    @test BA.polar_rotation(R * U) ≈ R
end

@testset "ut_init_Bond-Associated" begin
    PeriLab.Data_Manager.initialize_data()
    PeriLab.Data_Manager.set_num_controller(2)
    PeriLab.Data_Manager.set_dof(3)
    nn = PeriLab.Data_Manager.create_constant_node_scalar_field("Number of Neighbors",
                                                                Int64)
    nn[:] .= 1
    nlist = PeriLab.Data_Manager.create_constant_bond_scalar_state("Neighborhoodlist",
                                                                   Int64)
    nlist[1] = [2]
    nlist[2] = [1]
    nodes = Vector{Int64}(1:2)
    PeriLab.Data_Manager.create_constant_node_scalar_field("Volume", Float64)
    PeriLab.Data_Manager.create_constant_bond_scalar_state("Influence Function", Float64)
    PeriLab.Data_Manager.create_bond_scalar_state("Bond Damage", Float64)

    m = typed_block_material(Dict("Material Model" => "Correspondence Elastic",
                                  "Symmetry" => "isotropic", "Bulk Modulus" => 1.0,
                                  "Shear Modulus" => 1.0))
    BA.init_model(nodes, m)

    @test PeriLab.Data_Manager.get_accuracy_order() == 1

    m = typed_block_material(Dict("Material Model" => "Correspondence Elastic",
                                  "Symmetry" => "isotropic", "Bulk Modulus" => 1.0,
                                  "Shear Modulus" => 1.0, "Accuracy Order" => 2))
    BA.init_model(nodes, m)

    @test PeriLab.Data_Manager.get_accuracy_order() == 2
end
@testset "ut_compute_stress_integral" begin
    dof = 2
    PeriLab.Data_Manager.initialize_data()
    PeriLab.Data_Manager.set_num_controller(2)
    PeriLab.Data_Manager.set_dof(dof)
    nn = PeriLab.Data_Manager.create_constant_node_scalar_field("Number of Neighbors",
                                                                Int64)
    nn = PeriLab.Data_Manager.create_constant_node_scalar_field("Number of Neighbors",
                                                                Int64)
    nn[:] .= 1
    nlist = PeriLab.Data_Manager.create_constant_bond_scalar_state("Neighborhoodlist",
                                                                   Int64)
    nlist[1][:] = [2]
    nlist[2][:] = [1]
    nodes = Vector{Int64}(1:2)
    omega = PeriLab.Data_Manager.create_constant_bond_scalar_state("Influence Function",
                                                                   Float64)

    omega[1][:] = [1.0]
    omega[2][:] = [2.0]
    bond_damage = PeriLab.Data_Manager.create_constant_bond_scalar_state("Bond Damage",
                                                                         Float64)
    bond_damage[1][:] = [1.0]
    bond_damage[2][:] = [1.0]
    volume = PeriLab.Data_Manager.create_constant_node_scalar_field("Volume", Float64)
    volume .= 1
    weighted_volume = PeriLab.Data_Manager.create_constant_node_scalar_field("Weighted Volume",
                                                                             Float64)
    weighted_volume .= 1

    bond_geometry = PeriLab.Data_Manager.create_constant_bond_vector_state("Bond Geometry",
                                                                           Float64,
                                                                           dof)
    bond_geometry[1][1] = [1.0, 0.0]
    bond_geometry[2][1] = [-1.0, 0.0]

    bond_length = PeriLab.Data_Manager.create_constant_bond_scalar_state("Bond Length",
                                                                         Float64;
                                                                         default_value = 1)

    deformation_gradient = PeriLab.Data_Manager.create_constant_bond_tensor_state("Bond Deformation Gradient",
                                                                                  Float64,
                                                                                  dof)
    deformation_gradient[1][1] = [1 0; 0 1]
    deformation_gradient[2][1] = [1 0; 0 1]

    bond_stresses = PeriLab.Data_Manager.create_constant_bond_tensor_state("Bond Cauchy Stress",
                                                                           Float64,
                                                                           dof)
    bond_stresses[1][1] = [1.0 0.0; 0.0 1.0]
    bond_stresses[2][1] = [1.0 0.0; 0.0 1.0]

    stress_integral = PeriLab.Data_Manager.create_constant_node_tensor_field("Stress Integral",
                                                                             Float64, dof)

    fields = (nlist = nlist, volume = volume, influence_function = omega,
              bond_damage = bond_damage, undeformed_bond = bond_geometry,
              bond_length = bond_length, weighted_volume = weighted_volume,
              deformation_gradient = deformation_gradient, stress_NP1 = bond_stresses)
    for iID in nodes
        piola = deformation_gradient[iID][1] * bond_stresses[iID][1]
        stress_integral[iID, :, :] = BA.integral_term(fields, iID, 1, nlist[iID][1], piola)
    end
    expected_stress_integral = [[0.0 0.0; 0.0 1.0], [0.0 0.0; 0.0 2.0]]
    @test isapprox(stress_integral[1, :, :], expected_stress_integral[1][:, :])
    @test isapprox(stress_integral[2, :, :], expected_stress_integral[2][:, :])
end

@testset "ut_plastic_bond_point" begin
    DM = PeriLab.Data_Manager
    DM.initialize_data()
    DM.set_num_controller(2)
    DM.set_dof(2)
    nn = DM.create_constant_node_scalar_field("Number of Neighbors", Int64)
    nn .= 2
    DM.create_constant_node_vector_field("Coordinates", Float64, 2)
    CORR = PeriLab.Solver_Manager.Model_Factory.Material.Correspondence
    LAW = CORR.Correspondence_Law
    m = typed_block_material(Dict("Material Model" => "Correspondence Elastic+Correspondence Plastic",
                                  "Symmetry" => "isotropic plane strain",
                                  "Bulk Modulus" => 10.0, "Shear Modulus" => 4.0,
                                  "Yield Stress" => 0.01, "Bond Associated" => true))
    parts = Tuple(m.model.parts)
    CORR.Correspondence_Elastic.init_model([1, 2], parts[1], m, 1)
    CORR.Correspondence_Plastic.init_model([1, 2], parts[2], m, 1)
    fields = map(part -> LAW.bond_law_fields(part, m, 0.0, 1.0), parts)
    strain_increment = SMatrix{2,2}(0.02, 0.01, 0.01, 0.0)
    stress = LAW.apply_laws(parts, fields, LAW.BondPoint(2, 1), strain_increment,
                            zero(strain_increment), zero(strain_increment))
    plastic_strain = DM.get_field("Plastic Bond Strain", "NP1")
    # the history of bond 1 of node 2 is written, no other
    @test plastic_strain[2][1] > 0
    @test plastic_strain[2][2] == 0 && all(iszero, plastic_strain[1])
    # radial return onto the yield surface
    deviator = stress - sum(stress[k, k] for k in 1:2) / 2 * I
    @test sqrt(1.5 * sum(abs2, deviator)) ≈ 0.01
end
