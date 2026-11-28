# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

#using Test
#include("../../../../src/PeriLab.jl")
#import .PeriLab

@test parentmodule(PeriLab.ParameterSpec.lookup_model(:thermal, "Thermal Expansion")) ===
      PeriLab.Solver_Manager.Model_Factory.Thermal.Thermal_Expansion

@testset "ut_thermal_deformation" begin
    nnodes = 2
    dof = 2

    PeriLab.Data_Manager.initialize_data()
    PeriLab.Data_Manager.set_dof(dof)
    PeriLab.Data_Manager.set_num_controller(2)
    nn = PeriLab.Data_Manager.create_constant_node_scalar_field("Number of Neighbors",
                                                                Int64)
    nn[1] = 2
    nn[2] = 3
    temperature_N,
    temperature_NP1 = PeriLab.Data_Manager.create_node_scalar_field("Temperature",
                                                                    Float64)
    undeformed_bond = PeriLab.Data_Manager.create_constant_bond_vector_state("Bond Geometry",
                                                                             Float64, dof)
    deformed_bond_N,
    deformed_bond_NP1 = PeriLab.Data_Manager.create_bond_vector_state("Deformed Bond Geometry",
                                                                      Float64,
                                                                      dof)
    undeformed_bond_length = PeriLab.Data_Manager.create_constant_bond_scalar_state("Bond Length",
                                                                                    Float64)

    deformed_bond_length_N,
    deformed_bond_length_NP1 = PeriLab.Data_Manager.create_bond_scalar_state("Deformed Bond Length",
                                                                             Float64)

    undeformed_bond[1][1] = [0, 1]
    undeformed_bond_length[1][1] = 1
    undeformed_bond[1][2] = [1, 1]
    undeformed_bond_length[1][2] = sqrt(2)

    undeformed_bond[2][1] = [-1, -1]
    undeformed_bond_length[2][1] = sqrt(2)
    undeformed_bond[2][2] = [10, -10]
    undeformed_bond_length[2][2] = sqrt(200)
    undeformed_bond[2][3] = [0.1, 0]
    undeformed_bond_length[2][3] = 0.1

    deformed_bond_NP1[1][1] = [0, 1]
    deformed_bond_length_NP1[1][1] = 1
    deformed_bond_NP1[1][2] = [1, 1]
    deformed_bond_length_NP1[1][2] = sqrt(2)

    deformed_bond_NP1[2][1] = [-1, -1]
    deformed_bond_length_NP1[2][1] = sqrt(2)
    deformed_bond_NP1[2][2] = [10, -10]
    deformed_bond_length_NP1[2][2] = sqrt(200)
    deformed_bond_NP1[2][3] = [0.1, 0]
    deformed_bond_length_NP1[2][3] = 0.1

    nodes = Vector{Int64}(1:nnodes)
    th = typed_model(:thermal,
                     Dict("Thermal Model" => "Thermal Expansion",
                          "Thermal Expansion Coefficient" => 1.0,
                          "Reference Temperature" => 0.0);
                     name_key = "Thermal Model")

    temperature_NP1 .= 0
    PeriLab.Solver_Manager.Model_Factory.Thermal.Thermal_Expansion.compute_model(nodes,
                                                                                 th.model,
                                                                                 th, 1,
                                                                                 1.0, 1.0)

    for iID in nodes
        for jID in nn[iID]
            for i in 1:dof
                @test deformed_bond_NP1[iID][jID][i] == undeformed_bond[iID][jID][i]
            end
        end
    end

    # temperature_NP1 .= 1
    # PeriLab.Solver_Manager.Model_Factory.Thermal.Thermal_Expansion.compute_model(nodes, thermal_parameter, 1, 1.0, 1.0)

    # for iID in nodes
    #     for jID in nn[iID]
    #         @test deformed_bond_NP1[iID][jID] == .-undeformed_bond[iID][jID]
    #     end
    # end

    # temperature_NP1 .= 2
    # PeriLab.Solver_Manager.Model_Factory.Thermal.Thermal_Expansion.compute_model(nodes, thermal_parameter, 1, 1.0, 1.0)

    # for iID in nodes
    #     for jID in nn[iID]
    #         @test isapprox(deformed_bond_NP1[iID][jID] .+ 1,
    #                        .-undeformed_bond[iID][jID] .* 2 .+ 1)
    #     end
    # end

    # temperature_NP1[1] = 2
    # temperature_NP1[2] = -23

    # thermal_parameter = Dict("Thermal Expansion Coefficient" => [-1.1,2.1], "Reference Temperature" => 0.0)
    # PeriLab.Solver_Manager.Model_Factory.Thermal.Thermal_Expansion.compute_model(nodes, thermal_parameter, 1, 1.0, 1.0)

    # for iID in nodes
    #     for jID in nn[iID]
    #         @test isapprox(deformed_bond_NP1[iID][jID][1] + 1,
    #                        .-undeformed_bond[iID][jID][1] * -1.1 * temperature_NP1[iID] +
    #                        1)
    #         @test isapprox(deformed_bond_NP1[iID][jID][2] + 1,
    #                        .-undeformed_bond[iID][jID][2] * 2.1 * temperature_NP1[iID] +
    #                        1)
    #     end
    # end
end

@testset "thermal expansion with stress-free strain" begin
    TE = PeriLab.Solver_Manager.Model_Factory.Thermal.Thermal_Expansion
    dof = 2
    PeriLab.Data_Manager.initialize_data()
    PeriLab.Data_Manager.set_dof(dof)
    PeriLab.Data_Manager.set_num_controller(1)
    nn = PeriLab.Data_Manager.create_constant_node_scalar_field("Number of Neighbors",
                                                                Int64)
    nn[1] = 1
    _, temperature = PeriLab.Data_Manager.create_node_scalar_field("Temperature", Float64)
    xi = PeriLab.Data_Manager.create_constant_bond_vector_state("Bond Geometry", Float64,
                                                                dof)
    _, deformed = PeriLab.Data_Manager.create_bond_vector_state("Deformed Bond Geometry",
                                                                Float64, dof)
    len = PeriLab.Data_Manager.create_constant_bond_scalar_state("Bond Length", Float64)
    _, deformed_len = PeriLab.Data_Manager.create_bond_scalar_state("Deformed Bond Length",
                                                                    Float64)
    xi[1][1] = [0.0, 1.0]
    deformed[1][1] = [0.0, 1.0]
    len[1][1] = 1.0
    deformed_len[1][1] = 1.0
    th = typed_model(:thermal,
                     Dict("Thermal Model" => "Thermal Expansion",
                          "Thermal Expansion Coefficient" => 1e-4,
                          "Reference Temperature" => 0.0,
                          "Solidification Temperature" => 353.15);
                     name_key = "Thermal Model")
    @test th.model.solidification_temperature == 353.15
    TE.init_model([1], th.model, th, 1)
    eps_star = PeriLab.Data_Manager.get_field("Stress-Free Strain")
    eps_star[1, :, :] = [0 1e-3; 1e-3 2e-3]
    temperature[1] = 10.0
    TE.compute_model([1], th.model, th, 1, 1.0, 1.0)
    expected = [-1e-3, 1 - 3e-3]
    @test collect(deformed[1][1]) ≈ expected atol=1e-15
    @test deformed_len[1][1] ≈ sqrt(sum(abs2, expected)) atol=1e-15
end
