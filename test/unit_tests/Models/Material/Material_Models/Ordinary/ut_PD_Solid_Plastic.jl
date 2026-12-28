# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

#using Test
#include("../../../../../../src/PeriLab.jl")
#using .PeriLab

@testset "get_name&fe_support" begin
    @test parentmodule(PeriLab.ParameterSpec.lookup_model(:material, "PD Solid Plastic")) ===
          PeriLab.Solver_Manager.Model_Factory.Material.PD_Solid_Plastic
    @test !(PeriLab.Solver_Manager.Model_Factory.Material.PD_Solid_Plastic.fe_support())
end

@testset "ut_init_model" begin
    nodes = 2

    PeriLab.Data_Manager.initialize_data()
    PeriLab.Data_Manager.set_num_controller(nodes)
    dof = 3
    PeriLab.Data_Manager.set_dof(dof)
    horizon = PeriLab.Data_Manager.create_constant_node_scalar_field("Horizon", Float64)

    horizon[1] = 3
    horizon[2] = 2

    nn = PeriLab.Data_Manager.create_constant_node_scalar_field("Number of Neighbors",
                                                                Int64)

    nn .= 1
    @test_throws PeriLab.PeriLabError typed_block_material(Dict("Material Model" => "PD Solid Plastic",
                                                                "Bulk Modulus" => 1.0,
                                                                "Shear Modulus" => 1.0))

    material = typed_block_material(Dict("Material Model" => "PD Solid Plastic",
                                         "Bulk Modulus" => 1.0, "Shear Modulus" => 1.0,
                                         "Yield Stress" => 5.3))
    PeriLab.Solver_Manager.Model_Factory.Material.PD_Solid_Plastic.init_model(Vector{Int64}(1:nodes),
                                                                              material.model,
                                                                              material, 1)
    # a solver step without material models keeps the plastic state (NP1 starts as a copy of N)
    PeriLab.Data_Manager.create_constant_node_scalar_field("Active", Bool;
                                                           default_value = true)
    PeriLab.Data_Manager.get_field("Lambda Plastic", "NP1") .= 0.3
    PeriLab.Data_Manager.get_field("Deviatoric Plastic Extension State", "NP1")[1] .= 0.2
    for _ in 1:3
        PeriLab.Data_Manager.switch_NP1_to_N()
    end
    @test PeriLab.Data_Manager.get_field("Lambda Plastic", "N") == [0.3, 0.3]
    @test PeriLab.Data_Manager.get_field("Deviatoric Plastic Extension State", "N")[1] ==
          [0.2]

    PSP = PeriLab.Solver_Manager.Model_Factory.Material.PD_Solid_Plastic
    # full neighborhood, omega = 1: sum(xi^2 V) = 4 pi delta^5/5 (3D) and pi delta^4 t/2 (2D)
    for δ in (3.0, 2.0)
        m = 4 * pi * δ^5 / 5
        @test PSP.yield_value(5.3, m, m, "3D") ≈ 25 * 5.3^2 / (8 * pi * δ^5)
        for t in (1.0, 0.25), symmetry in ("plane stress", "plane strain")
            m = pi * δ^4 * t / 2
            @test PSP.yield_value(2.2, m, m, symmetry) ≈ 8 * 2.2^2 / (3 * pi * δ^4 * t)
        end
    end
end

@testset "plastic! loads, unloads and reloads" begin
    PSP = PeriLab.Solver_Manager.Model_Factory.Material.PD_Solid_Plastic
    volume, neighbors, ones2 = [1.0, 1.0, 1.0], [2, 3], [1.0, 1.0]
    alpha, yield = 2.0, 0.25       # norm of the force state limited to sqrt(0.5)
    plastic = [0.0, 0.0]
    step!(e) = (f = alpha .* [e, -e];
                PSP.plastic!(f, plastic, ones2, ones2, volume, neighbors, alpha, yield);
                f[1])
    @test step!(0.1) ≈ 0.2         # elastic
    @test plastic == [0.0, 0.0]
    @test step!(1.0) ≈ 0.5         # yielding: alpha*(e - ep) = 0.5
    @test plastic ≈ [0.75, -0.75]
    @test step!(1.0) ≈ 0.5         # the same deformation again changes nothing
    @test plastic ≈ [0.75, -0.75]
    @test step!(0.9) ≈ 0.3         # unloading starts at the yield value
    @test step!(0.75)≈0.0 atol=1e-14
    @test step!(0.0) ≈ -0.5        # yields in the other direction
    @test plastic ≈ [0.25, -0.25]
    # broken bond: no force, no plastic flow
    plastic .= [0.75, -0.75]
    f = [alpha * 1.0, 0.0]
    PSP.plastic!(f, plastic, ones2, [1.0, 0.0], volume, neighbors, alpha, yield)
    @test f ≈ [0.5, 0.0] && plastic[2] == -0.75
end
