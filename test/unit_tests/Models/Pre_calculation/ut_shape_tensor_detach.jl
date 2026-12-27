# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

using LinearAlgebra: diagm

@testset "Detach Damage" begin
    DM = PeriLab.Data_Manager
    Shape_Tensor = PeriLab.Solver_Manager.Model_Factory.Pre_Calculation.Shape_Tensor
    material(extra) = typed_block_material(merge(Dict("Material Model" => "Correspondence Elastic",
                                                      "Symmetry" => "isotropic",
                                                      "Bulk Modulus" => 1.0,
                                                      "Shear Modulus" => 1.0), extra))
    DM.initialize_data()
    DM.set_num_controller(3)
    DM.set_dof(2)
    damage = DM.create_node_scalar_field("Damage", Float64)[2]
    damage .= [0.2, 0.5, 0.9]
    Kinv = ones(3, 2, 2)

    # default 1: off, nothing changes
    m = material(Dict())
    @test m.base.detach_damage == 1.0
    DM.set_block_models(1, DM.BlockModels(material = m))
    Shape_Tensor.detach_nodes!(Kinv, [1, 2, 3], 1)
    @test Kinv == ones(3, 2, 2)

    # damage index >= value: K⁻¹ = 0; only the given nodes
    DM.set_block_models(1,
                        DM.BlockModels(material = material(Dict("Detach Damage" => 0.5))))
    Shape_Tensor.detach_nodes!(Kinv, [1, 2], 1)
    @test all(iszero, Kinv[2, :, :])
    @test Kinv[1, :, :] == ones(2, 2) && Kinv[3, :, :] == ones(2, 2)

    @test_throws PeriLab.PeriLabError material(Dict("Detach Damage" => 0.0))
    @test_throws PeriLab.PeriLabError material(Dict("Detach Damage" => 1.5))
end

@testset "Detach Eigenvalue Ratio" begin
    DM = PeriLab.Data_Manager
    Shape_Tensor = PeriLab.Solver_Manager.Model_Factory.Pre_Calculation.Shape_Tensor
    material(extra) = typed_block_material(merge(Dict("Material Model" => "Correspondence Elastic",
                                                      "Symmetry" => "isotropic",
                                                      "Bulk Modulus" => 1.0,
                                                      "Shear Modulus" => 1.0), extra))
    set_ratio(value) = DM.set_block_models(1,
                                           DM.BlockModels(material = material(Dict("Detach Eigenvalue Ratio" =>
                                                                                       value))))
    for dof in (2, 3)
        DM.initialize_data()
        DM.set_num_controller(4)
        DM.set_dof(dof)
        # rotated, so that the smallest eigenvalue is not a diagonal entry
        c, s = cos(0.4), sin(0.4)
        R = dof == 2 ? [c -s; s c] : [c -s 0; s c 0; 0 0 1]
        K = zeros(4, dof, dof)
        set_K!(i, smallest) = (K[i, :, :] = R * diagm([smallest; fill(4.0, dof - 1)]) * R')
        foreach(i -> set_K!(i, 2.0), 1:4)
        Kinv = ones(4, dof, dof)

        # default 0: off, no reference field
        DM.set_block_models(1, DM.BlockModels(material = material(Dict())))
        Shape_Tensor.init_minimum_eigenvalue!(K, 1:4, 1)
        @test !DM.has_key("Shape Tensor Initial Minimum Eigenvalue")
        Shape_Tensor.detach_ill_conditioned!(Kinv, K, 1:4, 1)
        @test Kinv == ones(4, dof, dof)

        set_ratio(0.1)
        Shape_Tensor.init_minimum_eigenvalue!(K, 1:4, 1)
        reference = DM.get_field("Shape Tensor Initial Minimum Eigenvalue")
        @test reference ≈ fill(2.0, 4)
        set_K!(2, 0.19)
        set_K!(3, 0.21)
        set_K!(4, 0.0)
        # the next solver step initializes the models again: the reference stays
        Shape_Tensor.init_minimum_eigenvalue!(K, 1:4, 1)
        @test reference ≈ fill(2.0, 4)

        # below 0.1 * 2: K⁻¹ = 0; only the given nodes
        Shape_Tensor.detach_ill_conditioned!(Kinv, K, 1:3, 1)
        @test all(iszero, Kinv[2, :, :])
        @test all(==(1.0), Kinv[[1, 3, 4], :, :])
    end

    @test_throws PeriLab.PeriLabError material(Dict("Detach Eigenvalue Ratio" => -0.1))
    @test_throws PeriLab.PeriLabError material(Dict("Detach Eigenvalue Ratio" => 1.0))
end
