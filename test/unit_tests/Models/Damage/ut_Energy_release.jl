# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

#using Test
@testset "get_quad_horizon" begin
    horizon::Float64 = 1.0
    thickness::Float64 = 2.0
    mesh_scaling_sum::Float64 = 3.0
    @test PeriLab.Solver_Manager.Model_Factory.Damage.Critical_Energy.get_quad_horizon(horizon,
                                                                                       3,
                                                                                       thickness,
                                                                                       3.0) ==
          Float64(2 / (pi * horizon^4))
    @test PeriLab.Solver_Manager.Model_Factory.Damage.Critical_Energy.get_quad_horizon(horizon,
                                                                                       2,
                                                                                       thickness,
                                                                                       3.0) ==
          Float64(3 / (4 * horizon^3 * thickness))

    horizon = 5.6
    thickness = 3.0
    @test PeriLab.Solver_Manager.Model_Factory.Damage.Critical_Energy.get_quad_horizon(horizon,
                                                                                       3,
                                                                                       thickness,
                                                                                       3.0) ==
          Float64(2 / (pi * horizon^4))
    @test PeriLab.Solver_Manager.Model_Factory.Damage.Critical_Energy.get_quad_horizon(horizon,
                                                                                       2,
                                                                                       thickness,
                                                                                       3.0) ==
          Float64(3 / (4 * horizon^3 * thickness))
end

@testset "polar_rotation" begin
    CE = PeriLab.Solver_Manager.Model_Factory.Damage.Critical_Energy
    U2 = CE.SMatrix{2,2}(1.02, 0.01, 0.01, 0.97)  # symmetric stretch
    for θ in (0.0, 0.1, 0.2, -1.3)
        R = CE.SMatrix{2,2}(cos(θ), sin(θ), -sin(θ), cos(θ))
        @test CE.polar_rotation(R * U2) ≈ R
    end
    c, s = cos(0.3), sin(0.3)
    R3 = CE.SMatrix{3,3}(c, s, 0, -s, c, 0, 0, 0, 1) *
         CE.SMatrix{3,3}(1, 0, 0, 0, c, s, 0, -s, c)
    U3 = CE.SMatrix{3,3}(1.01, 0.02, 0, 0.02, 0.99, 0, 0, 0, 1.0)
    @test CE.polar_rotation(R3 * U3) ≈ R3
    @test CE.polar_rotation(zero(CE.SMatrix{2,2,Float64})) == one(CE.SMatrix{2,2,Float64})
    @test CE.polar_rotation(zero(CE.SMatrix{3,3,Float64})) == one(CE.SMatrix{3,3,Float64})
    # node_rotation reads the tensor of one node from a node tensor field
    F = zeros(3, 2, 2)
    for (i, θ) in enumerate((0.0, 0.2, -0.4))
        F[i, :, :] = [cos(θ) -sin(θ); sin(θ) cos(θ)] * [1.02 0.01; 0.01 0.97]
    end
    for (i, θ) in enumerate((0.0, 0.2, -0.4))
        R = CE.node_rotation(F, i, Val(2))
        @test atan(R[2, 1], R[1, 1]) ≈ θ atol = 1e-12
    end
    @test CE.node_rotation(nothing, 1, Val(2)) == one(CE.SMatrix{2,2,Float64})
end

# two nodes in the blocks `blocks`, one stretched bond pair (energy 0.05 > all critical values)
function ut_interblock_damage(blocks, only; interblock = true)
    DM = PeriLab.Data_Manager
    ut_stretch_setup((1.1, 1.1))
    DM.get_field("Block_Id") .= blocks
    DM.set_block_id_list(unique(blocks))
    DM.set_inverse_nlist(PeriLab.Helpers.find_inverse_bond_id(DM.get_nlist()))
    DM.create_constant_node_scalar_field("Horizon", Float64) .= 1.0
    DM.set_horizon_mesh_scaling([1.0, 1.0, 1.0])
    DM.create_constant_node_scalar_field("Volume", Float64) .= 1.0
    forces = DM.create_constant_bond_vector_state("Bond Forces", Float64, 2)
    forces[1][1] = DM.SVector(1.0, 0.0)
    forces[2][1] = DM.SVector(-1.0, 0.0)
    raw = Dict{String,Any}("Damage Model" => "Critical Energy", "Critical Value" => 1e-3,
                           "Only Interblock Bonds" => only)
    interblock &&
        (raw["Interblock Damage"] = Dict("Interblock Critical Value 1_2" => 1e-3,
                                         "Interblock Critical Value 2_1" => 1e-3))
    d = ut_typed_damage(raw)
    for b in unique(blocks)
        nodes = findall(==(b), blocks)
        BDAM.init_interface_crit_values(d, b)
        BDAM.Critical_Energy.init_model(nodes, d.model, d, b)
    end
    DM.get_field("Quad Horizon") .= 1.0
    for b in unique(blocks)
        BDAM.Critical_Energy.compute_model(findall(==(b), blocks), d.model, d, b, 0.0, 1.0)
    end
    bd = DM.get_bond_damage("NP1")
    return (bd[1][1], bd[2][1])
end

@testset "Only Interblock Bonds" begin
    # a bond within a block breaks, unless only interblock bonds are evaluated
    @test ut_interblock_damage([1, 1], false) == (0.0, 0.0)
    @test ut_interblock_damage([1, 1], true) == (1.0, 1.0)
    @test !any(PeriLab.Data_Manager.get_field("Interblock Bond Node"))
    # a bond between two blocks breaks either way
    @test ut_interblock_damage([1, 2], false) == (0.0, 0.0)
    @test ut_interblock_damage([1, 2], true) == (0.0, 0.0)
    @test all(PeriLab.Data_Manager.get_field("Interblock Bond Node"))
    @test_throws PeriLab.PeriLabError ut_interblock_damage([1, 2], true; interblock = false)
end
