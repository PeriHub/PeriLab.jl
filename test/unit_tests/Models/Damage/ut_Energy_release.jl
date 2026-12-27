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

@testset "Bond Energy: path" begin
    CE = PeriLab.Solver_Manager.Model_Factory.Damage.Critical_Energy
    V, M = CE.SVector{2,Float64}, CE.SMatrix{2,2,Float64}
    I2 = one(M)
    new_path() = (work = ([[0.0]], [[0.0]]), force = ([[zero(V)]], [[zero(V)]]),
                  deformation = ([[zero(V)]], [[zero(V)]]))
    commit!(p) = foreach(x -> x[1][1][1] = x[2][1][1], values(p))
    work!(p, f, u; R = I2, skipped = false,
          shear = false) = CE.bond_path_work!(p, 1, 1, R, V(f), V(u), V(1, 0), skipped,
                                              shear)
    # proportional loading: equal to the end point value for any number of steps
    for n in (1, 7)
        p = new_path()
        for i in 1:n
            work!(p, [2.0, 0.6] * i / n, [0.1, 0.05] * i / n)
            commit!(p)
        end
        @test p.work[2][1][1] ≈ 0.25 * (2.0 * 0.1 + 0.6 * 0.05)
    end
    # constant force after yielding: elastic triangle + rectangle
    p = new_path()
    work!(p, [1.0, 0.0], [0.1, 0.0])
    commit!(p)
    @test work!(p, [1.0, 0.0], [0.5, 0.0]) ≈ 0.5 * (0.05 + 0.4)
    # repeated evaluations of a step (static solver) do not add up
    @test work!(p, [1.0, 0.0], [0.5, 0.0]) ≈ 0.5 * (0.05 + 0.4)
    commit!(p)
    # rigid rotation of the loaded bond does no work
    R = M(cos(0.4), sin(0.4), -sin(0.4), cos(0.4))
    @test work!(p, R * V(1.0, 0.0), R * V(0.5, 0.0); R = R) ≈ 0.5 * (0.05 + 0.4)
    # compression: skipped bonds do no work, shear counts the part normal to the bond
    p = new_path()
    @test work!(p, [-1.0, 0.0], [-0.1, 0.0]; skipped = true) == 0.0
    commit!(p)
    @test work!(p, [0.0, 0.0], [0.0, 0.0]; skipped = true) == 0.0
    @test work!(new_path(), [-1.0, 0.4], [-0.1, 0.1]; shear = true) ≈ 0.25 * 0.4 * 0.1
end
