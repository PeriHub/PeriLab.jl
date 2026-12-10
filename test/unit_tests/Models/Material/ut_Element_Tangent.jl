# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

using StaticArrays: SMatrix
include("tangent_test_helpers.jl")

const ET = PeriLab.Solver_Manager.Element_Tangent

@testset "ElementTangent" begin
    tangent = ET.ElementTangent(Val(2), Val(1))
    ET.resize_tangent!(tangent, [4, 7])
    @test tangent.neighbors == [4, 7]
    @test length(tangent.bond_stiffness) == 2

    tangent.bond_stiffness[1] = SMatrix{2,2}(1.0, 2.0, 3.0, 4.0)
    tangent.bond_stiffness[2] = SMatrix{2,2}(5.0, 6.0, 7.0, 8.0)
    tangent.force_operator[1] = SMatrix{2,1}(1.0, 0.0)
    tangent.force_operator[2] = SMatrix{2,1}(0.0, 2.0)
    tangent.strain_operator[1] = SMatrix{1,2}(3.0, 1.0)
    tangent.strain_operator[2] = SMatrix{1,2}(0.5, 0.0)
    tangent.point_tangent = SMatrix{1,1}(2.0)

    L = [1.0; 0.0; 0.0; 2.0;;]
    G = [3.0 1.0 0.5 0.0]
    B = [1.0 3.0 0.0 0.0; 2.0 4.0 0.0 0.0; 0.0 0.0 5.0 7.0; 0.0 0.0 6.0 8.0]
    @test tangent_matrix(tangent) ≈ B + L * 2.0 * G

    @test !ET.has_tangent(Float64)
    @test ET.coupling_size(Float64) == 0
end
