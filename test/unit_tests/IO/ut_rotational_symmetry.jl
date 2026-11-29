# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

using DataFrames
using LinearAlgebra
using StaticArrays

const RSY = PeriLab.IO.Rotational_Symmetry

@testset "ut_rotation_matrix" begin
    c, s = cos(0.3), sin(0.3)
    @test RSY.rotation_matrix("z", 0.3) ≈ [c -s 0; s c 0; 0 0 1]
    @test RSY.rotation_matrix("x", 0.3) ≈ [1 0 0; 0 c -s; 0 s c]
    @test RSY.rotation_matrix("y", 0.3) ≈ [c 0 s; 0 1 0; -s 0 c]
end

@testset "ut_add_rotational_ghosts" begin
    dtheta = 2pi / 360 # 1°: arc 0.35 at r = 20
    phi = dtheta / 2
    rows = [(r * cos(phi) + 1.0, r * sin(phi) + 2.0, z) for r in (20.0, 21.0, 22.0)
            for z in (0.0, 1.0)]
    mesh = DataFrame(x = first.(rows), y = getindex.(rows, 2), z = last.(rows),
                     block_id = ones(Int64, 6), volume = fill(0.5, 6),
                     Angles_z = fill(90 + rad2deg(phi), 6))
    rs = (axis = "z", axis_origin_x = 1.0, axis_origin_y = 2.0, axis_origin_z = 0.0,
          sector_angle = dtheta)
    horizon = 1.0
    full, partner, k = RSY.add_rotational_ghosts(mesh, rs, horizon)
    nslice = 6
    @test nrow(full) == nslice + length(partner) == nslice + length(k)
    @test full[1:nslice, :] == mesh
    o = [1.0, 2.0, 0.0]
    for g in eachindex(partner)
        row = nslice + g
        R = RSY.rotation_matrix("z", k[g] * dtheta)
        xp = [mesh.x[partner[g]], mesh.y[partner[g]], mesh.z[partner[g]]]
        @test [full.x[row], full.y[row], full.z[row]] ≈ R * (xp - o) + o
        @test full.Angles_z[row] ≈ mesh.Angles_z[partner[g]] + rad2deg(k[g] * dtheta)
        @test full.volume[row] == mesh.volume[partner[g]]
        @test full.block_id[row] == mesh.block_id[partner[g]]
        # within one horizon of the cut face it lies beyond
        r = hypot(full.x[row] - 1.0, full.y[row] - 2.0)
        ang = atan(full.y[row] - 2.0, full.x[row] - 1.0)
        d = k[g] > 0 ? r * sin(ang - dtheta) : r * sin(-ang)
        @test 0 < d <= horizon + 1e-12
    end
    # every image within one horizon is there: the nodes sit at Δθ/2, image k lies
    # r sin((k - 1/2) Δθ) beyond the cut face: k = 3 gives 0.87 (r = 20) … 0.96 (r = 22),
    # k = 4 gives ≥ 1.22 > horizon
    for kk in (1, 2, 3)
        @test count(==(kk), k) == nslice && count(==(-kk), k) == nslice
    end
    @test maximum(abs, k) == 3
    # nodes outside the slice
    bad = copy(mesh)
    bad.y[1] = 2.0 - 1.0
    @test_throws Exception RSY.add_rotational_ghosts(bad, rs, horizon)
end

@testset "ut_rotational_distribution" begin
    distribution, ptc, ntype = RSY.rotational_distribution(6, 4)
    @test distribution == [collect(1:10)]
    @test ptc == ones(Int64, 10)
    @test ntype["controllers"] == [6]
    @test ntype["responder"] == [4]
end

@testset "ut_rotational_ghost_map" begin
    PeriLab.Data_Manager.initialize_data()
    @test !PeriLab.Data_Manager.has_rotational_symmetry()
    R = Dict(1 => SMatrix{3,3}(RSY.rotation_matrix("z", 0.1)),
             -1 => SMatrix{3,3}(RSY.rotation_matrix("z", -0.1)))
    PeriLab.Data_Manager.set_rotational_ghosts([2, 1], [1, -1], R, SVector(0.0, 0.0, 0.0))
    @test PeriLab.Data_Manager.has_rotational_symmetry()
    map = PeriLab.Data_Manager.rotational_ghosts()
    @test map.partner == [2, 1] && map.k == [1, -1]
    @test map.R[1] ≈ RSY.rotation_matrix("z", 0.1)
    PeriLab.Data_Manager.initialize_data()
    @test !PeriLab.Data_Manager.has_rotational_symmetry()
end

@testset "ut_rotational_transfer" begin
    # 2 slice nodes, 2 ghosts: ghost 3 = image k = 1 of node 2, ghost 4 = image k = -1 of 1
    partner, k = [2, 1], [1, -1]
    R = Dict(kk => SMatrix{3,3}(RSY.rotation_matrix("z", kk * 0.2)) for kk in (1, -1))
    o = SVector(1.0, 2.0, 0.0)
    vec3 = [1.0 2.0 3.0; 4.0 5.0 6.0; 9.0 9.0 9.0; 9.0 9.0 9.0]
    RSY.upload!(vec3, partner, k, R, o, :vector)
    @test vec3[3, :] ≈ R[1] * [4.0, 5.0, 6.0]
    @test vec3[4, :] ≈ R[-1] * [1.0, 2.0, 3.0]
    @test vec3[1:2, :] == [1.0 2.0 3.0; 4.0 5.0 6.0]
    pts = [1.0 2.0 3.0; 4.0 5.0 6.0; 0.0 0.0 0.0; 0.0 0.0 0.0]
    RSY.upload!(pts, partner, k, R, o, :point)
    @test pts[3, :] ≈ R[1] * ([4.0, 5.0, 6.0] - o) + o
    sc = [1.5, 2.5, 0.0, 0.0]
    RSY.upload!(sc, partner, k, R, o, :scalar)
    @test sc == [1.5, 2.5, 2.5, 1.5]
    b = [true, false, false, true]
    RSY.upload!(b, partner, k, R, o, :scalar)
    @test b == [true, false, false, true]
    # download: the ghost value rotated back is added to its partner, the ghost reset
    f = [0.0 0.0 0.0; 1.0 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 2.0]
    RSY.download!(f, partner, k, R, :vector)
    @test f[2, :] ≈ [1.0, 0.0, 0.0] + R[1]' * [0.0, 1.0, 0.0]
    @test f[1, :] ≈ R[-1]' * [0.0, 0.0, 2.0]
    @test all(iszero, f[3:4, :])
    q = [1.0, 2.0, 3.0, 4.0]
    RSY.download!(q, partner, k, R, :scalar)
    @test q == [5.0, 5.0, 0.0, 0.0]
end

@testset "ut_fold_matrix" begin
    using SparseArrays, Random
    # 2 slice nodes, 1 ghost (image k = 1 of node 2); block style dof index (d-1) N + node
    ns, N, dof = 2, 3, 3
    R = Dict(1 => SMatrix{3,3}(RSY.rotation_matrix("z", 0.3)))
    Random.seed!(3)
    A = randn(N * dof, N * dof)
    K = sparse(A + A')
    G = zeros(N * dof, ns * dof)
    for d in 1:dof, i in 1:ns
        G[(d - 1) * N + i, (d - 1) * ns + i] = 1.0
    end
    for d in 1:dof, e in 1:dof
        G[(d - 1) * N + 3, (e - 1) * ns + 2] = R[1][d, e]
    end
    Kf = RSY.fold_matrix(K, ns, [2], [1], R, dof)
    @test size(Kf) == (ns * dof, ns * dof)
    @test Matrix(Kf) ≈ G' * Matrix(K) * G
    @test Matrix(Kf) ≈ Matrix(Kf)'
    # no ghosts: unchanged
    @test RSY.fold_matrix(K, N, Int64[], Int64[], R, dof) == K
end
