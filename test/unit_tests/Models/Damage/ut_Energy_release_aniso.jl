# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

const CEA = PeriLab.Solver_Manager.Model_Factory.Damage.Critical_Energy_Aniso
const CEA_DAM = PeriLab.Solver_Manager.Model_Factory.Damage

# Two nodes, one bond pair at the global angle `bond_angle` (degrees), material axes rotated by
# `phi`; the bond is stretched by `stretch` and carries the half bond energy `energy`.
function ut_aniso_setup(raw; bond_angle = 0.0, phi = 0.0, stretch = 0.1, energy = 1.0)
    DM = PeriLab.Data_Manager
    DM.initialize_data()
    DM.set_num_controller(2)
    DM.set_dof(2)
    DM.create_constant_node_scalar_field("Number of Neighbors", Int64) .= 1
    nlist = DM.create_constant_bond_scalar_state("Neighborhoodlist", Int64)
    nlist[1] = [2]
    nlist[2] = [1]
    DM.set_inverse_nlist(PeriLab.Helpers.find_inverse_bond_id(nlist))
    DM.create_constant_node_scalar_field("Block_Id", Int64) .= 1
    DM.create_constant_node_scalar_field("Update", Bool)
    DM.create_constant_node_scalar_field("Horizon", Float64) .= 1.0
    DM.create_constant_node_scalar_field("Volume", Float64) .= 1.0
    DM.create_constant_node_scalar_field("Dissipated Energy", Float64)
    DM.create_bond_scalar_state("Bond Damage", Float64; default_value = 1)
    len = DM.create_constant_bond_scalar_state("Bond Length", Float64)
    _, dlen = DM.create_bond_scalar_state("Deformed Bond Length", Float64)
    for i in 1:2
        len[i] .= 1.0
        dlen[i] .= 1 + stretch
    end
    S = DM.SVector{2,Float64}
    e = S(cosd(bond_angle), sind(bond_angle))
    # w = 0.25 |(f_ij - f_ji) . (y - x)| = 0.25 * 2c * stretch
    c = 2 * energy / stretch
    bg = DM.create_constant_bond_vector_state("Bond Geometry", Float64, 2)
    _, dbg = DM.create_bond_vector_state("Deformed Bond Geometry", Float64, 2)
    forces = DM.create_constant_bond_vector_state("Bond Forces", Float64, 2)
    for (i, sign) in ((1, 1.0), (2, -1.0))
        bg[i][1] = sign * e
        dbg[i][1] = sign * (1 + stretch) * e
        forces[i][1] = sign * c * e
    end
    R = DM.create_constant_node_tensor_field("Rotation Tensor", Float64, 2)
    for iID in 1:2
        R[iID, :, :] = [cosd(phi) -sind(phi); sind(phi) cosd(phi)]
    end
    DM.set_rotation(true)
    d = ut_typed_damage(merge(Dict{String,Any}("Damage Model" => "Critical Energy Anisotropic",
                                               "Critical Value" => 1.0), raw))
    CEA_DAM.init_aniso_crit_values(d.base.anisotropic_damage, 1, 2)
    CEA.init_model([1, 2], d.model, d, 1)
    DM.get_field("Quad Horizon") .= 1.0     # critical bond energy = critical value
    return d
end

function ut_aniso_damage(raw; kwargs...)
    d = ut_aniso_setup(raw; kwargs...)
    CEA.compute_model([1, 2], d.model, d, 1, 0.0, 1.0)
    bd = PeriLab.Data_Manager.get_bond_damage("NP1")
    @test bd[1][1] ≈ bd[2][1]    # both half bonds see the same weights
    return bd[1][1]
end

ut_scale_forces!(s) = foreach(f -> (f .*= s), PeriLab.Data_Manager.get_field("Bond Forces"))

function ut_aniso(criterion; x = 2.0, y = 0.5, extra...)
    Dict{String,Any}("Anisotropic Damage" => Dict{String,
                          Any}("Critical Value X" => x,
                               "Critical Value Y" => y,
                               "Bond Criterion" => criterion,
                               (string(k) => v
                                for (k, v) in extra)...))
end

@testset "anisotropic Axis criterion" begin
    # G_x = 2, G_y = 0.5, w = 1: only the y axis fails, the bond keeps the x share n_x^2
    p = ut_aniso("Axis")
    @test ut_aniso_damage(p; bond_angle = 0.0) == 1.0
    @test ut_aniso_damage(p; bond_angle = 90.0) == 0.0
    @test ut_aniso_damage(p; bond_angle = 45.0) ≈ 0.5
    @test ut_aniso_damage(p; bond_angle = -45.0) ≈ 0.5
    @test ut_aniso_damage(p; bond_angle = 30.0) ≈ 0.75
    # rotated material, phi = 30: the material x axis is the global 30 degree direction
    @test ut_aniso_damage(p; bond_angle = 30.0, phi = 30.0) ≈ 1.0
    @test ut_aniso_damage(p; bond_angle = -30.0, phi = 30.0) ≈ 0.25
    @test ut_aniso_damage(p; bond_angle = 120.0, phi = 30.0) ≈ 0.0 atol=1e-12
    # w above both critical values
    @test ut_aniso_damage(p; bond_angle = 30.0, energy = 3.0) == 0.0
end

@testset "anisotropic Axis irreversibility and dissipated energy" begin
    DM = PeriLab.Data_Manager
    d = ut_aniso_setup(ut_aniso("Axis"); bond_angle = 45.0)
    CEA.compute_model([1, 2], d.model, d, 1, 0.0, 1.0)
    @test DM.get_bond_damage("NP1")[1][1] ≈ 0.5
    @test DM.get_field("Anisotropic Axis Failure")[1][1] == [false, true]
    @test DM.get_field("Update") == [true, true]
    # w (1) * lost share (0.5) * V_i V_j
    @test DM.get_field("Dissipated Energy") ≈ [0.5, 0.5]
    # unloading: the failed axis stays failed, nothing changes
    DM.get_field("Update") .= false
    ut_scale_forces!(0.1)
    CEA.compute_model([1, 2], d.model, d, 1, 0.0, 1.0)
    @test DM.get_bond_damage("NP1")[1][1] ≈ 0.5
    @test DM.get_field("Anisotropic Axis Failure")[1][1] == [false, true]
    @test DM.get_field("Update") == [false, false]
    @test DM.get_field("Dissipated Energy") ≈ [0.5, 0.5]
    # w = 3 > G_x: the x axis fails too; the remaining half is released
    ut_scale_forces!(30.0)
    CEA.compute_model([1, 2], d.model, d, 1, 0.0, 1.0)
    @test DM.get_bond_damage("NP1")[1][1] == 0.0
    @test DM.get_field("Anisotropic Axis Failure")[1][1] == [true, true]
    @test DM.get_field("Dissipated Energy") ≈ [0.5 + 3 * 1.0, 0.5 + 3 * 1.0]
    @test !DM.has_key("Anisotropic Force Filter")
end

@testset "anisotropic Axis Force criterion (dominance rule)" begin
    p = ut_aniso("Axis Force")
    @test ut_aniso_damage(p; bond_angle = 30.0) ≈ 0.75      # w_y = 0.25 < 0.5
    @test ut_aniso_damage(p; bond_angle = 45.0) == 0.0      # w_y = 0.5: dominant
    @test ut_aniso_damage(p; bond_angle = -45.0) == 0.0
    @test ut_aniso_damage(p; bond_angle = 30.0, phi = 30.0) ≈ 1.0
    @test ut_aniso_damage(p; bond_angle = -30.0, phi = 30.0) == 0.0  # w_y = 0.75
    ut_aniso_setup(p)
    @test PeriLab.Data_Manager.has_key("Anisotropic Force Filter")
    ut_aniso_setup(ut_aniso("Axis Force"; var"Force Filter" = false))
    @test !PeriLab.Data_Manager.has_key("Anisotropic Force Filter")
end

@testset "anisotropic Directional criterion" begin
    # 45 degrees: G = (0.5/2 + 0.5/0.5)^-1 = 0.8
    p = ut_aniso("Directional")
    @test ut_aniso_damage(p; bond_angle = 45.0, energy = 0.9) == 0.0
    @test ut_aniso_damage(p; bond_angle = -45.0, energy = 0.9) == 0.0
    @test ut_aniso_damage(p; bond_angle = 45.0, energy = 0.7) == 1.0
    @test ut_aniso_damage(p; bond_angle = 0.0, energy = 1.9) == 1.0
    @test ut_aniso_damage(p; bond_angle = 30.0, phi = 30.0, energy = 1.9) == 1.0
    @test ut_aniso_damage(p; bond_angle = -60.0, phi = 30.0, energy = 1.9) == 0.0
    ut_aniso_damage(p; bond_angle = 45.0, energy = 0.9)
    @test PeriLab.Data_Manager.get_field("Dissipated Energy") ≈ [0.9, 0.9]
end

@testset "anisotropic Axis Stretch criterion" begin
    # critical stretches s_x = 0.2, s_y = 0.05, bond stretch 0.1
    p = ut_aniso("Axis Stretch"; x = 0.2, y = 0.05)
    @test ut_aniso_damage(p; bond_angle = 0.0) == 1.0
    @test ut_aniso_damage(p; bond_angle = 30.0) ≈ 0.75
    @test ut_aniso_damage(p; bond_angle = 45.0) == 0.0
    @test ut_aniso_damage(p; bond_angle = -45.0) == 0.0
    @test ut_aniso_damage(p; bond_angle = 30.0, phi = 30.0) ≈ 1.0
    @test ut_aniso_damage(p; bond_angle = 0.0, phi = 30.0) ≈ 0.75
    @test ut_aniso_damage(p; bond_angle = 0.0, stretch = 0.3) == 0.0
end

@testset "anisotropic Directional Stretch criterion" begin
    # 45 degrees, n = 1: s_c^2 = 0.05^2 + (0.2^2 - 0.05^2) sqrt(0.5), s_c = 0.1704
    p = ut_aniso("Directional Stretch"; x = 0.2, y = 0.05)
    @test ut_aniso_damage(p; bond_angle = 45.0, stretch = 0.18) == 0.0
    @test ut_aniso_damage(p; bond_angle = -45.0, stretch = 0.18) == 0.0
    @test ut_aniso_damage(p; bond_angle = 45.0, stretch = 0.16) == 1.0
    @test ut_aniso_damage(p; bond_angle = 30.0, phi = 30.0, stretch = 0.19) == 1.0
    @test ut_aniso_damage(p; bond_angle = -30.0, phi = 30.0, stretch = 0.19) == 0.0
end

@testset "anisotropic force filter" begin
    DM = PeriLab.Data_Manager
    COR = PeriLab.Solver_Manager.Model_Factory.Material.Correspondence
    ut_aniso_setup(ut_aniso("Axis Force"); phi = 30.0)
    failure = DM.get_field("Anisotropic Axis Failure")
    failure[1][1] = DM.SVector(false, true)
    forces = DM.get_field("Bond Forces")
    forces[1][1] = DM.SVector(1.0, 2.0)
    forces[2][1] = DM.SVector(1.0, 2.0)
    COR.filter_failed_axes!([1, 2], forces, DM.get_bond_damage("NP1"))
    a = DM.SVector(cosd(30), sind(30))      # the intact material x axis
    @test forces[1][1] ≈ (a' * DM.SVector(1.0, 2.0)) * a
    @test forces[2][1] == DM.SVector(1.0, 2.0)
end

@testset "get_quad_horizon anisotropic" begin
    @test CEA.get_quad_horizon(2.0, 2, 3.0) == 3 / (4 * 2.0^3 * 3.0)
    @test CEA.get_quad_horizon(2.0, 3, 3.0) == 2 / (pi * 2.0^4)
end

@testset "anisotropic with Interlayer Bonding aborts" begin
    p = merge(ut_aniso("Axis"), Dict{String,Any}("Interlayer Bonding" => true))
    @test_throws PeriLab.PeriLabError ut_aniso_setup(p)
end

@testset "bond energy shares" begin
    S = PeriLab.Data_Manager.SVector{2,Float64}
    M = CEA.SMatrix{2,2,Float64}
    stress = M([100.0 5.0; 5.0 2.0])
    a, xi, eta = S(0.3, 0.1), S(1.5, 0.5), S(0.02, -0.01)
    # force from the stress only: normal stresses times their part of the displacement
    shares, shear = CEA.bond_energy_shares(stress, a, 0.8 * (stress * a), eta, xi, 0.8)
    @test shares ≈ 0.8 * S(100 * 0.3 * 0.02, 2 * 0.1 * -0.01)
    @test shear ≈ 0.8 * 5.0 * (0.1 * 0.02 + 0.3 * -0.01)
    # zero energy control: its work goes to the axes with the direction cosines squared
    control = S(1.0, 3.0)
    shares2, shear2 = CEA.bond_energy_shares(stress, a, 0.8 * (stress * a) + control, eta,
                                             xi, 0.8)
    @test shares2 - shares ≈ S(1.0 * 0.02 * 0.9, 3.0 * -0.01 * 0.1)
    @test sum(shares2) + shear2 ≈ (0.8 * (stress * a) + control)' * eta
end

# lattice with the uniform displacement gradient `H` and the stress `sigma` (material axes,
# rotated by `phi`) and correspondence forces; returns the bond damage of the middle point
function ut_share_lattice(H, sigma, raw; phi = 0.0, delta = 3.015, n = 7,
                          compression = "full")
    DM = PeriLab.Data_Manager
    DM.initialize_data()
    points = [(i, j) for j in 1:n for i in 1:n]
    DM.set_num_controller(length(points))
    DM.set_dof(2)
    neighbors = [[k
                  for k in eachindex(points)
                  if k != i && hypot((points[k] .- points[i])...) <= delta]
                 for i in eachindex(points)]
    DM.create_constant_node_scalar_field("Number of Neighbors", Int64) .= length.(neighbors)
    nlist = DM.create_constant_bond_scalar_state("Neighborhoodlist", Int64)
    for i in eachindex(points)
        nlist[i] .= neighbors[i]
    end
    DM.set_inverse_nlist(PeriLab.Helpers.find_inverse_bond_id(nlist))
    DM.create_constant_node_scalar_field("Block_Id", Int64) .= 1
    DM.create_constant_node_scalar_field("Update", Bool)
    DM.create_constant_node_scalar_field("Horizon", Float64) .= delta
    DM.create_constant_node_scalar_field("Volume", Float64) .= 1.0
    DM.create_constant_node_scalar_field("Dissipated Energy", Float64)
    DM.create_bond_scalar_state("Bond Damage", Float64; default_value = 1)
    S = DM.SVector{2,Float64}
    Q = [cosd(phi) -sind(phi); sind(phi) cosd(phi)]
    H, sigma = Q * H * Q', Q * sigma * Q'
    R = DM.create_constant_node_tensor_field("Rotation Tensor", Float64, 2)
    F = DM.create_constant_node_tensor_field("Deformation Gradient", Float64, 2)
    Kinv = DM.create_constant_node_tensor_field("Inverse Shape Tensor", Float64, 2)
    _, stress = DM.create_node_tensor_field("Cauchy Stress", Float64, 2)
    omega = DM.create_constant_bond_scalar_state("Influence Function", Float64)
    xi = DM.create_constant_bond_vector_state("Bond Geometry", Float64, 2)
    _, y = DM.create_bond_vector_state("Deformed Bond Geometry", Float64, 2)
    forces = DM.create_constant_bond_vector_state("Bond Forces", Float64, 2)
    middle = (length(points) + 1) ÷ 2
    # the shape tensor of a full neighborhood everywhere, so that both half bonds are equal
    shape = sum(collect(points[k] .- points[middle]) *
                collect(points[k] .- points[middle])'
                for k in neighbors[middle])
    for i in eachindex(points)
        R[i, :, :], F[i, :, :] = Q, [1 0; 0 1] + H
        Kinv[i, :, :], stress[i, :, :] = inv(shape), sigma
        omega[i] .= 1.0
        for (q, k) in enumerate(neighbors[i])
            b = [Float64.(points[k] .- points[i])...]
            xi[i][q], y[i][q] = S(b), S(b + H * b)
            forces[i][q] = S(sigma * inv(shape) * b)
        end
    end
    DM.set_rotation(true)
    d = ut_typed_damage(Dict{String,Any}("Damage Model" => "Critical Energy Anisotropic",
                                         "Critical Value" => 1.0,
                                         "Compression" => compression,
                                         "Anisotropic Damage" =>
                                             merge(Dict{String,Any}("Bond Criterion" => "Energy Shares"),
                                                   raw)))
    CEA.init_inverse_bond_id()
    DM.create_constant_node_scalar_field("Quad Horizon",
                                         Float64) .= CEA.get_quad_horizon(delta,
                                                                          2,
                                                                          1.0)
    CEA._energy_shares!([middle], d.model.compression, true,
                        CEA.share_critical_values(d.base.anisotropic_damage), Val(2))
    bonds = [S(Q' * b) for b in xi[middle]]
    return bonds, collect(DM.get_bond_damage("NP1")[middle]), shape[1, 1], delta
end

@testset "anisotropic Energy Shares criterion" begin
    raw = Dict{String,Any}("Critical Value X" => 20.0, "Critical Value Y" => 0.3,
                           "Critical Value Shear" => 0.8,
                           "Critical Value X Compression" => 5.0)
    E1, E2, G12 = 170e3, 9e3, 5e3
    # strain at which w_x = w_xc: E e^2 xi_x^2 / (2 K) = G q 5/2 (xi_x/delta)^2
    q(delta) = CEA.get_quad_horizon(delta, 2, 1.0)
    limit(G, E, factor, shape, delta) = sqrt(2 * shape * G * q(delta) * factor /
                                             (E * delta^2))
    _, _, shape, delta = ut_share_lattice(zeros(2, 2), zeros(2, 2), raw)
    @testset "phi = $phi" for phi in (0.0, 30.0)
        # stress along the fibres: every bond with an extent along them fails at the same strain
        for (G, sign, mode) in ((20.0, 1, "full"), (5.0, -1, "full"))
            e = sign * limit(G, E1, 5 / 2, shape, delta)
            for (factor, value) in ((0.999, 1.0), (1.001, 0.0))
                b, damage = ut_share_lattice([factor*e 0; 0 0], [E1*factor*e 0; 0 0], raw;
                                             phi, compression = mode)
                @test all(damage[k] == (abs(b[k][1]) > 1e-6 ? value : 1.0)
                          for k in eachindex(b))
            end
        end
        # opening across the fibres: the bonds along the normal of the crack fail first
        e = limit(0.3, E2, 5 / 3, shape, delta)
        b, damage = ut_share_lattice([0 0; 0 1.001e], [0 0; 0 E2*1.001e], raw; phi)
        @test all((damage[k] == 0) == (abs(b[k][1]) < 1e-6) for k in eachindex(b))
        # closed crack: no failure
        _, damage = ut_share_lattice([0 0; 0 -5e], [0 0; 0 -E2*5e], raw; phi)
        @test all(==(1.0), damage)
        # shear with the toughness 0.8; the bonds along the fibres stay
        g = 20 * limit(0.8, G12, 5 / 3, shape, delta)
        b, damage = ut_share_lattice([0 g; 0 0], [0 G12*g; G12*g 0], raw; phi)
        @test all(damage[k] == 1.0 for k in eachindex(b) if abs(b[k][2]) < 1e-6)
        @test any(==(0.0), damage)
    end
    # compression none: shortened fibres do not fail
    e = -3 * limit(20.0, E1, 5 / 2, shape, delta)
    _, damage = ut_share_lattice([e 0; 0 0], [E1*e 0; 0 0], raw; compression = "none")
    @test all(==(1.0), damage)
end

@testset "Energy Shares length scaling keeps the crack energy" begin
    # integral of the bonds crossing a unit area, constant w_c against the scaled ones
    n = 400
    r = ((1:n) .- 0.5) ./ n
    t = (((1:n) .- 0.5) ./ n .- 0.5) .* pi
    crossing(f) = sum(f(x, a) * x^2 * cos(a) for x in r, a in t)
    a, b = CEA.share_length_scaling(Val(2))
    @test crossing((x, w) -> a * (x * cos(w))^2)≈crossing((x, w) -> 1.0) rtol=1e-3
    @test crossing((x, w) -> b * x^2)≈crossing((x, w) -> 1.0) rtol=1e-3
    t3 = ((1:n) .- 0.5) ./ n .* (pi / 2)
    crossing3(f) = sum(f(x, a) * x^3 * cos(a) * sin(a) for x in r, a in t3)
    a, b = CEA.share_length_scaling(Val(3))
    @test crossing3((x, w) -> a * (x * cos(w))^2)≈crossing3((x, w) -> 1.0) rtol=1e-3
    @test crossing3((x, w) -> b * x^2)≈crossing3((x, w) -> 1.0) rtol=1e-3
end

@testset "Energy Shares needs a correspondence material" begin
    p = ut_aniso("Energy Shares")
    @test_throws PeriLab.PeriLabError ut_aniso_setup(p)
end
