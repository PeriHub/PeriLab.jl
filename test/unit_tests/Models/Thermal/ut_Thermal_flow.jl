# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

#using Test

#include("../../../../src/PeriLab.jl")
#using .PeriLab

@test parentmodule(PeriLab.ParameterSpec.lookup_model(:thermal, "Thermal Flow")) ===
      PeriLab.Solver_Manager.Model_Factory.Thermal.Thermal_Flow

@testset "ut_init_model" begin
    TF = PeriLab.Solver_Manager.Model_Factory.Thermal.Thermal_Flow
    flow(raw) = typed_model(:thermal,
                            merge(Dict{String,Any}("Thermal Model" => "Thermal Flow"), raw);
                            name_key = "Thermal Model")
    DM = PeriLab.Data_Manager
    DM.initialize_data()
    DM.set_num_controller(3)
    DM.set_dof(2)
    nn = DM.create_constant_node_scalar_field("Number of Neighbors", Int64)
    nn .= 2
    nlist = DM.create_constant_bond_scalar_state("Neighborhoodlist", Int64)
    nlist[1] = [2, 3]
    nlist[2] = [1, 3]
    nlist[3] = [1, 2]
    bond_length = DM.create_constant_bond_scalar_state("Bond Length", Float64)
    bond_length[1] = [1.0, 2.0]
    bond_length[2] = [1.0, 1.0]
    bond_length[3] = [2.0, 1.0]
    DM.create_constant_node_scalar_field("Horizon", Float64; default_value = 2.5)
    volume = DM.create_constant_node_scalar_field("Volume", Float64)
    volume .= [1.0, 2.0, 3.0]
    for type in ("Bond based", "Correspondence")
        th = flow(Dict("Type" => type, "Thermal Conductivity" => 100))
        TF.init_model(Vector{Int64}(1:3), th.model, th, 1)
        th = flow(Dict("Type" => type))
        @test_logs (:error,
                    "Thermal Conductivity not defined.") @test_throws PeriLab.PeriLabError TF.init_model(Vector{Int64}(1:3),
                                                                                                         th.model,
                                                                                                         th,
                                                                                                         1)
    end
end

@testset "ut_bond_based_heat_flow" begin
    # the precomputed bond weights give the bond-based heat flow of OterkusS2014b
    TF = PeriLab.Solver_Manager.Model_Factory.Thermal.Thermal_Flow
    DM = PeriLab.Data_Manager
    th = typed_model(:thermal,
                     Dict("Thermal Model" => "Thermal Flow",
                          "Thermal Conductivity" => 100);
                     name_key = "Thermal Model")
    TF.init_model(Vector{Int64}(1:3), th.model, th, 1)
    weight = DM.get_field("Thermal Bond Weight")
    kernel = 6 / (pi * 2.5^3)
    @test weight[1] ≈ [100 * kernel * 2 / 1, 100 * kernel * 3 / 2]
    temperature = [1.0, 2.0, 4.0]
    damage = DM.create_constant_bond_scalar_state("Damage Test", Float64;
                                                  default_value = 1)
    damage[1][2] = 0
    heat_flow = zeros(3)
    TF.compute_heat_flow_state_bond_based!(1:3, DM.get_nlist(), weight, damage,
                                           [true, true, false], temperature, heat_flow)
    @test heat_flow[1] ≈ -100 * kernel * 2 * (2 - 1)
    @test heat_flow[2] ≈ -100 * kernel * (1 * (1 - 2) + 3 * (4 - 2))
    @test heat_flow[3] == 0
end

@testset "ut_gradient_operator" begin
    TF = PeriLab.Solver_Manager.Model_Factory.Thermal.Thermal_Flow
    # flat neighbourhood (single printed layer): K⁻¹ = 0, K⁺ gives the in-plane gradient
    Kinv = zeros(2, 3, 3)
    K = zeros(2, 3, 3)
    K[1, 1, 1] = 2.0
    K[1, 2, 2] = 4.0
    G = TF.gradient_operator(Kinv, K, 1, Val(3))
    @test G ≈ [0.5 0 0; 0 0.25 0; 0 0 0]
    @test iszero(TF.gradient_operator(Kinv, K, 2, Val(3)))   # no intact bonds
    Kinv[1, :, :] .= [1.0 0 0; 0 1 0; 0 0 1]
    @test TF.gradient_operator(Kinv, K, 1, Val(3)) == [1.0 0 0; 0 1 0; 0 0 1]
end

@testset "ut_correspondence_diagonal" begin
    # the analytic diagonal ∂Q_i/∂T_i (preconditioner of the implicit thermal step) is the
    # diagonal of the (linear) correspondence heat flow, with and without zero energy control
    TF = PeriLab.Solver_Manager.Model_Factory.Thermal.Thermal_Flow
    S = PeriLab.Data_Manager.SVector{2,Float64}
    coor = [S(x, y) for x in 0:0.5:1.5 for y in 0:0.5:1.0]
    n = length(coor)
    nlist = [[j for j in 1:n if j != i && sum(abs2, coor[j] - coor[i]) < 1.1^2]
             for i in 1:n]
    damage = [[(i + j) % 5 == 0 ? 0.0 : 1.0 for j in nlist[i]] for i in 1:n]
    volume = [0.2 + 0.01i for i in 1:n]
    bonds = [[coor[j] - coor[i] for j in nlist[i]] for i in 1:n]
    K = zeros(n, 2, 2)
    Kinv = zeros(n, 2, 2)
    for i in 1:n
        Ki = sum(d * volume[j] * b * b' for (j, b, d) in zip(nlist[i], bonds[i], damage[i]))
        K[i, :, :] .= Ki
        Kinv[i, :, :] .= inv(Ki)
    end
    lambda = [2.0 0.3; 0.3 1.0]
    nl, bd, bg = bond_field(nlist), bond_field(damage), bond_field(bonds)
    for zec in (false, true)
        flow(T) = (q = zeros(n);
                   TF.compute_heat_flow_state_correspondence!(1:n, 2, nl, lambda, nothing,
                                                              bd, bg, Kinv, K, T, volume,
                                                              q; zero_energy = zec,
                                                              horizon = fill(1.1, n),
                                                              scaling = S(1, 1));
                   q)
        diag = zeros(n)
        TF.correspondence_diagonal!(diag, 1:n, nl,
                                    PeriLab.Data_Manager.SMatrix{2,2,Float64}(lambda),
                                    nothing, bd, bg, Kinv, K, volume, zec, fill(1.1, n),
                                    S(1, 1))
        @test diag ≈ [flow(Float64.(1:n .== i))[i] - flow(zeros(n))[i] for i in 1:n]
    end
end
