# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

using StaticArrays
using LinearAlgebra

# A star of node 1 with its neighbours (and bonds back to 1). The state of a step: the
# displacement u_n and the stress σ_n; the update sets ε* and the zero energy reference
# r* so that the next step has, at an unchanged displacement, the stress
# σ = C (ε(u) - ε_th(T) - ε*) and the bond force -ω Z (r - r*).
function star(D)
    coor = D == 2 ? [0.0 0.0; 1.0 0.0; 0.0 1.0; -1.0 0.2; 0.3 -1.0] :
           [0.0 0.0 0.0; 1.0 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 1.0; -1.0 0.2 0.1;
            0.3 -1.0 0.2; 0.1 0.2 -1.0]
    n = size(coor, 1)
    nlist = [[collect(2:n)]; [[1] for _ in 2:n]]
    xi = [[SVector{D}(coor[j, :] - coor[i, :]) for j in nlist[i]] for i in 1:n]
    omega = [ones(length(nl)) for nl in nlist]
    damage = [ones(length(nl)) for nl in nlist]
    volume = collect(range(0.6, 1.4; length = n))
    Kinv = zeros(n, D, D)
    for i in 1:n
        K = sum(omega[i][k] * volume[j] * xi[i][k] * xi[i][k]'
                for (k, j) in enumerate(nlist[i]))
        Kinv[i, :, :] = pinv(K)
    end
    return (; n, nlist, xi, omega, damage, volume, Kinv)
end

function isotropic_voigt(E, nu, D)
    if D == 2 # plane strain
        return E / ((1 + nu) * (1 - 2nu)) * [1-nu nu 0; nu 1-nu 0; 0 0 (1 - 2nu)/2]
    end
    l, G = E * nu / ((1 + nu) * (1 - 2nu)), E / (2 + 2nu)
    C = zeros(6, 6)
    C[1:3, 1:3] .= l
    for i in 1:3
        C[i, i] += 2G
        C[i + 3, i + 3] = G
    end
    return C
end

@testset "ut_update_mechanical_state" begin
    STM = PeriLab.Solver_Manager.Static_Thermomechanics
    alpha, T_ref, T_s = 1e-4, 20.0, 80.0
    for D in (2, 3)
        s = star(D)
        nv = D == 2 ? 3 : 6
        mapping = PeriLab.Solver_Manager.Helpers.get_mapping(D)
        voigt(e) = [m <= D ? e[mapping[m, 1], mapping[m, 2]] :
                    2e[mapping[m, 1], mapping[m, 2]] for m in 1:nv]
        tens(v) = (t = zeros(D, D);
                   for m in 1:nv
                       a, b = mapping[m, 1], mapping[m, 2]
                       t[a, b] = t[b, a] = v[m]
                   end;
                   t)
        C0 = isotropic_voigt(1000.0, 0.3, D)
        alpha_mat = SMatrix{D,D}(alpha * I(D))
        eth(T) = alpha * (T - T_ref) * I(D)
        u = 1e-3 .* [0.0 0.0 0.0; 1.0 0.2 -0.3; -0.3 0.5 0.1; 0.2 -0.1 0.4; 0.4 0.3 -0.2;
             -0.2 0.1 0.3; 0.3 -0.4 0.2][1:(s.n), 1:D]
        grad(ui) = sum(s.omega[1][k] * s.volume[j] * (u[j, :] - ui) *
                       (s.Kinv[1, :, :] * s.xi[1][k])' for (k, j) in enumerate(s.nlist[1]))
        eps_of(ui) = (H = grad(ui); (H + H') / 2)
        resid(ui) = (H = grad(ui);
                     [H * s.xi[1][k] - (u[j, :] - ui) for (k, j) in enumerate(s.nlist[1])])
        sigma_n = tens([10.0, -4.0, 3.0, 2.0, -1.0, 5.0][1:nv])
        Z_old = zeros(s.n, D, D)
        Z_new = zeros(s.n, D, D)
        Z_old[1, :, :] = 100 * I(D) + fill(5.0, D, D)
        Z_new[1, :, :] = 10 * Z_old[1, :, :] + 2 * I(D)
        ref_old = [[SVector{D}(1e-5 * k .* ones(D)) for k in eachindex(nl)]
                   for nl in s.nlist]
        zforce(Z, ui, ref) = [-Z[1, :, :] * (r - ref[1][k])
                              for (k, r) in enumerate(resid(ui))]

        # one update of node 1; returns the next stress at u_n and the zero energy forces
        function step(; T, T_mech, C = C0, a = 1.0, remelt = T_s, ui = u[1, :],
                      damage_N = s.damage)
            eps_star = zeros(s.n, D, D)
            eps_star[1, :, :] .= 1e-4
            ref = deepcopy(ref_old)
            stress_N = zeros(s.n, D, D)
            stress_N[1, :, :] = sigma_n
            hooke = zeros(s.n, nv, nv)
            hooke[1, :, :] = C
            T_mech_field = fill(30.0, s.n)
            T_mech_field[1] = T_mech
            STM.update_mechanical_state!(eps_star, ref, [1], u, s.nlist, s.xi, s.omega,
                                         s.damage, damage_N, s.volume, s.Kinv, stress_N,
                                         hooke,
                                         Z_old, Z_new, fill(a, s.n), fill(T, s.n),
                                         T_mech_field, alpha_mat, T_ref, remelt)
            @test T_mech_field[1] == T
            sigma = tens(C * voigt(eps_of(ui) - eth(T) - eps_star[1, :, :]))
            return sigma, zforce(Z_new, ui, ref)
        end

        @testset "$(D)D solid keeps stress and zero energy force when the moduli change" begin
            sigma, f = step(; T = 50.0, T_mech = 50.0, C = 3C0)
            @test sigma ≈ sigma_n rtol = 1e-12
            @test f ≈ zforce(Z_old, u[1, :], ref_old) rtol = 1e-12
        end
        @testset "$(D)D a new neighbour does not change the carried zero energy forces" begin
            damage_N = deepcopy(s.damage)
            damage_N[1][1] = 0.0 # bond 1 printed in this step
            # the forces of the last state: old bonds, old shape tensor
            old = 2:(s.n - 1)
            K = sum(s.omega[1][k] * s.volume[s.nlist[1][k]] * s.xi[1][k] * s.xi[1][k]'
                    for k in old)
            Hold = sum(s.omega[1][k] * s.volume[s.nlist[1][k]] *
                       (u[s.nlist[1][k], :] - u[1, :]) * (inv(K) * s.xi[1][k])'
                       for k in old)
            f_old = [-Z_old[1, :, :] *
                     (Hold * s.xi[1][k] - (u[s.nlist[1][k], :] - u[1, :]) - ref_old[1][k])
                     for k in old]
            _, f = step(; T = 50.0, T_mech = 50.0, C = 3C0, damage_N = damage_N)
            @test f[old] ≈ f_old rtol = 1e-12
            @test norm(f[1]) < 1e-12
        end
        @testset "$(D)D singular zero energy stiffness (planar family): no NaN" begin
            Zn = copy(Z_new)
            Z_new .= 0.0 # K⁻¹ = 0 of a singular shape tensor gives Z = 0
            sigma, f = step(; T = 50.0, T_mech = 50.0)
            Z_new .= Zn
            @test all(isfinite, sigma)
            @test all(x -> all(isfinite, x), f)
            @test maximum(norm, f) == 0.0
        end
        @testset "$(D)D the thermal increment of the step loads the node" begin
            sigma, _ = step(; T = 40.0, T_mech = 50.0)
            @test sigma ≈ sigma_n + tens(C0 * voigt(alpha * 10.0 * I(D))) rtol = 1e-12
        end
        @testset "$(D)D liquid without viscosity carries its stress (no reset every step)" begin
            sigma, _ = step(; T = 100.0, T_mech = 90.0)
            @test sigma ≈ sigma_n - tens(C0 * voigt(eth(100.0) - eth(90.0))) rtol = 1e-12
        end
        @testset "$(D)D solid melting again is reset" begin
            sigma, f = step(; T = 90.0, T_mech = 70.0)
            @test maximum(abs, sigma) < 1e-10
            @test maximum(norm, f) < 1e-12
        end
        @testset "$(D)D viscous mode: no remelt reset, the viscosity relaxes" begin
            sigma, _ = step(; T = 90.0, T_mech = 70.0, remelt = nothing)
            @test sigma ≈ sigma_n - tens(C0 * voigt(eth(90.0) - eth(70.0))) rtol = 1e-12
        end
        @testset "$(D)D fresh node: stress-free in the deposited shape" begin
            # at its own (nominal) position, the neighbours where they are
            sigma, f = step(; T = 200.0, T_mech = NaN)
            @test maximum(abs, sigma) < 1e-10
            @test maximum(norm, f) < 1e-12
        end
        @testset "$(D)D relaxation a = 0.5 halves stress and zero energy force" begin
            sigma, f = step(; T = 50.0, T_mech = 50.0, a = 0.5)
            @test sigma ≈ 0.5 * sigma_n rtol = 1e-12
            @test f ≈ [0.5 * x for x in zforce(Z_old, u[1, :], ref_old)] rtol = 1e-12
        end
    end
end

@testset "ut_viscous_melt" begin
    STM = PeriLab.Solver_Manager.Static_Thermomechanics
    # WLF above T_s with the melt floor, elastic below
    @test STM.wlf_viscosity(70.0, 80.0, 1e6, 17.44, 51.6, 1e-3) == Inf
    @test STM.wlf_viscosity(80.0, 80.0, 1e6, 17.44, 51.6, 1e-3) ≈ 1e6
    @test STM.wlf_viscosity(100.0, 80.0, 1e6, 17.44, 51.6, 1e-3) ≈
          1e6 * 10^(-17.44 * 20 / (51.6 + 20))
    @test STM.wlf_viscosity(235.0, 80.0, 1e6, 17.44, 51.6, 1e-3) == 1e-3
    # exact Maxwell step: relaxation factor a and modulus factor g
    @test STM.maxwell_step(Inf, 2.0) == (1.0, 1.0)
    @test STM.maxwell_step(4.0, 0.0) == (1.0, 1.0) # initial state: elastic
    a, g = STM.maxwell_step(4.0, 2.0)
    @test a ≈ exp(-0.5)
    @test g ≈ (1 - exp(-0.5)) * 4.0 / 2.0
    a, g = STM.maxwell_step(1e-12, 2.0) # melt: viscous, σ = η ε̇
    @test a == 0.0
    @test g ≈ 1e-12 / 2.0 rtol = 1e-9
    # WLF through Tg (η_s) and the melt point (T_m, η_m): C2 from both
    C2 = STM.wlf_c2(80.0, 1e6, 17.44, 235.0, 1e-3)
    @test STM.wlf_viscosity(235.0, 80.0, 1e6, 17.44, C2, 1e-3) ≈ 1e-3
    @test C2 ≈ 155 * (17.44 / 9 - 1)
end
