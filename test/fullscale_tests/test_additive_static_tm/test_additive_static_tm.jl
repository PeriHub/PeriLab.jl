# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

# Thermo-mechanics with the linear static matrix solver, checked against closed-form
# results (not against reference files).
using Exodus

folder_name = basename(@__FILE__)[1:(end - 3)]

"Coordinates and nodal variables (name => values) of frame `step` (last by default)."
function frame(file; step = nothing)
    e = ExodusDatabase(file, "r")
    X = read_coordinates(e)
    n = something(step, read_number_of_time_steps(e))
    vars = Dict(name => read_values(e, NodalVariable, n, 1, name)
                for name in read_names(e, NodalVariable))
    close(e)
    return X, vars
end
stress_components(vars) = [v for (k, v) in vars if startswith(k, "Cauchy Stress")]

cd("fullscale_tests/" * folder_name) do
    @testset "free cooling" begin
        PeriLab.run("free_cooling.yaml"; silent = true)
        X, v = frame("free_cooling.e")
        shrink = 1e-4 * (20 - 100)
        @test v["Displacementsx"] ≈ shrink .* X[1, :] rtol=1e-6 atol=1e-12
        @test v["Displacementsy"] ≈ shrink .* X[2, :] rtol=1e-6 atol=1e-12
        @test maximum(maximum(abs, s) for s in stress_components(v)) < 1e-9 * 1000
        rm("free_cooling.e"; force = true)
    end
    @testset "gravity with E(T)" begin
        tip = Dict{Int,Float64}()
        for T in (20, 80)
            PeriLab.run("gravity_$T.yaml"; silent = true)
            X, v = frame("gravity_$T.e")
            tip[T] = sum(v["Displacementsy"][X[1, :] .> 39.4]) / 8
            rm("gravity_$T.e"; force = true)
        end
        @test tip[80] / tip[20] ≈ 3000 / 300 rtol=1e-6
        # Euler-Bernoulli: q L^4 / (8 E I), q = 4e-3, L = 38.75 (clamp edge at x = 1.25),
        # h = 4 (I = h^3 / 12); PD clamp, surface effects and shear within 15 %
        @test -tip[20] ≈ 4e-3 * 38.75^4 / (8 * 3000 * 4^3 / 12) rtol=0.15
    end
    @testset "thermal substeps" begin
        # the fine runs write every step: compare every coarse frame with the fine frame
        # of the same time
        for (fine, coarse) in (("substeps_fine", "substeps_coarse"),
            ("substeps_bc_fine", "substeps_bc"))
            PeriLab.run("$fine.yaml"; silent = true)
            PeriLab.run("$coarse.yaml"; silent = true)
            ef = ExodusDatabase("$fine.e", "r")
            ec = ExodusDatabase("$coarse.e", "r")
            tf, tc = read_times(ef), read_times(ec)
            compared = 0
            for (i, t) in enumerate(tc)
                t > 0 || continue # the frames before the first step
                j = findfirst(x -> isapprox(x, t; atol = 1e-9), tf)
                @test j !== nothing
                j === nothing && continue
                for name in ("Temperature", "Displacementsx", "Displacementsy")
                    @test read_values(ec, NodalVariable, i, 1, name) ≈
                          read_values(ef, NodalVariable, j, 1, name) rtol=1e-12 atol=1e-14
                end
                compared += 1
            end
            @test compared >= 3
            @test maximum(read_values(ef, NodalVariable, length(tf), 1, "Temperature")) > 20
            close(ef)
            close(ec)
            rm("$fine.e"; force = true)
            rm("$coarse.e"; force = true)
        end
    end
    @testset "bilayer" begin
        PeriLab.run("bilayer.yaml"; silent = true)
        X, v = frame("bilayer.e")
        # curvature from a parabola through one row, away from the ends
        row = findall((abs.(X[2, :] .- 2.5) .< 1e-6) .& (10 .< X[1, :] .< 50))
        x, uy = X[1, row], v["Displacementsy"][row]
        A = [x .^ 2 x ones(length(x))]
        kappa = 2 * abs((A \ uy)[1])
        # Timoshenko, equal E and thickness: 1.5 Δε / h, Δε = α (T_s - 20), h = 6
        @test kappa ≈ 1.5 * 1e-4 * (100 - 20) / 6 rtol=0.1
        rm("bilayer.e"; force = true)
    end
    @testset "modulus change at constant strain" begin
        PeriLab.run("modulus_change.yaml"; silent = true)
        e = ExodusDatabase("modulus_change.e", "r")
        X = read_coordinates(e)
        mid = findfirst((abs.(X[1, :] .- 10) .< 1e-6) .& (abs.(X[2, :] .- 1) .< 1e-6))
        s = [read_values(e, NodalVariable, i, 1, "Cauchy Stressxx")[mid]
             for i in 2:read_number_of_time_steps(e)]
        close(e)
        @test s[1] ≈ 300 * 1e-2 / 19 rtol=0.05 # stretched at 80 °C, E = 300
        @test s[end] ≈ s[1] rtol=1e-6 # cooled to 20 °C (E = 3000): unchanged
        rm("modulus_change.e"; force = true)
    end
    @testset "viscous melt: stress relaxation" begin
        G, C11, e = 1000 / 2.6, 1000 * 0.7 / (1.3 * 0.4), 1e-3
        tau = 1.0 / G
        sxx = Dict()
        times = Dict()
        for n in (4, 16)
            PeriLab.run("relaxation_$n.yaml"; silent = true)
            ex = ExodusDatabase("relaxation_$n.e", "r")
            t = read_times(ex)
            times[n] = t
            sxx[n] = [read_values(ex, NodalVariable, i, 1, "Cauchy Stressxx")[60]
                      for i in eachindex(t)]
            for i in 2:length(t)
                @test sxx[n][i] ≈ C11 * e * exp(-t[i] / tau) rtol = 1e-6
            end
            close(ex)
            rm("relaxation_$n.e"; force = true)
        end
        for (i, ti) in enumerate(times[4]), (j, tj) in enumerate(times[16])
            abs(ti - tj) < 1e-12 && ti > 0 && @test sxx[4][i] ≈ sxx[16][j] rtol = 1e-6
        end
    end
    @testset "viscous melt: creep" begin
        uend = Dict()
        for n in (4, 16)
            PeriLab.run("creep_$n.yaml"; silent = true)
            ex = ExodusDatabase("creep_$n.e", "r")
            X = read_coordinates(ex)
            t = read_times(ex)
            node(x) = findfirst((abs.(X[1, :] .- x) .< 1e-6) .&
                                (abs.(X[2, :] .- 1.5) .< 1e-6) .&
                                (abs.(X[3, :] .- 1.5) .< 1e-6))
            strain(i) = (u = read_values(ex, NodalVariable, i, 1, "Displacementsx");
                         (u[node(8.5)] - u[node(3.5)]) / 5)
            rate = (strain(length(t)) - strain(length(t) - 1)) / (t[end] - t[end - 1])
            # σ/(2 (1 + ν) η); the thin bar (3 x 3 nodes) is 2 % too stiff (elastic: 0.98 σ/E)
            @test rate ≈ 1e-3 / 2.6 rtol = 0.05
            uend[n] = strain(findfirst(ti -> abs(ti - 4.0) < 1e-9, t)) # at t = 4
            close(ex)
            rm("creep_$n.e"; force = true)
        end
        @test uend[4] ≈ uend[16] rtol = 5e-3 # the per-step reset gave a factor 2
    end
    @testset "elastic bed" begin
        open("block_6.txt", "w") do f
            println(f, "header: x y z block_id volume")
            for x in 0.5:1.0:5.5, y in 0.5:1.0:5.5, z in 0.5:1.0:5.5
                println(f, x, " ", y, " ", z, " 1 1.0")
            end
        end
        spring(c, k) = "    bed_$c:\n      Variable: Displacements\n      Node Set: bed\n" *
                       "      Coordinate: $c\n      Type: Elastic\n      Value: $k\n"
        clamp(c) = "    bed_$c:\n      Variable: Displacements\n      Node Set: bed\n" *
                   "      Coordinate: $c\n      Type: Dirichlet\n      Value: 0.0\n"
        function run_bed(name, bed; traction = false)
            deck = replace(read("elastic_bed.yaml", String), "BED\n" => bed, "NAME" => name,
                           "OUTEXTRA\n" =>
                               traction ?
                               "        Elastic Support Traction: true\n" : "")
            write(name * "_run.yaml", deck)
            PeriLab.run(name * "_run.yaml"; silent = true)
            e = ExodusDatabase(name * ".e", "r")
            X = read_coordinates(e)
            n = read_number_of_time_steps(e)
            uz = read_values(e, NodalVariable, n, 1, "Displacementsz")
            tz = traction ?
                 read_values(e, NodalVariable, n, 1, "Elastic Support Tractionz") :
                 nothing
            close(e)
            return X, uz, tz
        end
        k = 100.0
        X, uz, tz = run_bed("bed_elastic",
                            spring("x", 10.0) * spring("y", 10.0) *
                            spring("z", k); traction = true)
        bottom = X[3, :] .< 1.0
        # the springs carry the weight: Σ k A u = ρ g V, A = 1 per bottom node
        @test sum(uz[bottom]) / count(bottom) ≈ -6.0 / k rtol = 1e-8
        @test sum(tz[bottom]) ≈ -216.0 rtol = 1e-8 # traction k u, area 1: the weight
        @test all(iszero, tz[.!bottom])
        # a very stiff bed is the clamped bottom row
        _, uz_stiff, _ = run_bed("bed_stiff",
                                 spring("x", 1e9) * spring("y", 1e9) *
                                 spring("z", 1e9))
        _, uz_clamp, _ = run_bed("bed_clamped", clamp("x") * clamp("y") * clamp("z"))
        top = X[3, :] .> 5.0
        @test uz_stiff[top] ≈ uz_clamp[top] rtol = 1e-4
        for f in readdir()
            (startswith(f, "bed_") || f == "block_6.txt") && rm(f)
        end
    end
    @testset "activation on a shrunk substrate" begin
        PeriLab.run("activation.yaml"; silent = true)
        e = ExodusDatabase("activation.e", "r")
        X = read_coordinates(e)
        top = X[2, :] .> 2.5
        scale = 1000 * 1e-4 * 80 # E α ΔT of the substrate shrinkage
        frames = 0
        for i in 2:read_number_of_time_steps(e)
            active = read_values(e, NodalVariable, i, 1, "Active") .> 0
            any(active .& top) || continue
            frames += 1
            s = [read_values(e, NodalVariable, i, 1, "Cauchy Stress$c")
                 for c in ("xx", "yy", "xy")]
            new_max = maximum(maximum(abs, si[top]) for si in s)
            sub_max = maximum(maximum(abs, si[.!top]) for si in s)
            # the step of the activation: soft liquid row, one step lag; later: stress-free
            limit = frames == 1 ? 1e-3 : 1e-9
            @test new_max < limit * scale
            @test sub_max < limit * scale
        end
        close(e)
        @test frames >= 3
        rm("activation.e"; force = true)
    end
end

# smoke run of the wall example up to just after the print (no reference)
cd(joinpath(@__DIR__, "..", "..", "..", "examples", "additive_thermomechanics")) do
    @testset "wall example (smoke)" begin
        deck = replace(read("wall.yaml", String),
                       "Final Time: 640.0" => "Final Time: 45.0",
                       "Number of Steps: 128" => "Number of Steps: 9",
                       "Number of Output Steps: 64" => "Number of Output Steps: 9",
                       "Output Filename: wall" => "Output Filename: wall_smoke")
        write("wall_smoke.yaml", deck)
        try
            PeriLab.run("wall_smoke.yaml"; silent = true)
            e = ExodusDatabase("wall_smoke.e", "r")
            X = read_coordinates(e)
            n = read_number_of_time_steps(e)
            r(v) = read_values(e, NodalVariable, n, 1, v)
            for v in ("Displacementsx", "Displacementsy", "Displacementsz",
                "Cauchy Stressxx", "Cauchy Stresszz", "Temperature")
                @test all(isfinite, r(v))
            end
            @test all(r("Active") .> 0)
            mid = findfirst((abs.(X[1, :] .- 41) .< 1e-6) .& (abs.(X[2, :]) .< 1e-6) .&
                            (abs.(X[3, :] .- 19) .< 1e-6))
            @test r("Displacementsz")[mid] < 0
            close(e)
        finally
            rm("wall_smoke.yaml"; force = true)
            rm("wall_smoke.e"; force = true)
            foreach(f -> startswith(f, "wall_smoke") && rm(f), readdir())
        end
    end
end
