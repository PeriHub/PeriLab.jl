# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

# Thermal Flow combinations that used to give wrong results without a message:
# Horizon Mesh Scaling with the bond-based kernel, the thermal critical time step,
# missing pre-calculations, NaN in the results; plus the run summary and log location.
# Box 6 x 6 x 12 nodes (dx = 0.2), Gaussian temperature pulse in z, lambda = rho = cp = 1.

folder_name = basename(@__FILE__)[1:(end - 3)]
cd("fullscale_tests/" * folder_name) do
    open("box_mesh.txt", "w") do io
        println(io, "header: x y z block_id volume")
        for i in 0:5, j in 0:5, k in 0:11
            println(io, "$(0.2i) $(0.2j) $(0.2k) 1 0.008")
        end
    end
    # YAML lines of the deck; `solver`: the Verlet line, `steps`: a Multistep Solver section
    function deck(name; type = "Bond based", horizon = 0.61, scaling = nothing,
                  solver = "Fixed dt: 0.001", final_time = 0.02, steps = nothing)
        lines = ["PeriLab:", "  Discretization:", "    Type: Text File",
            "    Input Mesh File: box_mesh.txt", "    Node Sets:", "      all: All"]
        scaling === nothing ||
            append!(lines,
                    ["    Horizon Mesh Scaling $d: $v" for (d, v) in zip("XYZ", scaling)])
        append!(lines,
                ["  Models:", "    Thermal Models:", "      TF:",
                    "        Thermal Model: Thermal Flow", "        Type: $type",
                    "        Thermal Conductivity: 1.0"])
        type == "Correspondence" && push!(lines, "        Zero Energy Control: Global")
        append!(lines,
                ["  Blocks:", "    block_1:", "      Block ID: 1",
                    "      Thermal Model: TF",
                    "      Density: 1.0", "      Specific Heat Capacity: 1.0",
                    "      Horizon: $horizon", "  Boundary Conditions:", "    init:",
                    "      Variable: Temperature", "      Node Set: all",
                    "      Type: Initial",
                    "      Value: \"2.718281828459045^(-((z-1.1)^2)/0.5)\""])
        if steps === nothing
            append!(lines,
                    ["  Solver:", "    Material Models: false", "    Thermal Models: true",
                        "    Initial Time: 0.0", "    Final Time: $final_time",
                        "    Verlet:", "      $solver"])
        else
            append!(lines, ["  " * l for l in split(steps, "\n")])
        end
        append!(lines,
                ["  Outputs:", "    out:", "      Output Filename: $name",
                    "      Output File Type: Exodus", "      Number of Output Steps: 2",
                    "      Output Variables:", "        Temperature: true"])
        write("$name.yaml", join(lines, "\n") * "\n")
        return "$name.yaml"
    end
    function temperature(name)
        exo = ExodusDatabase("$name.e", "r")
        T = read_values(exo, NodalVariable, read_number_of_time_steps(exo), 1,
                        "Temperature")
        close(exo)
        rm("$name.e")
        return T
    end
    function last_log(name, dir = ".")
        read(joinpath(dir,
                      last(sort(filter(f -> startswith(f,
                                                       name *
                                                       "_") &&
                                            endswith(f, ".log"),
                                       readdir(dir))))),
             String)
    end

    @testset "bond based: isotropic mesh scaling uses the physical horizon" begin
        @test PeriLab.run(deck("bb_iso"); silent = true) == 0
        # horizon 2 x 0.61 with scaling 2: the same neighborhood and conduction
        @test PeriLab.run(deck("bb_s2"; horizon = 1.22, scaling = (2, 2, 2));
                          silent = true) == 0
        @test temperature("bb_s2")≈temperature("bb_iso") rtol=1e-10
    end

    @testset "bond based: anisotropic mesh scaling aborts" begin
        @test PeriLab.run(deck("bb_aniso"; horizon = 1.5, scaling = (1.11, 1.11, 2.5));
                          silent = true) == 1
        @test occursin("anisotropic Horizon Mesh Scaling", last_log("bb_aniso"))
    end

    @testset "zero energy cap of the scaled neighborhood" begin
        TF = PeriLab.Solver_Manager.Model_Factory.Thermal.Thermal_Flow
        s = TF.SVector(2.0, 2.0, 2.0)
        @test TF.full_inverse_shape_tensor(1.2, s) ≈
              TF.full_inverse_shape_tensor(0.6, one.(s))
        # ellipsoid: K⁻¹ grows with s_i² ∏s along the short axis
        e = TF.full_inverse_shape_tensor(1.0, TF.SVector(1.0, 1.0, 2.0))
        @test e[3, 3] / e[1, 1] ≈ 4
        @test e[1, 1] ≈ 2 * 15 / (4 * pi)
    end

    @testset "correspondence: Shape Tensor enabled automatically, stable time step" begin
        # no Pre Calculation section; Safety Factor 1 on the estimated time step
        name = deck("co_auto"; type = "Correspondence", horizon = 1.5,
                    scaling = (1.11, 1.11, 2.5), solver = "Safety Factor: 1.0",
                    final_time = 0.1)
        @test PeriLab.run(name; silent = true) == 0
        T = temperature("co_auto")
        @test all(isfinite, T)
        @test maximum(T) < 1.0 && minimum(T) > -0.05
        log = last_log("co_auto")
        dt = parse(Float64, match(r"Minimal time increment\s*\.+\s*([0-9.e+-]+)", log)[1])
        @test dt < 0.05 # was 0.4..5 s with the bond-based estimate
    end

    @testset "multistep: Pre Calculation Models false is switched on" begin
        steps = """
        Multistep Solver:
          Step 1:
            Step ID: 1
            Material Models: false
            Thermal Models: true
            Initial Time: 0.0
            Final Time: 0.01
            Verlet:
              Fixed dt: 0.001
          Step 2:
            Step ID: 2
            Material Models: false
            Thermal Models: true
            Pre Calculation Models: false
            Initial Time: 0.01
            Final Time: 0.02
            Verlet:
              Fixed dt: 0.001
        """
        @test PeriLab.run(deck("co_steps"; type = "Correspondence", steps = steps);
                          silent = true) == 0
        @test all(isfinite, temperature("co_steps"))
        # the state of the last step (step 2)
        @test "Shape Tensor" in PeriLab.Data_Manager.get_block_models(1).pre_calculation
    end

    @testset "NaN in the results aborts, summary reports it" begin
        # far above the stable time step: the temperature overflows
        @test PeriLab.run(deck("bb_nan"; solver = "Fixed dt: 50.0", final_time = 10000.0);
                          silent = true) == 1
        log = last_log("bb_nan")
        @test occursin("[Summary] status=aborted", log)
        @test occursin("nan_detected=true", log)
        rm("bb_nan.e"; force = true)
    end

    @testset "log in the output folder, summary as the last lines" begin
        @test PeriLab.run(deck("bb_out"); silent = true, output_dir = "out") == 0
        @test isfile(joinpath("out", "bb_out.e"))
        log = last_log("bb_out", "out")
        lines = split(strip(log), "\n")[(end - 3):end]
        @test all(startswith.(lines, "[Summary] "))
        @test occursin("status=completed error=\"\"", lines[1])
        @test occursin("ranks=1 nodes=432", lines[2])
        @test occursin(r"steps=\d+ dt_min=1\.0+e-03", lines[3])
        @test occursin("outputs=out/bb_out.e", lines[4])
        @test isempty(filter(f -> startswith(f, "bb_out_") && endswith(f, ".log"),
                             readdir()))
        rm("out"; recursive = true)
    end
    rm("box_mesh.txt")
    # the generated decks and their logs
    foreach(rm, filter(f -> endswith(f, ".yaml") || endswith(f, ".log"), readdir()))
end
