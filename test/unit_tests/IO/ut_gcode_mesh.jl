# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

const Gcode_Mesh = PeriLab.IO.Mesh_Import.Gcode_Mesh

# mesh (sampling 1 mm, one node per cross section) of the given g-code lines
function gcode_mesh(lines::Vector{String})
    file = tempname() * ".gcode"
    write(file, join(lines, "\n"))
    pd_mesh = Gcode_Mesh.new_pd_mesh(1.0, 0.4, 0.4, 1, 1, nothing)
    commands = Dict{String,Any}("Start" => nothing, "Stop" => nothing, "End" => nothing)
    Gcode_Mesh.write_mesh(file, commands, true, pd_mesh)
    rm(file)
    return pd_mesh["mesh_df"]
end

radius(df, cx, cy) = hypot.(df.x .- cx, df.y .- cy)

# feed 600 mm/min = 10 mm/s; the points lie on chords of the arc (sagitta < 0.02 mm)
@testset "ut_gcode_arc_ij" begin
    # G3: counter-clockwise quarter circle around the origin, (10,0) -> (0,10)
    df = gcode_mesh(["G0 X10 Y0 Z0.2 F600", "G3 X0 Y10 I-10 J0 E1 F600"])
    @test all(abs.(radius(df, 0, 0) .- 10) .< 0.02)
    @test all(df.x .> -1e-9) && all(df.y .> -1e-9)
    @test size(df, 1) == 16 # 15.7 mm arc
    @test issorted(df.Activation_Time)
    @test isapprox(maximum(df.Activation_Time), 2.5; atol = 0.1) # 1 s travel + 1.57 s arc
    # G2: clockwise, (10,0) -> (0,-10) stays in the fourth quadrant
    df = gcode_mesh(["G0 X10 Y0 Z0.2 F600", "G2 X0 Y-10 I-10 J0 E1"])
    @test all(df.x .> -1e-9) && all(df.y .< 1e-9)
    # full circle: end point = start point
    df = gcode_mesh(["G0 X10 Y0 Z0.2 F600", "G3 X10 Y0 I-10 J0 E1"])
    @test size(df, 1) == 63 # 62.8 mm
    @test minimum(df.x) < -9.9
end

@testset "ut_gcode_arc_r" begin
    # positive R: the short arc (<= 180°)
    df = gcode_mesh(["G0 X0 Y10 Z0.2 F600", "G2 X10 Y0 R10 E1"])
    @test all(abs.(radius(df, 0, 0) .- 10) .< 0.02)
    @test size(df, 1) == 16
    df = gcode_mesh(["G0 X0 Y10 Z0.2 F600", "G3 X10 Y0 R10 E1"])
    @test all(abs.(radius(df, 10, 10) .- 10) .< 0.02)
    @test size(df, 1) == 16
    # negative R: the long arc
    df = gcode_mesh(["G0 X0 Y10 Z0.2 F600", "G2 X10 Y0 R-10 E1"])
    @test all(abs.(radius(df, 10, 10) .- 10) .< 0.02)
    @test size(df, 1) == 47 # 47.1 mm
    # modal: a line of only axis words repeats the last arc
    df = gcode_mesh(["G0 X10 Y0 Z0.2 F600", "G3 X0 Y10 I-10 J0 E1", "X-10 Y0 I0 J-10 E2"])
    @test all(abs.(radius(df, 0, 0) .- 10) .< 0.02)
    @test minimum(df.x) < -9.9
end

@testset "ut_gcode_dwell_and_rotation" begin
    # 10 mm at 10 mm/s, dwell 2 s (S in seconds), 10 mm, dwell 0.5 s (P in ms), 10 mm
    df = gcode_mesh(["G0 X0 Y0 Z0.2 F600", "G1 X10 E1", "G4 S2", "G1 X20 E2", "G4 P500",
                        "G1 X30 E3"])
    t(x) = df.Activation_Time[argmin(abs.(df.x .- x))]
    @test isapprox(t(5), 0.5; atol = 0.1)
    @test isapprox(t(15), 3.5; atol = 0.1)
    @test isapprox(t(25), 5.0; atol = 0.1)
    # G1 with C: rotation about the origin at constant radius, (10,0) -> (0,10)
    df = gcode_mesh(["G0 X10 Y0 Z0.2 F600", "G1 C90 E1"])
    @test all(abs.(radius(df, 0, 0) .- 10) .< 0.02)
    @test size(df, 1) == 16
end

@testset "ut_gcode_layer" begin
    # two 3 mm lines at z = 0.2, one at z = 0.6 (height 0.4), one travel back down in between
    df = gcode_mesh(["G0 X0 Y0 Z0.2 F600", "G1 X3 Y0 E1", "G1 X3 Y3 E1",
                        "G0 X0 Y0 Z0.6", "G1 X3 Y0 E1"])
    @test "Layer" in names(df)
    @test df.Layer[df.z .< 0.4] == fill(1, count(df.z .< 0.4))
    @test all(==(2), df.Layer[df.z .> 0.4])
    # a z step smaller than height/2 (z-hop / seam) stays in the layer
    df = gcode_mesh(["G0 X0 Y0 Z0.2 F600", "G1 X3 Y0 E1", "G0 Z0.3", "G1 X6 Y0 E1"])
    @test all(==(1), df.Layer)
end

@testset "ut_gcode_source_line" begin
    # line 1 travel, line 2 prints along x, line 3 along y
    df = gcode_mesh(["G0 X0 Y0 Z0.2 F600", "G1 X3 Y0 E1", "G1 X3 Y3 E2"])
    @test "Source_Line" in names(df)
    @test all(==(2), df.Source_Line[df.y .< 1e-9])
    @test all(==(3), df.Source_Line[df.y .> 0.5])
    # comment lines count: the move after them keeps its real line number
    df = gcode_mesh(["; header", "G0 X0 Y0 Z0.2 F600", "G1 X3 Y0 E1"])
    @test all(==(3), df.Source_Line)
end

@testset "ut_gcode_path" begin
    # two connected prints form path 1, a travel starts path 2; a non-extruding G1 too
    df = gcode_mesh(["G0 X0 Y0 Z0.2 F600", "G1 X3 Y0 E1", "G1 X3 Y3 E2", "G0 X0 Y3",
                        "G1 X0 Y6 E3", "G1 X3 Y6", "G1 X3 Y9 E4"])
    @test "Path" in names(df)
    @test all(==(1), df.Path[df.y .< 3.5 .&& df.x .> 0.5])
    @test all(==(2), df.Path[df.x .< 0.5 .&& df.y .> 3.5])
    @test all(==(3), df.Path[df.x .> 2.5 .&& df.y .> 6.5])
    @test issorted(df.Path)
end

@testset "ut_gcode_inspect_speeds" begin
    # perimeter at 20 mm/s, infill at 50 mm/s, travel at 100 mm/s (not printed)
    file = tempname() * ".gcode"
    write(file,
          join(["G0 X0 Y0 Z0.2 F6000", "G1 X10 Y0 E1 F1200", "G1 X10 Y10 E2",
                   "G0 X0 Y10 F6000", "G1 X0 Y20 E3 F3000"], "\n"))
    info = Gcode_Mesh.inspect_toolpath(file)
    @test isapprox(info["max_print_speed"], 50.0; rtol = 1e-6)
    speeds = info["print_speeds"]
    @test length(speeds) == 2
    @test isapprox(speeds[1]["speed"], 20.0; rtol = 1e-6)
    @test isapprox(speeds[1]["path_length"], 20.0; rtol = 1e-6)
    @test isapprox(speeds[2]["path_length"], 10.0; rtol = 1e-6)
    # arcs: all chords get one speed, the feed rate times chord / arc length (1 mm chords)
    write(file, "G0 X10 Y0 Z0.2 F600\nG3 X0 Y10 I-10 J0 E1 F600")
    info = Gcode_Mesh.inspect_toolpath(file)
    @test length(info["print_speeds"]) == 1
    @test isapprox(info["max_print_speed"], 10.0; rtol = 1e-3)
    # only travel -> no speed
    write(file, "G0 X0 Y0 Z0.2 F600\nG0 X10 Y0")
    @test Gcode_Mesh.inspect_toolpath(file)["max_print_speed"] === nothing
    rm(file)
end

@testset "ut_gcode_inspect" begin
    file = tempname() * ".gcode"
    write(file,
          join(["G0 X0 Y0 Z0.2 F600", ";WIDTH:0.45", "G1 X10 Y0 E1", "G1 X10 Y10 E2",
                   "G0 X0 Y0 Z0.4", ";WIDTH:0.45", "G1 X10 Y0 E3"], "\n"))
    info = Gcode_Mesh.inspect_toolpath(file)
    @test info["layer_count"] == 2
    @test isapprox(info["layer_heights"]["dominant"], 0.2; atol = 1e-9)
    @test isapprox(info["path_length"], 30.0; atol = 1e-6)
    @test isapprox(info["strand_width_hint"], 0.45)
    @test info["bbox"]["max"] ≈ [10.0, 10.0, 0.4]
    @test isapprox(info["print_time"],
                   maximum(gcode_mesh(readlines(file)).Activation_Time);
                   rtol = 0.05)
    @test length(info["paths"]) == 2
    # no slicer comments -> no width guess
    write(file, "G0 X0 Y0 Z0.2 F600\nG1 X10 Y0 E1")
    @test Gcode_Mesh.inspect_toolpath(file)["strand_width_hint"] === nothing
    # only travel -> empty, no abort
    write(file, "G0 X0 Y0 Z0.2 F600\nG0 X10 Y0")
    info = Gcode_Mesh.inspect_toolpath(file)
    @test info["layer_count"] == 0 && info["path_length"] == 0.0 && isempty(info["paths"])
    # decimation cap
    write(file,
          join(["G0 X0 Y0 Z0.2 F600";
                ["G1 X$(i % 2 * 10) Y$(i * 0.01) E$i" for i in 1:50_000]], "\n"))
    @test sum(length(p["points"]) for p in Gcode_Mesh.inspect_toolpath(file)["paths"]) <=
          20_000
    rm(file)
end

@testset "ut_gcode_inspect_vase" begin
    # spiral vase: Z rises continuously (0.2 per turn, 200 segments per turn, 10 turns)
    file = tempname() * ".gcode"
    moves = ["G1 X$(10cos(2pi*k/200)) Y$(10sin(2pi*k/200)) Z$(0.2 + 0.2k/200) E$k"
             for k in 1:2000]
    write(file, join(["G0 X10 Y0 Z0.2 F600"; moves], "\n"))
    info = Gcode_Mesh.inspect_toolpath(file)
    @test isapprox(info["layer_heights"]["dominant"], 0.2; atol = 1e-9)
    @test info["layer_count"] <= 25 # half-step rule as the mesh Layer: ~2 per turn, not 2000
    rm(file)
    # exactly 2 end points per polyline at the cap must not divide by zero
    paths = [Dict{String,Any}("layer" => 1, "points" => [rand(3) for _ in 1:3])
             for _ in 1:10_000]
    Gcode_Mesh.decimate_paths!(paths, 20_000)
    @test sum(length(p["points"]) for p in paths) <= 20_000
end
