# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

# Rotational symmetry: one slice of a ring with rotated ghost images reproduces the full
# ring (same node positions), thermal and thermo-mechanical; free thermal expansion is
# exact. The meshes are generated here.
using Exodus

folder_name = basename(@__FILE__)[1:(end - 3)]

const RS_N = 157                  # slices of the full ring (arc ≈ 1 at r = 25)
const RS_DTHETA = 2pi / RS_N

"""
Polar grid r = 20 … 30 (spacing 1), z = 0.55 … 3.85 (spacing 1.1, layer = activation
time 0 … 3), slices j = 0 … nslices-1 (slice 0 first). `oriented`: node axes along the
hoop direction (Angles_z), so that the faces of the heat transfer follow the ring; with
global axes the exposed area of a surface node depends on its angle. dz ≠ dr: a bond
exactly on the diagonal of the node axes makes the face assignment of the heat transfer
a tie that rounding breaks differently at every angle (the full ring would not be
rotationally symmetric).
"""
function rs_mesh(file, nslices; oriented = false)
    open(file, "w") do f
        println(f, "header: x y z block_id volume Activation_Time",
                oriented ? " Angles_x Angles_y Angles_z" : "")
        for j in 0:(nslices - 1), r in 20.0:1.0:30.0, layer in 0:3
            phi = (j + 0.5) * RS_DTHETA
            z = 0.55 + 1.1 * layer
            print(f, r * cos(phi), " ", r * sin(phi), " ", z, " 1 ", r * 1.1 * RS_DTHETA,
                  " ", Float64(layer))
            oriented && print(f, " 0.0 0.0 ", rad2deg(phi))
            println(f)
        end
    end
end

function rs_deck(template, name, mesh, rotational)
    block = rotational ?
            "    Rotational Symmetry:\n      Axis: z\n      Sector Angle: $(repr(RS_DTHETA))" :
            ""
    deck = replace(read(template, String), "MESH" => mesh, "NAME" => name,
                   "    # ROTATIONAL\n" => isempty(block) ? "" : block * "\n")
    write(name * "_run.yaml", deck)
    return name * "_run.yaml"
end

"Last frame of `file`: name => values."
function rs_frame(file, names)
    e = ExodusDatabase(file, "r")
    n = read_number_of_time_steps(e)
    vals = Dict(v => read_values(e, NodalVariable, n, 1, v) for v in names)
    close(e)
    return vals
end

cd("fullscale_tests/" * folder_name) do
    rs_mesh("ring_full.txt", RS_N)
    rs_mesh("ring_slice.txt", 1)
    rs_mesh("ring_full_oriented.txt", RS_N; oriented = true)
    rs_mesh("ring_slice_oriented.txt", 1; oriented = true)
    nslice = 11 * 4
    @testset "thermal: slice = full ring" begin
        vars = ["Temperature"]
        for (name, mesh, rot) in (("thermal_full", "ring_full_oriented.txt", false),
                                  ("thermal_slice", "ring_slice_oriented.txt", true))
            PeriLab.run(rs_deck("thermal.yaml", name, mesh, rot); silent = true)
        end
        full, slice = rs_frame("thermal_full.e", vars), rs_frame("thermal_slice.e", vars)
        @test length(slice["Temperature"]) == nslice
        @test maximum(abs, full["Temperature"]) > 0
        @test slice["Temperature"] ≈ full["Temperature"][1:nslice] rtol = 1e-9
    end
    @testset "thermo-mechanics: slice = full ring" begin
        vars = ["Displacementsx", "Displacementsy", "Displacementsz", "Cauchy Stressxx",
            "Cauchy Stresszz", "Cauchy Stressxy"]
        for (name, mesh, rot) in (("tm_full", "ring_full.txt", false),
            ("tm_slice", "ring_slice.txt", true))
            PeriLab.run(rs_deck("tm.yaml", name, mesh, rot); silent = true)
        end
        full, slice = rs_frame("tm_full.e", vars), rs_frame("tm_slice.e", vars)
        @test maximum(abs, full["Displacementsz"]) > 0
        for v in vars
            scale = maximum(abs, full[v])
            @test maximum(abs, slice[v] .- full[v][1:nslice]) <= 1e-8 * scale
        end
    end
    @testset "isotropic material: the node orientation changes nothing" begin
        # oriented nodes switch on the material rotation; the zero energy control then
        # uses a rotated copy of the Hooke matrices, which must follow the moduli of the
        # viscous melt
        vars = ["Displacementsx", "Displacementsy", "Displacementsz"]
        for (name, mesh) in (("tm_plain", "ring_slice.txt"),
            ("tm_oriented", "ring_slice_oriented.txt"))
            PeriLab.run(rs_deck("tm.yaml", name, mesh, true); silent = true)
        end
        plain, oriented = rs_frame("tm_plain.e", vars), rs_frame("tm_oriented.e", vars)
        for v in vars
            @test maximum(abs, oriented[v] .- plain[v]) <= 1e-8 * maximum(abs, plain[v])
        end
    end
    @testset "free thermal expansion of the slice" begin
        PeriLab.run(rs_deck("expansion.yaml", "expansion", "ring_slice.txt", true);
                    silent = true)
        e = ExodusDatabase("expansion.e", "r")
        X = read_coordinates(e)
        n = read_number_of_time_steps(e)
        u = [read_values(e, NodalVariable, n, 1, "Displacements" * c)
             for c in ("x", "y", "z")]
        s = read_values(e, NodalVariable, n, 1, "Cauchy Stressxx")
        close(e)
        a = 1e-4 * 100
        @test u[1] ≈ a .* X[1, :] rtol = 1e-8
        @test u[2] ≈ a .* X[2, :] rtol = 1e-8
        @test u[3] ≈ a .* (X[3, :] .- 0.55) atol = 1e-10
        @test maximum(abs, s) < 1e-8 * 1000 * a
    end
    for f in readdir()
        (endswith(f, ".e") || endswith(f, ".log") || endswith(f, "_run.yaml") ||
         startswith(f, "ring_")) && rm(f)
    end
end
