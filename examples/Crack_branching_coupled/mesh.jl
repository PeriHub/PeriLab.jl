# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

# Writes mesh.txt, topology.txt, ns_top.txt and ns_bottom.txt: FEM strips (1 mm quads,
# |y| >= 15 mm, block 1) and the peridynamic plate (dx = 0.25 mm, |y| < 17 mm, block 2).
# Topology: four 1-based line numbers of mesh.txt per quad, ordered (i,j) (i+1,j) (i,j+1) (i+1,j+1).
# Run by `PeriLab -e` and the tests; by hand: julia mesh.jl
using Printf

const HEADER = """
# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause
"""

h, dx, nx = 1.0, 0.25, 101
lines = Tuple{Float64,Float64,Int,Float64}[]
elements = NTuple{4,Int}[]
top, bottom = Int[], Int[]
for ys in ([15 + k * h for k in 0:5], [-20 + k * h for k in 0:5])
    base = length(lines)
    for y in ys, i in 0:(nx - 1)
        push!(lines, (-50 + i * h, y, 1, h * h))
        y == 20 && push!(top, length(lines))
        y == -20 && push!(bottom, length(lines))
    end
    for j in 0:4, i in 0:99
        a = base + j * nx + i + 1
        push!(elements, (a, a + 1, a + nx, a + nx + 1))
    end
end
for j in 0:(round(Int, 34 / dx) - 1), i in 0:(round(Int, 100 / dx) - 1)
    push!(lines, (-50 + (i + 0.5) * dx, -17 + (j + 0.5) * dx, 2, dx * dx))
end
open(joinpath(@__DIR__, "mesh.txt"), "w") do f
    write(f, HEADER, "header: x y block_id volume\n")
    for (x, y, b, v) in lines
        @printf(f, "%.4f %.4f %d %s\n", x, y, b, v)
    end
end
open(joinpath(@__DIR__, "topology.txt"), "w") do f
    write(f, HEADER, "header:\n")
    foreach(e -> println(f, join(e, " ")), elements)
end
for (name, ids) in (("ns_top.txt", top), ("ns_bottom.txt", bottom))
    open(joinpath(@__DIR__, name), "w") do f
        write(f, HEADER, "header: global_id\n", join(ids, "\n"), "\n")
    end
end
