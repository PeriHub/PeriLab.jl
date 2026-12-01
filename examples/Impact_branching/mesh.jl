# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

# Writes impact_branching.txt and ns_projectile.txt: glass plate (60 x 40 mm) and a steel
# disk (r = 5 mm) left of it, dx = 0.5 mm. Units: m.
# Run by `PeriLab -e` and the tests; by hand: julia mesh.jl [dx]
using Printf

const HEADER = """
# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause
"""

dx = length(ARGS) > 0 ? parse(Float64, ARGS[1]) : 0.5e-3
L, H, r = 60e-3, 40e-3, 5e-3
nodes = Tuple{Float64,Float64,Int}[]
projectile = Int[]
for j in 0:(round(Int, H / dx) - 1), i in 0:(round(Int, L / dx) - 1)
    push!(nodes, ((i + 0.5) * dx, -H / 2 + (j + 0.5) * dx, 1))
end
xc = -r - 0.5e-3
m = floor(Int, r / dx) + 1
for i in (-m):m, j in (-m):m
    x, y = i * dx, j * dx
    if x^2 + y^2 <= r^2
        push!(nodes, (xc + x, y, 2))
        push!(projectile, length(nodes))
    end
end
open(joinpath(@__DIR__, "impact_branching.txt"), "w") do f
    write(f, HEADER, "header: x y block_id volume\n")
    for (x, y, b) in nodes
        @printf(f, "%.6e %.6e %d %.6e\n", x, y, b, dx * dx)
    end
end
open(joinpath(@__DIR__, "ns_projectile.txt"), "w") do f
    write(f, HEADER, "header: global_id\n", join(projectile, "\n"), "\n")
end
