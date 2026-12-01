# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

# Writes mesh<N>.txt and ns<N>.txt for the benchmark decks: N x N nodes, spacing 0.1, block 2
# and node set 1 for the right half. mesh1000/ns1000 are not committed (20 MB): julia mesh.jl 1000
using Printf

n = length(ARGS) > 0 ? parse(Int, ARGS[1]) : 1000
dx = 0.1
const HEADER = """
# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

"""
mesh, ns = IOBuffer(), IOBuffer()
print(mesh, HEADER)
print(ns, HEADER)
print(mesh, "header: x y block_id volume")
print(ns, "header: global_id")
id = 1
for i in 0:(n - 1), j in 0:(n - 1)
    x, y = i * dx, j * dx
    block = 1
    if x >= n * dx / 2
        print(ns, "\n", id)
        block = 2
    end
    @printf(mesh, "\n%.1f %.1f %d %.2f", x, y, block, dx * dx)
    global id += 1
end
write(joinpath(@__DIR__, "mesh$n.txt"), take!(mesh))
write(joinpath(@__DIR__, "ns$n.txt"), take!(ns))
