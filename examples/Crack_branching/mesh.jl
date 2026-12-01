# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

# Writes crack_branching.txt: plate 100 x 40 mm, dx = 0.25 mm, centred at the origin.
# Run by `PeriLab -e` and the tests; by hand: julia mesh.jl
using Printf

const HEADER = """
# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause
"""

dx = 0.25
open(joinpath(@__DIR__, "crack_branching.txt"), "w") do f
    write(f, HEADER, "header: x y block_id volume\n")
    for j in 0:(round(Int, 40 / dx) - 1), i in 0:(round(Int, 100 / dx) - 1)
        @printf(f, "%.4f %.4f 1 %s\n", -50 + (i + 0.5) * dx, -20 + (j + 0.5) * dx, dx * dx)
    end
end
