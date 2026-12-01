# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

# Writes thermal_shock.txt: plate 50 x 10 mm, dx = 0.1 mm.
# Run by `PeriLab -e` and the tests; by hand: julia mesh.jl
using Printf

const HEADER = """
# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause
"""

dx = 0.1
open(joinpath(@__DIR__, "thermal_shock.txt"), "w") do f
    write(f, HEADER, "header: x y block_id volume\n")
    for j in 0:(round(Int, 10 / dx) - 1), i in 0:(round(Int, 50 / dx) - 1)
        @printf(f, "%.3f %.3f 1 %.4f\n", (i + 0.5) * dx, (j + 0.5) * dx, dx * dx)
    end
end
