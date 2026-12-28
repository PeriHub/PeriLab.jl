# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

# Bar 6 x 6 x 16 (dx = 1) of PD Solid Elastic + PD Solid Plastic, clamped at both ends, pulled in
# z beyond yielding and unloaded. The bonds never break; the damage model integrates their energy.

folder_name = basename(@__FILE__)[1:(end - 3)]
cd("fullscale_tests/" * folder_name) do
    open("bar_mesh.txt", "w") do io
        println(io, "header: x y z block_id volume")
        for z in 1:16, y in 1:6, x in 1:6
            println(io, "$x $y $z 1 1.0")
        end
    end
    @test PeriLab.run("bar.yaml"; silent = true) == 0

    result = CSV.read("bar.csv", DataFrame)
    u = result.uz
    load = -result.Fz ./ (6 * 6 * 10.0)   # reaction force / (area * yield stress)
    top = argmax(u)
    # the load is limited (clamped ends: somewhat above the yield stress)
    @test 1.0 < maximum(load) < 1.25
    # unloading starts at the yield load and has the elastic slope
    function slope(range)
        (load[last(range)] - load[first(range)]) /
        (u[last(range)] - u[first(range)])
    end
    @test maximum(load[top:end]) < 1.02 * load[top]
    @test slope((top + 3):(top + 13))≈slope(2:12) rtol=0.1

    # Bond Energy: path holds the work put into the bar, elastic and dissipated
    work = 36 * 10.0 * sum((load[2:end] .+ load[1:(end - 1)]) ./ 2 .* diff(u))
    energy = PeriLab.Data_Manager.get_field("Bond Energy")
    # unit volumes
    @test sum(sum, energy)≈work rtol=0.03

    foreach(rm, ("bar.csv", "bar_mesh.txt"))
end
