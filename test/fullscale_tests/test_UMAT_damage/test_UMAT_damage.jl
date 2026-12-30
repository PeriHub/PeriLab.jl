# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

# Bonds break while the block is pulled: the nodes are evaluated a second time in these steps.
# The UMAT (umat_count.c) counts its evaluations and sums up its increments.

folder_name = basename(@__FILE__)[1:(end - 3)]
cd("fullscale_tests/" * folder_name) do
    open("umat_damage_mesh.txt", "w") do io
        println(io, "header: x y z block_id volume")
        for z in 1:3, y in 1:3, x in 1:4
            println(io, "$x $y $z 1 1.0")
        end
    end
    @test PeriLab.run("umat_damage.yaml"; silent = true) == 0

    DM = PeriLab.Data_Manager
    @test maximum(DM.get_field("Damage", "N")) > 0
    state = DM.get_field("State Variables")
    # once per step
    @test all(state[:, 1] .== DM.get_iteration())
    @test state[:, 2] ≈ DM.get_field("Strain", "N")[:, 1, 1]
    @test state[:, 3] ≈ DM.get_field("Deformation Gradient")[:, 1, 1] .- 1
    # Zero Energy Control: Global acts on UMAT materials
    @test any(!iszero, DM.get_field("Zero Energy Stiffness"))

    rm("umat_damage_mesh.txt")
end
