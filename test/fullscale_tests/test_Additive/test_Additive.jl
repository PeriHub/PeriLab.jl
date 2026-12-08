# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

folder_name = basename(@__FILE__)[1:(end - 3)]
cd("fullscale_tests/" * folder_name) do
    run_perilab("additive_2d", 1, true, folder_name)
    run_perilab("additive_2d_heat", 1, true, folder_name)
    run_perilab("additive_3d", 1, true, folder_name)
    run_perilab("additive_gcode", 1, true, folder_name)
    run_perilab("additive_curved", 1, true, folder_name)
end

# Layer and Source_Line of the Gcode mesh are written as Exodus node variables (PeriHub AM page)
@testset "additive_gcode_layer" begin
    cd("fullscale_tests/" * folder_name) do
        PeriLab.run("additive_gcode_layer.yaml"; silent = true)
        exo = ExodusDatabase("additive_gcode_layer.e", "r")
        names = read_names(exo, NodalVariable)
        @test "Layer" in names
        @test "Source_Line" in names
        if "Layer" in names && "Source_Line" in names
            n = read_number_of_time_steps(exo)
            @test maximum(read_values(exo, NodalVariable, n, 1, "Layer")) >= 1
            @test all(>(0), read_values(exo, NodalVariable, n, 1, "Source_Line"))
        end
        close(exo)
        rm("additive_gcode_layer.e")
    end
end
