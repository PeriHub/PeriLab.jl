# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

# Simple shear with prescribed displacements of a correspondence plastic (block 1) and an ordinary
# elastic block (block 2): loaded beyond yielding, partly unloaded, held in step 2, reloaded a little
# in step 3. Without material models in step 2 the result must be the same: the plastic history is
# kept, and the stresses of the ordinary block, which are added up in NP1, still start at zero.

folder_name = basename(@__FILE__)[1:(end - 3)]
cd("fullscale_tests/" * folder_name) do
    open("pause_mesh.txt", "w") do io
        println(io, "header: x y block_id volume")
        for block in 1:2, y in 1:6, x in 1:6
            println(io, "$(x + 20 * (block - 1)) $y $block 1.0")
        end
    end
    deck = read("pause.yaml", String)
    write("no_pause.yaml",
          replace(deck, "Material Models: false" => "Material Models: true"))
    function run_deck(name)
        @test PeriLab.run(name; silent = true) == 0
        return [copy(PeriLab.Data_Manager.get_field(field, "N"))
                for field in ("Plastic Strain", "Strain", "Cauchy Stress")]
    end
    plastic, strain, stress = run_deck("no_pause.yaml")
    paused_plastic, paused_strain, paused_stress = run_deck("pause.yaml")
    @test all(>(0.005), plastic[1:36])
    @test all(>(1.0), abs.(stress[:, 1, 2]))
    @test paused_plastic ≈ plastic
    @test paused_strain ≈ strain
    @test paused_stress[1:36, :, :] ≈ stress[1:36, :, :]
    @test paused_stress[37:72, :, :] ≈ stress[37:72, :, :]

    foreach(rm, ("pause_mesh.txt", "no_pause.yaml"))
end
