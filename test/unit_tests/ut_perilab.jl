# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

#using Test
#using PeriLab
using Logging
# using ArgParse: ArgParseError

@testset "ut_print_banner" begin
    redirect_stdout(() -> PeriLab.print_banner(false), devnull)
end

@testset "ut_parse_commandline" begin
    @test PeriLab.parse_commandline([]) ==
          Dict("dry_run" => false, "reload" => false, "examples" => false,
               "verbose" => false, "output_dir" => "", "filenames" => [], "silent" => false,
               "debug" => false, "no_strict" => false, "json_schema" => false,
               "version" => false)
    @test PeriLab.parse_commandline(["Test.yaml", "-r", "-v", "-d", "-s", "-o", "folder"]) ==
          Dict("dry_run" => false, "reload" => true, "examples" => false, "verbose" => true,
               "output_dir" => "folder", "filenames" => ["Test.yaml"], "silent" => true,
               "debug" => true, "no_strict" => false, "json_schema" => false,
               "version" => false)
end

@testset "ut_main" begin
    @test_logs (:error, "Please provide at least one filename, f.e. 'PeriLab example.yaml'") PeriLab.main([])
    @test_logs min_level=Logging.Warn PeriLab.main([
                                                       "fullscale_tests/test_Bond_Based_Elastic/test_bond_based_elastic_1D.yaml",
                                                       "-s"
                                                   ])
end

@testset "ut_examples" begin
    manifest = PeriLab.example_manifest()
    for (name, entry) in manifest
        @test haskey(entry, "description")
        dir = PeriLab.example_dir(name, entry)
        @test isdir(dir)
        for deck in keys(get(entry, "decks", Dict()))
            @test isfile(joinpath(dir, deck))
        end
    end
    dest = mktempdir()
    # with a prepare script that writes the mesh, and from a test folder
    target = PeriLab.copy_example("Thermal_shock", dest)
    @test isfile(joinpath(target, "Thermal_shock.yaml"))
    @test isfile(joinpath(target, "thermal_shock.txt"))
    target = PeriLab.copy_example("Abaqus", dest)
    @test isfile(joinpath(target, "Abaqus.yaml"))
    @test !isdir(joinpath(target, "Reference"))
    @test !isfile(joinpath(target, "compare.cmd"))
    target = PeriLab.copy_example("Newmark", dest)
    @test !any(f -> startswith(f, "test_") && endswith(f, ".jl"), readdir(target))
    rm(dest; recursive = true)
end
