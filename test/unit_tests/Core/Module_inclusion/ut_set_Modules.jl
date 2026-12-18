# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause
module MockModule
get_name() = "existing_function"
call_function(args...) = sum(args)
end

#using Test
using Random
#include("../../../../src/Core/Module_inclusion/set_Modules.jl")

@testset "ut_find_jl_files" begin
    Random.seed!(rand(1:100000))
    base = "test_tmp_Set_modules"

    @test_logs (:error,
                "test_tmp_Set_modules does not exists. Modules won't be loaded accurately.") @test_throws PeriLab.PeriLabError begin
        PeriLab.ModuleLoader.find_jl_files(base)
    end

    if isdir(base)
        rm(base, recursive = true)
    end

    mkdir(base)
    folder = base * "/" * randstring(12)
    mkpath(folder)
    subfolder1 = folder * "/" * randstring(12)
    mkpath(subfolder1)
    subfolder2 = folder * "/" * randstring(2)
    mkpath(subfolder2)
    subsubfolder = subfolder2 * "/" * randstring(3)
    mkpath(subsubfolder)
    filename1 = randstring(3)
    filename2 = randstring(8)
    filename2 = randstring(6)
    filename3 = randstring(2)
    filename4 = randstring(1)
    filename5 = randstring(8)
    io = open(folder * "/" * filename1 * ".jl", "w")
    close(io)
    io = open(subfolder1 * "/" * filename2 * ".jl", "w")
    close(io)
    io = open(subfolder1 * "/" * filename3 * ".jl", "w")
    close(io)
    io = open(subfolder1 * "/" * filename4 * ".jl", "w")
    close(io)
    io = open(subsubfolder * "/" * filename5 * ".jl", "w")
    close(io)
    io = open(folder * "/" * filename4 * ".dat", "w")
    close(io)

    list = PeriLab.ModuleLoader.find_jl_files(base)
    folder * "/" * filename1 * ".jl" in list
    @test subfolder1 * "/" * filename2 * ".jl" in list
    @test subfolder1 * "/" * filename3 * ".jl" in list
    @test subfolder1 * "/" * filename4 * ".jl" in list
    @test subsubfolder * "/" * filename5 * ".jl" in list
    @test !(folder * "/" * filename4 * ".dat" in list)
    rm(base, recursive = true)
end

@testset "ut_create_module_specifics" begin

    # Mock module setup

    filename::AbstractString = "MockModule.jl"

    module_list::Vector{Any} = [Dict(("File" => filename,
                                      "Module Name" => "MockModule"))
    ]
    @test isnothing(PeriLab.ModuleLoader.create_module_specifics("nonexistent_function",
                                                                 Vector{Any}([]),
                                                                 @__MODULE__,
                                                                 "get_name"))
    specifics = Dict("Name" => "get_name",
                     "Call Function" => "call_function")

    # This should trigger the error because "nonexistent_function"
    # doesn't match "existing_function"
    result = PeriLab.ModuleLoader.create_module_specifics("nonexistent_function",
                                                          module_list,
                                                          @__MODULE__,
                                                          specifics,
                                                          (1, 2, 3))

    @test result === nothing

    result = PeriLab.ModuleLoader.create_module_specifics("nonexistent_function",
                                                          module_list,
                                                          @__MODULE__,
                                                          "get_name")

    @test result === nothing
end
function create_test_file(filepath::String, content::String)
    open(filepath, "w") do f
        write(f, content)
    end
end
@testset "ut_find_module_files" begin
    mktempdir() do dir
        # Create a test file with module and function
        test_file = joinpath(dir, "TestModule.jl")
        content = """
        module TestModule

        export my_function

        function my_function()
        	return "test"
        end

        end
        """
        create_test_file(test_file, content)

        # Test finding the function
        result = PeriLab.ModuleLoader.find_module_files(dir, "my_function")

        @test length(result) == 1
        @test result[1]["File"] == test_file
        @test result[1]["Module Name"] == "TestModule"
    end
end
@testset "ut_find_module_files_not_found" begin
    mktempdir() do dir
        # Create a test file without the target function
        test_file = joinpath(dir, "TestModule.jl")
        content = """
        module TestModule

        function other_function()
        	return "test"
        end

        end
        """
        create_test_file(test_file, content)

        # Test - should return empty list
        result = PeriLab.ModuleLoader.find_module_files(dir, "my_function")

        @test length(result) == 0
    end
end
@testset "ut_find_registered_modules" begin
    mktempdir() do dir
        registered = joinpath(dir, "Registered.jl")
        create_test_file(registered, """
                         module Registered
                         using ParameterSpec: register_damage
                         __init__() = register_damage("Registered", RegisteredParams)
                         end
                         """)
        mkdir(joinpath(dir, "Template"))
        template = joinpath(dir, "Template", "template.jl")
        create_test_file(template, """
                         module Template
                         # __init__() = register_damage("Template", TemplateParams)
                         end
                         """)
        create_test_file(joinpath(dir, "Helper.jl"), """
                         module Helper
                         using ParameterSpec: register_damage
                         end
                         """)
        create_test_file(joinpath(dir, "Thermal.jl"), """
                         module Thermal
                         __init__() = register_thermal("Thermal", ThermalParams)
                         end
                         """)
        mkdir(joinpath(dir, "Skipped"))
        create_test_file(joinpath(dir, "Skipped", "skipped.jl"), """
                         module Skipped
                         __init__() = register_damage("Skipped", SkippedParams)
                         end
                         """)
        found = PeriLab.ModuleLoader.find_registered_modules(dir, "register_damage";
                                                             exclude = [joinpath(dir,
                                                                                 "Skipped")])
        @test sort(found) == sort([registered, template])
        @test PeriLab.ModuleLoader.find_registered_modules(joinpath(dir, "missing"),
                                                           "register_damage") == String[]
    end
end

@testset "ut_license_server_url" begin
    ML = PeriLab.ModuleLoader
    withenv("LICENSE_SERVER_URL" => nothing) do
        @test ML.license_server_url() == ML.DEFAULT_LICENSE_SERVER_URL
    end
    # an undefined CI secret arrives as an empty string
    withenv("LICENSE_SERVER_URL" => "") do
        @test ML.license_server_url() == ML.DEFAULT_LICENSE_SERVER_URL
    end
    withenv("LICENSE_SERVER_URL" => "http://localhost:1") do
        @test ML.license_server_url() == "http://localhost:1"
    end
    # connection errors abort with the URL instead of a raw Downloads.RequestError
    @test_throws PeriLab.PeriLabError ML._request("http://localhost:1/api/v1/validate")
end

# The compiled PeriLab has no environment of its own in LOAD_PATH: a licensed module's `using` of a package PeriLab
# has loaded must work without one, too.
@testset "ut_with_own_packages" begin
    saved = copy(LOAD_PATH)
    empty!(LOAD_PATH)
    inside = PeriLab.ModuleLoader # a module inside PeriLab, as the factories are
    source(name) = "module $name\nusing LinearAlgebra: dot\nusing YAML\nanswer() = dot([1, 2], [3, 4])\nend"
    try
        @test_throws LoadError Base.include_string(inside, source("WithoutPackages"),
                                                   "WithoutPackages.jl")
        PeriLab.ModuleLoader.with_own_packages(inside) do
            Base.include_string(inside, source("UsesPackages"), "UsesPackages.jl")
        end
        @test Base.invokelatest(() -> inside.UsesPackages.answer()) == 11
        @test LOAD_PATH == []
    finally
        append!(empty!(LOAD_PATH), saved)
    end
end
