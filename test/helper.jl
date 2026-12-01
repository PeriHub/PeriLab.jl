# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

using Exodus
using Test
using MPI
using JSON
using Logging
using CSV
using DataFrames
import PeriLab

export run_perilab
export run_and_compare
export run_mpi_test
export push_test!

# CSR bond field from nested vectors, for kernels typed with the Data_Manager bond aliases
bond_field(x) = PeriLab.Data_Manager.VectorOfVectors(x)
# vector state: the bond values become SVectors
function bond_field(x::AbstractVector{<:AbstractVector{<:AbstractVector{T}}}) where {T}
    D = length(first(first(filter(!isempty, x))))
    S = PeriLab.Data_Manager.SVector{D,T}
    return PeriLab.Data_Manager.VectorOfVectors([S[S(v) for v in row] for row in x])
end
# tensor state: the bond values become SMatrices
function bond_field(x::AbstractVector{<:AbstractVector{<:AbstractMatrix{T}}}) where {T}
    D = size(first(first(filter(!isempty, x))), 1)
    S = PeriLab.Data_Manager.SMatrix{D,D,T,D * D}
    return PeriLab.Data_Manager.VectorOfVectors([S[S(v) for v in row] for row in x])
end

function run_perilab(filename, cores, compare, folder_name = ""; silent = true,
                     reload = false, compare_csv = false)
    if cores == 1
        PeriLab.run(filename * ".yaml"; silent = silent, reload = reload)
    else
        fn = """import PeriLab; PeriLab.run(""" *
             '"' *
             filename *
             """.yaml"; silent = true)"""
        command = `$(Base.julia_cmd()) -e "$(fn)"`
        p = run(ignorestatus(`$(mpiexec()) -n $cores $command`))
        @test success(p)
        # mpiexec() do exe  # MPI wrapper
        #     cmd = `$exe -n $cores $command`
        #     exit_code = run(cmd).exitcode
        #     @test exit_code == 0
        # end
    end
    compare && compare_results(filename, folder_name, cores; compare_csv = compare_csv)
    compare || rm(filename * ".e"; force = true)
end

"""
    compare_results(filename, folder_name, cores; compare_csv = false, dir = ".")

Compares `<dir>/<filename>.e` (and `.csv`) with `Reference/<filename>.e` and deletes the
result if it matches; a failed comparison keeps it and the exodiff log.
"""
function compare_results(filename, folder_name, cores; compare_csv = false, dir = ".")
    result = joinpath(dir, filename * ".e")
    reference = "./Reference/" * filename * ".e"
    same = cores == 1 ?
           exodiff(result, reference; command_file = folder_name * ".cmd") :
           exodiff(result, reference, ["-p", "-f", folder_name * ".cmd"])
    @test same
    if same
        rm("exodiff.log")
        rm(result)
    else
        mv("exodiff.log", joinpath(dir, filename * "_exodiff.log"), force = true)
    end
    if compare_csv
        result_csv = joinpath(dir, filename * ".csv")
        results = CSV.read(open(result_csv), DataFrame)
        reference_csv = CSV.read(open("./Reference/" * filename * ".csv"), DataFrame)
        for i in 1:size(reference_csv)[2]
            @test results[:, i]≈reference_csv[:, i] atol=1e-15
        end
        rm(result_csv)
    end
end

function run_and_compare(filename1, filename2)
    PeriLab.run(filename1 * ".yaml"; silent = true)
    PeriLab.run(filename2 * ".yaml"; silent = true)
    exo1 = ExodusDatabase(filename1 * ".e", "r")
    exo2 = ExodusDatabase(filename2 * ".e", "r")

    n_steps1 = read_number_of_time_steps(exo1)
    displ_x_1 = read_values(exo1, NodalVariable, n_steps1, 1, "Displacementsx")
    displ_y_1 = read_values(exo1, NodalVariable, n_steps1, 1, "Displacementsy")
    force_x_1 = read_values(exo1, NodalVariable, n_steps1, 1, "Forcesx")
    force_y_1 = read_values(exo1, NodalVariable, n_steps1, 1, "Forcesy")

    n_steps2 = read_number_of_time_steps(exo2)
    displ_x_2 = read_values(exo2, NodalVariable, n_steps2, 1, "Displacementsx")
    displ_y_2 = read_values(exo2, NodalVariable, n_steps2, 1, "Displacementsy")
    force_x_2 = read_values(exo2, NodalVariable, n_steps2, 1, "Forcesx")
    force_y_2 = read_values(exo2, NodalVariable, n_steps2, 1, "Forcesy")

    @test n_steps1 == n_steps2
    @test displ_x_1 == displ_x_2
    @test displ_y_1 == displ_y_2
    @test force_x_1 == force_x_2
    @test force_y_1 == force_y_2

    if n_steps1 == n_steps2 &&
       displ_x_1 == displ_x_2 &&
       displ_y_1 == displ_y_2 &&
       force_x_1 == force_x_2 &&
       force_y_1 == force_y_2
        rm(filename1 * ".e")
        rm(filename2 * ".e")
    end
end

function run_mpi_test(filename, cores, check, folder_name = "")
    command = `$(Base.julia_cmd()) $(folder_name)/$(filename)`

    mpiexec() do exe  # MPI wrapper
        # the ranks' output (banners, tables, testset summaries) only if the run fails
        out = IOBuffer()
        ok = success(pipeline(ignorestatus(`$exe -n $cores $command`); stdout = out,
                              stderr = out))
        ok || print(String(take!(out)))
        @test ok
    end
    if check
        check_test_json(cores)
    end
end

function check_test_json(cores)
    for i in 1:cores
        @testset "core $i" begin
            failed = false
            data = JSON.parse(read("test_results_$(i-1).json", String))
            for testset in keys(data)
                @testset "$testset" begin
                    for test in data[testset]["tests"]
                        @test test
                        if !test
                            failed = true
                        end
                    end
                end
            end
            if !failed
                rm("test_results_$(i-1).json")
            end
        end
    end
end

"""
    typed_section(T, raw)

Converts and validates `raw` as `T` (an `@params` struct or `Dict{String,<@params>}`)
the way the input reader does; aborts on input errors.
"""
function typed_section(T, raw)
    ctx = PeriLab.ParameterSpec.ParseContext()
    value = PeriLab.ParameterSpec.convert_value(T, raw, "test", ctx)
    PeriLab.ParameterSpec.report!(ctx)
    return value
end

"""
    typed_input(sections)

A typed `PeriLabInput` from a minimal valid deck with `sections` merged in.
"""
function typed_input(sections::AbstractDict)
    deck = Dict{String,Any}("Discretization" => Dict{String,Any}("Type" => "Text File",
                                             "Input Mesh File" => "mesh.txt"),
                            "Blocks" => Dict{String,Any}("block_1" =>
                                                 Dict{String,Any}("Block ID" => 1,
                                                                  "Density" => 1.0,
                                                                  "Horizon" => 1.0)),
                            "Models" => Dict{String,Any}(),
                            "Solver" => Dict{String,Any}("Initial Time" => 0.0,
                                             "Final Time" => 1.0,
                                             "Verlet" => Dict{String,Any}()))
    merge!(deck, Dict{String,Any}(string(k) => v for (k, v) in sections))
    input, ctx = PeriLab.InputDeck.read_input(deck)
    PeriLab.ParameterSpec.report!(ctx)
    return input
end

"""
    typed_contact(raw)

The typed `Contact` section from its raw dict; aborts on input errors.
"""
function typed_contact(raw::AbstractDict)
    ctx = PeriLab.ParameterSpec.ParseContext()
    value = PeriLab.InputDeck.parse_contact(Dict{String,Any}(string(k) => v
                                                             for (k, v) in raw),
                                            "Contact", ctx)
    PeriLab.ParameterSpec.report!(ctx)
    return value
end

"""
    typed_block_material(raw; dof)

A `BlockMaterial` from a raw material block (with `"Material Model"`), parsed the
way the input reader does; aborts on input errors.
"""
function typed_block_material(raw::AbstractDict;
                              dof::Int64 = PeriLab.Data_Manager.get_dof())
    ctx = PeriLab.ParameterSpec.ParseContext()
    ctx.node_fields = nothing   # node fields come from Data_Manager; elastic_moduli checks them
    dict = Dict{String,Any}(string(k) => v for (k, v) in raw)
    wb = PeriLab.ParameterSpec.parse_model(:material, dict, "test", ctx;
                                           name_key = "Material Model")
    PeriLab.ParameterSpec.report!(ctx)
    return PeriLab.Solver_Manager.Model_Factory.Material.block_material(wb, dof)
end

"""
    typed_model(category, raw; name_key)

The model of `category` parsed from a raw model block the way the input reader
does (`WithBase` for categories with a base part); aborts on input errors.
"""
function typed_model(category::Symbol, raw::AbstractDict; name_key::String)
    ctx = PeriLab.ParameterSpec.ParseContext()
    model = PeriLab.ParameterSpec.parse_model(category,
                                              Dict{String,Any}(string(k) => v
                                                               for (k, v) in raw),
                                              "test", ctx; name_key = name_key)
    PeriLab.ParameterSpec.report!(ctx)
    return model
end

# licensed models: without a license a deck naming them cannot be validated
PeriLab.ParameterSpec.register_unavailable!(:additive, "Simple")
ut_license_error(e) = endswith(e.message, "requires a license that is not available")
