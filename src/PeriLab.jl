# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

"""
	PeriLab

A module for managing and executing peridynamic simulations in PeriLab.

This module provides functionality for running simulations in the PeriLab environment. It includes functions for initializing simulations, processing data, running solvers, and managing results.

## Modules

- `Core/Data_manager.jl`: Data manager module for data management and access.
- `IO/logging.jl`: Module for setting up and managing logging.
- `IO/IO.jl`: Input/output functions for handling data files.
- `Core/Solver/Solver_manager.jl`: Solver control module for managing simulation solvers.

## Dependencies

This module depends on the following external packages and modules:
- `MPI`: Message Passing Interface for distributed computing.
- `Pkg`: Julia's package manager for managing project dependencies.
- `TimerOutputs`: Module for measuring and displaying code execution times.
- `Logging`: Julia's built-in logging framework.
- `ArgParse`: Module for parsing command-line arguments.

## Usage

To run a simulation using PeriLab, you can use the `main()` function, which takes several optional parameters to control the simulation process. You can specify whether the simulation should be a dry run, enable verbose output, enable debugging, and run in silent mode.

For example:
```julia
main("examples/Dogbone/Dogbone.yaml"; output_dir="", dry_run=false, verbose=false, debug=false, silent=false, reload=false)
```
"""

module PeriLab
include("./IO/exceptions.jl")
include("./Support/Parameters/Spec/ParameterSpec.jl")
include("./Support/Parameters/Input/InputDeck.jl")
include("./Core/Data_manager.jl")
include("./Support/Helpers.jl")
include("./Support/Geometry.jl")
include("./IO/logging.jl")
include("./MPI_communication/MPI_communication.jl")
include("./Support/ModuleLoader.jl")
include("./IO/IO.jl")
include("./Core/Solver/Solver_manager.jl")

using MPI
using PrecompileTools: @setup_workload, @compile_workload
using TimerOutputs
using Logging
using ArgParse
using Dates
using LibGit2
using StyledStrings
import JSON
import YAML
import DataStructures

using .Data_Manager
using .PeriLabExceptions: @abort, PeriLabError
import .Logging_Module
import .IO
using .ModuleLoader
using .Solver_Manager
# generators (not exported; `describe` would clash with DataFrames.describe)
using .InputDeck: to_json_schema, describe, generate_parameter_docs, parameter_table

PERILAB_VERSION = "3.1.1"

export main

"""
	print_banner(mpi)

Prints a banner displaying information about the PeriLab application.

This function prints a banner containing details about the PeriLab application, including its name, version, copyright, contact information, and license. It provides a visual introduction to the application.
"""
function print_banner(mpi)
    line = []
    push!(line,
          styled"{bright_blue:PeriLab.                   }{bright_green:d8b} {bright_blue:888               888       }| {bold:Version}: {underline:$PERILAB_VERSION}")
    push!(line,
          styled"{bright_blue:888   Y88b                 }{bright_green:Y8P} {bright_blue:888               888       }| {bold:Copyright}:")
    push!(line,
          styled"{bright_blue:888    888                     888               888       }|  Dr.-Ing. Christian Willberg (https://orcid.org/0000-0003-2433-9183)")
    push!(line,
          styled"{bright_blue:888   d88P .d88b.  888d888 888 888       8888b.  88888b.   }|  M.Sc. Jan-Timo Hesse (https://orcid.org/0000-0002-3006-1520)")
    push!(line,
          styled"{bright_blue:8888888P\" d8P  Y8b 888P\"   888 888          \"88b 888 \"88b  }| {bold:Contact}: christian.willberg@h2.de, jan-timo.hesse@dlr.de")
    push!(line,
          styled"{bright_blue:888       88888888 888     888 888      .d888888 888  888  }| {bold:GitHub}: https://github.com/PeriHub/PeriLab.jl")
    push!(line,
          styled"{bright_blue:888       Y8b.     888     888 888      888  888 888 d88P  }| {bold:DOI}: 10.1016/j.softx.2024.101700")
    push!(line,
          styled"{bright_blue:888        \"Y8888  888     888 88888888 \"Y888888 88888P\"   }| {bold:License}: BSD-3-Clause")

    num_of_chars = 0
    for l in line
        num_of_chars = max(num_of_chars, length(l) - displaysize(stdout)[2])
    end
    for l in line
        if num_of_chars == 0 || mpi
            println(l)
        else
            println(split(l, "|")[1][1:(end - num_of_chars)] * "|" * split(l, "|")[2])
        end
    end
end

"""
	parse_commandline()

Parse command-line arguments using the ArgParse package.

This function sets up argument parsing options for various command-line arguments and returns the parsed arguments as a dictionary.

## Arguments

None.

## Returns

- `Dict{String, Any}`: A dictionary containing the parsed command-line arguments.

## Command-Line Arguments

- `--dry_run`: If provided, it stores `true` in the dictionary.
- `--output_dir` or `-o`: If provided, it stores `true` in the dictionary.
- `--verbose` or `-v`: If provided, it stores `true` in the dictionary.
- `--debug` or `-d`: If provided, it stores `true` in the dictionary.
- `--silent` or `-s`: If provided, it stores `true` in the dictionary.
- `--reload` or `-r`: If provided, it stores `true` in the dictionary.
- `filename`: A required argument that stores the provided filename in the dictionary.

## Usage

```julia
parsed_args = parse_commandline()
```
"""

function parse_commandline(ARGS)
    s = ArgParseSettings()

    @add_arg_table! s begin
        "--dry_run"
        help = "dry_run"
        action = :store_true
        "--output_dir", "-o"
        help = "output_dir"
        arg_type = String
        default = ""
        "--examples", "-e"
        help = "examples"
        action = :store_true
        "--verbose", "-v"
        help = "verbose"
        action = :store_true
        "--debug", "-d"
        help = "debug"
        action = :store_true
        "--silent", "-s"
        help = "silent"
        action = :store_true
        "--reload", "-r"
        help = "reload"
        action = :store_true
        "--no_strict"
        help = "report unknown input keys as warnings instead of errors"
        action = :store_true
        "--json_schema"
        help = "print the JSON Schema of the input deck (all parameters, also of loaded licensed models) and exit"
        action = :store_true
        "--version"
        help = "print the PeriLab version, commit and loaded licensed modules and exit"
        action = :store_true
        "--inspect"
        help = "print facts about a toolpath program (layers, path length, print time, paths) as JSON and exit"
        arg_type = String
        "--type"
        help = "toolpath type for --inspect: Gcode, Kuka or Sinumerik"
        arg_type = String
        default = "Gcode"
        "--start_command"
        help = "Start Command for --inspect (as in the Gcode section)"
        arg_type = String
        "--stop_command"
        help = "Stop Command for --inspect"
        arg_type = String
        "--end_command"
        help = "End Command for --inspect"
        arg_type = String
        "filenames"
        nargs = '*'
        help = "filenames"
        #required = true
    end

    return parse_args(ARGS, s)
end

"""
	print_json_schema(io::Base.IO = stdout)

Write the JSON Schema of the input deck (`to_json_schema(PeriLabInput)`) to `io`.
Used by `PeriLab --json_schema` and the API's `GET /schema`.
"""
function print_json_schema(io::Base.IO = stdout)
    JSON.json(io, to_json_schema(InputDeck.PeriLabInput))
    println(io)
end

"""
    inspect_toolpath(path, type; start_command, stop_command, end_command)

Facts about the toolpath program `path` of `type` (`Gcode`, licensed `Kuka`, `Sinumerik`) without meshing,
see `Gcode_Mesh.inspect_toolpath`. Used by `PeriLab --inspect` and the API's `POST /inspect`.
"""
function inspect_toolpath(path, type; kwargs...)
    IO.Mesh_Import.inspect_toolpath(path, type;
                                    kwargs...)
end

"Writes `inspect_toolpath(path, type; kwargs...)` to `io` as one JSON line."
function print_inspect(io::Base.IO, path, type; kwargs...)
    JSON.json(io, inspect_toolpath(path, type; kwargs...))
    println(io)
end

"Loads the licensed models (if a license is configured) and returns their module names."
function load_licensed_models()
    MF = Solver_Manager.Model_Factory
    modules = vcat(MF.Additive.load_licensed_models(), MF.Thermal.load_licensed_models())
    return unique(String[m isa AbstractDict ? string(get(m, "Module Name", m)) : string(m)
                         for m in modules])
end

"Names of the licensed modules loaded so far."
function loaded_licensed_models()
    MF = Solver_Manager.Model_Factory
    return unique(String[m isa AbstractDict ? string(get(m, "Module Name", m)) : string(m)
                         for m in vcat(MF.Additive.licensed, MF.Thermal.licensed)])
end

"""
	parameter_schema()

All parameters of the input deck as one JSON Schema document (a `Dict`): keys, types,
defaults, allowed values, `x-perilab-when` dependencies and descriptions of the models
(also of the licensed models, which are loaded first), solvers, compute classes,
discretization and outputs. `PeriLab --json_schema` prints it.
"""
function parameter_schema()
    load_licensed_models()
    # invokelatest: the licensed models define their types and methods at runtime
    return Base.invokelatest(to_json_schema, InputDeck.PeriLabInput)
end

"""
	version_info()

`(line, license_error)`: `line` is `PeriLab <version> commit=<sha>[-dirty] licensed_modules=<names>`,
after loading the licensed modules (`PeriLab --version`). A failed license check leaves
`licensed_modules` empty and returns its message as `license_error` (else `nothing`), so the
version and commit are reported without the license server.
"""
function version_info()
    licensed, license_error = try
        load_licensed_models(), nothing
    catch e
        String[], e isa PeriLabError ? string(e.msg) : sprint(showerror, e)
    end
    line = "PeriLab $PERILAB_VERSION commit=$(Logging_Module.git_commit(joinpath(@__DIR__, ".."))) licensed_modules=$(join(licensed, ','))"
    return line, license_error
end

"""
	main()

Entry point for the PeriLab application.

This function serves as the entry point for the PeriLab application. It calls the core `run` function with the provided arguments.
"""
function (@main)(ARGS)
    parsed_args = parse_commandline(ARGS)
    if parsed_args["version"]
        line, license_error = version_info()
        println(line)
        isnothing(license_error) && return 0
        println(stderr, "license_error: ", replace(license_error, '\n' => ' '))
        return 1
    end
    if parsed_args["json_schema"]
        JSON.json(stdout, parameter_schema())
        println()
        return 0
    end
    if !isnothing(parsed_args["inspect"])
        try
            print_inspect(stdout, parsed_args["inspect"], parsed_args["type"];
                          start_command = parsed_args["start_command"],
                          stop_command = parsed_args["stop_command"],
                          end_command = parsed_args["end_command"])
        catch e
            println(stderr, sprint(showerror, e))
            return 1
        end
        return 0
    end
    MPI.Initialized() || MPI.Init()
    comm = MPI.COMM_WORLD
    rank = MPI.Comm_rank(comm)
    if rank == 0
        if parsed_args["examples"]
            get_examples()
            return 0
        end
        if length(parsed_args["filenames"]) == 0
            @error "Please provide at least one filename, f.e. 'PeriLab example.yaml'"
            return 1
        end
    end
    MPI.Barrier(comm)
    exit_code = 0
    for filename in parsed_args["filenames"]
        exit_code |= run(filename;
                         output_dir = parsed_args["output_dir"],
                         dry_run = parsed_args["dry_run"],
                         verbose = parsed_args["verbose"],
                         debug = parsed_args["debug"],
                         silent = parsed_args["silent"],
                         reload = parsed_args["reload"],
                         no_strict = parsed_args["no_strict"])
    end
    # MPI.Finalize()
    return exit_code
end

"""
    example_manifest()

The examples offered by `PeriLab -e`, as listed in `examples/examples.yaml` (name => entry, in
file order). An entry has a `description`, optionally a `path` (folder relative to the package,
default `examples/<name>`) and a `prepare` script, see the comments in the file.
"""
function example_manifest()
    file = joinpath(pkgdir(PeriLab), "examples", "examples.yaml")
    return YAML.load_file(file; dicttype = DataStructures.OrderedDict{String,Any})
end

function example_dir(name, entry)
    joinpath(pkgdir(PeriLab), get(entry, "path", joinpath("examples", name)))
end

# files of an example folder that are not copied for the user
function skip_example_file(file)
    file == "Reference" ||
        occursin(r"\.(cmd|license|log|csv)$|\.e(\.\d+)*$|^test_.*\.jl$", file)
end

"""
    copy_example(name, dest = joinpath(pwd(), "examples"))

Copies the example `name` of `example_manifest()` into `dest/name`, without reference results
and test files, and runs its `prepare` script there (e.g. to write the mesh). Returns the folder.
"""
function copy_example(name::String, dest::String = joinpath(pwd(), "examples"))
    entry = example_manifest()[name]
    target = mkpath(joinpath(dest, name))
    source = example_dir(name, entry)
    for file in readdir(source)
        skip_example_file(file) && continue
        cp(joinpath(source, file), joinpath(target, file); force = true)
    end
    if haskey(entry, "prepare")
        Base.run(Cmd(`$(Base.julia_cmd()) --startup-file=no $(entry["prepare"])`;
                     dir = target))
    end
    return target
end

"""
    get_examples()

Asks for one of the examples of `example_manifest()` and copies it into `./examples`.
"""
function get_examples()
    manifest = example_manifest()
    names = collect(keys(manifest))
    width = maximum(length, names) + 2
    while true
        println("\nWhich example would you like to try?")
        for (i, name) in enumerate(names)
            println(lpad(i, 3), ". ", rpad(name, width), manifest[name]["description"])
        end
        println(lpad(length(names) + 1, 3), ". Quit")
        print("Your choice [1-$(length(names) + 1)]: ")
        choice = tryparse(Int, readline())
        if choice === nothing || !(1 <= choice <= length(names) + 1)
            println("Please enter a number between 1 and $(length(names) + 1).")
            continue
        end
        choice == length(names) + 1 && return nothing
        name = names[choice]
        target = copy_example(name)
        decks = filter(endswith(".yaml"), readdir(target))
        println("Example copied, run it with 'PeriLab ",
                joinpath(relpath(target), isempty(decks) ? "<deck>.yaml" : first(decks)),
                "'.")
        return target
    end
end

"""
    post_process(input, result_files, output_dir, merged)

Lets the licensed additive and thermal modules post-process the finished results (e.g.
reports). `merged`: the Exodus files were merged from MPI ranks into `output_dir`. A failure
only warns, separately for additive and thermal; the simulation itself is finished.
"""
function post_process(input, result_files, output_dir, merged::Bool)
    paths = [merged ? joinpath(output_dir, split(basename(f["filename"]), ".")[1] * ".e") :
             f["filename"]
             for f in result_files if f["type"] == "Exodus"]
    MF = Solver_Manager.Model_Factory
    for factory in (MF.Additive, MF.Thermal)
        try
            factory.post_process_licensed(input, paths)
        catch e
            @warn "Post processing of the licensed $(nameof(factory)) models failed" exception = e
        end
    end
end

"""
    dry_run_estimate(solver_run, solver_context)

Estimates runtime and output size of a solver step from a few steps: an untimed
warm-up step (compilation), 2 steps that write every step to measure the size and
write time of one output per file, and 10 timed steps without output. The file
size before these steps (header, mesh, initial output) is counted once, each output
`(nsteps + 1) / output frequency` times (a solver run of `nsteps` steps has `nsteps + 1`
iterations). The runtime is that of the first steps; models whose cost changes during
the run (e.g. additive printing activating nodes) can take longer.
"""
function dry_run_estimate(solver_run, solver_context)
    nsteps = solver_run.time.nsteps
    steps(n) = Solver_Manager.solver(Solver_Manager.with_steps(solver_run, n),
                                     solver_context)
    output_frequency = Data_Manager.get_output_frequency()
    frequencies = [o["Output Frequency"] for o in output_frequency]
    sizes_before = [filesize(f["filename"]) for f in solver_context.result_files]

    # write every step: warm-up (compilation), then size and time of one output
    set_frequency(f) = foreach(o -> (o["Output Frequency"] = f; o["Counter"] = 0),
                               output_frequency)
    set_frequency(1)
    steps(1)
    sizes = [filesize(f["filename"]) for f in solver_context.result_files]
    measured = 2
    elapsed = @elapsed result_files = steps(measured)
    per_output = ([filesize(f["filename"]) for f in result_files] .- sizes) ./
                 (measured + 1)
    step_and_write_time = elapsed / (measured + 1)

    # steps without output
    set_frequency(typemax(Int64))
    timed = min(10, nsteps)
    elapsed = @elapsed @timeit "Solver" steps(timed)
    step_time = elapsed / (timed + 1)
    write_time = max(step_and_write_time - step_time, 0.0)
    foreach(((o, f),) -> (o["Output Frequency"] = f; o["Counter"] = 0),
            zip(output_frequency, frequencies))

    outputs = (nsteps + 1) ./ frequencies
    share = sum(per_output) > 0 ? per_output ./ sum(per_output) :
            fill(1 / length(per_output), length(per_output))
    runtime = step_time * (nsteps + 1) + write_time * sum(share .* outputs)
    @info "Estimated runtime: " * string(runtime) * " [s]"
    @info "Estimated filesize: " * string(sum(sizes_before .+ per_output .* outputs)) *
          " [b]"
    return result_files
end

"""
	main(filename::String, output_dir::String="", dry_run::Bool=false, verbose::Bool=false, debug::Bool=false, silent::Bool=false, reload::Bool=false)

Entry point for the PeriLab application.

This function serves as the entry point for the PeriLab application. It calls the core `main` function with the provided arguments.

# Arguments
- `filename::String`: The filename of the input file.
- `output_dir::String`: The output directory.
- `dry_run::Bool=false`: Whether to run in dry-run mode.
- `verbose::Bool=false`: Whether to run in verbose mode.
- `debug::Bool=false`: Whether to run in debug mode.
- `silent::Bool=false`: Whether to run in silent mode.
- `reload::Bool=false`: Whether to reload the input file.
- `no_strict::Bool=false`: Report unknown input keys as warnings instead of errors.
"""
function run(filename::String;
             output_dir::String = "",
             dry_run::Bool = false,
             verbose::Bool = false,
             debug::Bool = false,
             silent::Bool = false,
             reload::Bool = false,
             no_strict::Bool = false)
    reset_timer!()
    t0 = time()
    exit_code = 0
    error_message = ""
    unexpected = nothing
    Logging_Module.reset_run_stats!()
    Helpers.NAN_DETECTED[] = false
    previous_logger = global_logger()
    @timeit "PeriLab" begin
        if !MPI.Initialized()
            MPI.Init()
        end
        comm = MPI.COMM_WORLD
        rank = MPI.Comm_rank(comm)
        size = MPI.Comm_size(comm)

        result_files = nothing
        outputs = nothing
        input = nothing
        try
            # atexit(() -> cleanup(comm))
            if silent && debug
                @warn "Silent and debug mode currently cannot be used at the same time."
                silent = false
            end
            Logging_Module.init_logging(filename, debug, silent, rank, size, output_dir)

            if rank == 0
                if !silent
                    print_banner(size > 1)
                end
                @info "\n PeriLab version: $PERILAB_VERSION\n Copyright: Dr.-Ing. Christian Willberg, M.Sc. Jan-Timo Hesse\n Contact: christian.willberg@dlr.de, jan-timo.hesse@dlr.de\n GitHub: https://github.com/PeriHub/PeriLab.jl\n DOI: 10.1016/j.softx.2024.101700\n License: BSD-3-Clause\n ---------------------------------------------------------------\n"
                @info Dates.format(Dates.now(), "yyyy-mm-dd HH:MM:SS")
            end

            qa_vector = Logging_Module.get_current_git_info(joinpath(@__DIR__,
                                                                     ".."), rank)

            if rank == 0
                if size > 1
                    @info "MPI: Running on " * string(size) * " processes"
                end
            end

            ################################
            filedirectory = dirname(filename)
            if output_dir != ""
                if !isdir(output_dir)
                    try
                        mkpath(output_dir)
                    catch
                        @abort "Could not create output directory"
                    end
                end
            else
                output_dir = filedirectory
            end

            Data_Manager.initialize_data()
            if reload
                @info "Reloading from checkpoint"
                Data_Manager.read_checkpoint!(output_dir, rank)
            end

            Data_Manager.set_silent(silent)
            Data_Manager.set_verbose(verbose)
            # licensed models register their parameters before the input deck is read;
            # only decks with additive models contact the license server. The deck is
            # parsed once; a missing or non-yaml file is reported by read_input_deck
            raw_deck = isfile(filename) && occursin("yaml", filename) ?
                       IO.read_input(filename) : nothing
            Solver_Manager.Model_Factory.Additive.load_licensed_models(raw_deck)
            Solver_Manager.Model_Factory.Thermal.load_licensed_models(raw_deck)
            @timeit "IO.initialize_data" input,
                                         steps=IO.initialize_data(filename,
                                                                  filedirectory,
                                                                  comm;
                                                                  no_strict = no_strict,
                                                                  raw_deck = raw_deck)
            Data_Manager.set_max_step(steps[end])
            for step_id in steps
                # MPI.Barrier(comm)
                if step_id != -1
                    if !silent
                        println() # Add vertical space
                    end
                    @info "────── Step: $(string(step_id)) of $(string(length(steps))) ──────"
                end
                Data_Manager.set_cancel(false)
                Data_Manager.set_step(step_id)
                @info "Init Solver"
                @timeit "IO.init orientations" IO.init_orientations(input.sections.blocks)
                @timeit "Solver_Manager.init" block_nodes,
                                              bcs,
                                              solver_run=Solver_Manager.init(input,
                                                                             step_id)
                if Data_Manager.get_current_time() >= solver_run.time.final_time
                    @info "Step " * string(step_id) * " skipped."
                    continue
                end
                if Data_Manager.get_current_time() < solver_run.time.initial_time
                    @info "Initial time not reached. Skipping step " * string(step_id)
                    continue
                end

                IO.show_block_summary(solver_run.models,
                                      input.sections.blocks,
                                      Logging_Module.get_log_file(),
                                      silent,
                                      comm)
                IO.show_mpi_summary(Logging_Module.get_log_file(),
                                    silent,
                                    comm)
                @debug "Init write results"
                reuse = solver_run.time.initial_time != 0.0
                if step_id <= 1
                    @timeit "IO.init_write_results" result_files,
                                                    outputs=IO.init_write_results(input,
                                                                                  output_dir,
                                                                                  filedirectory,
                                                                                  PERILAB_VERSION,
                                                                                  qa_vector,
                                                                                  reuse)
                end
                IO.set_output_frequency(input,
                                        solver_run.time.nsteps,
                                        step_id, reuse)
                if verbose
                    fields = Data_Manager.get_all_field_keys()
                    @info "Found " * string(length(fields)) * " Fields"
                    @info sort(fields)
                end
                solver_context = Solver_Manager.SolverContext(block_nodes, bcs, outputs,
                                                              result_files,
                                                              IO.write_results,
                                                              silent,
                                                              (nsteps, dt,
                                                               fallback_dt) -> IO.set_fallback_output_frequency(input,
                                                                                                                nsteps,
                                                                                                                step_id,
                                                                                                                dt,
                                                                                                                fallback_dt))
                if dry_run
                    result_files = dry_run_estimate(solver_run, solver_context)
                else
                    @timeit "Solver_Manager.solver" result_files=Solver_Manager.solver(solver_run,
                                                                                       solver_context)
                end
                if reload
                    @info "Writing checkpoint"
                    @timeit "Data_Manager.write_checkpoint" Data_Manager.write_checkpoint(output_dir,
                                                                                          rank)
                end
            end

        catch e
            exit_code = 1
            # an @abort inside a Threads.@threads loop arrives wrapped
            e isa CompositeException && (e = first(e.exceptions))
            e isa TaskFailedException && (e = e.task.exception)
            error_message = e isa PeriLabError ? string(e.msg) :
                            e isa InterruptException ? "interrupted" : sprint(showerror, e)
            if e isa InterruptException
                @info "PeriLab was interrupted"
            elseif !isa(e, PeriLabError)
                Logging_Module.print_exception(e, catch_backtrace())
                # thrown again after the summary is written
                unexpected = e
            end
        finally
            if !isnothing(result_files)
                @debug "Close result files"
                IO.close_result_files(result_files, outputs)
            end
            # ponytail: the other ranks may be stuck in a collective, so no merge after an error
            if size > 1 && exit_code != 0
                write_summary(exit_code, error_message, size, t0, result_files, output_dir,
                              false)
                # the abort ends the process at once; buffered error messages would be lost
                flush(stderr)
                MPI.Abort(comm, exit_code)
            end
            if !isnothing(result_files)
                # all ranks must have closed their files before rank 0 merges them
                size > 1 && MPI.Barrier(comm)
                if size > 1 && rank == 0
                    IO.merge_exodus_files(result_files, output_dir)
                end
                MPI.Barrier(comm)
                if (size > 1 && !debug && !reload) || dry_run
                    IO.delete_files(result_files, output_dir)
                end
                if exit_code == 0 && !dry_run && rank == 0
                    post_process(input, result_files, output_dir, size > 1)
                end
            end
        end
    end
    if verbose
        to = TimerOutputs.get_defaulttimer()
        TimerOutputs.complement!(to)
        @info to
        reset_timer!(to)
    end
    @info Dates.format(Dates.now(), "yyyy-mm-dd HH:MM:SS")
    @info "PeriLab finished in $(ceil(time() - t0))s"
    # a dry run deletes its results
    write_summary(exit_code, error_message, MPI.Comm_size(MPI.COMM_WORLD), t0,
                  dry_run ? nothing : result_files, output_dir,
                  MPI.Comm_size(MPI.COMM_WORLD) > 1)
    Logging_Module.restore_stderr()
    global_logger(previous_logger)
    isnothing(unexpected) || throw(unexpected)
    return exit_code
end

"""
    write_summary(exit_code, error_message, ranks, t0, result_files, output_dir, merged)

The `[Summary]` lines at the end of the log (`Logging_Module.write_summary`); the result
files are the merged Exodus files in `output_dir` if `merged`.
"""
function write_summary(exit_code, error_message, ranks, t0, result_files, output_dir,
                       merged::Bool)
    outputs = String[]
    for f in something(result_files, Dict[])
        push!(outputs,
              merged && f["type"] == "Exodus" ?
              joinpath(output_dir, split(basename(f["filename"]), ".")[1] * ".e") :
              f["filename"])
    end
    Logging_Module.write_summary(; status = exit_code == 0 ? "completed" : "aborted",
                                 error = error_message,
                                 commit = Logging_Module.git_commit(joinpath(@__DIR__,
                                                                             "..")),
                                 licensed = loaded_licensed_models(), ranks = ranks,
                                 runtime = time() - t0, outputs = outputs,
                                 nan_detected = Helpers.NAN_DETECTED[])
end

# Calls the `__init__` of every submodule of `m` (registration only, so running it again at
# load time is harmless).
function init_submodules(m::Module, seen = Set{Module}())
    for name in names(m; all = true)
        sub = isdefined(m, name) ? getfield(m, name) : nothing
        (sub isa Module && parentmodule(sub) === m && sub !== m && !(sub in seen)) ||
            continue
        push!(seen, sub)
        isdefined(sub, :__init__) && sub.__init__()
        init_submodules(sub, seen)
    end
end

# Precompile workload: runs `main` on two tiny decks (2D PD Solid Elastic + Critical Energy with
# Exodus/CSV output, 3D Correspondence Elastic) and inspects a tiny G-code, so that the entry
# point, the Verlet loop, the common models and --inspect are in the package image instead of compiled in every process (each MPI rank,
# every API call). Neither deck loads licensed models. Developers switch it off locally with
#   using PrecompileTools; PrecompileTools.Preferences.set_preferences!(PeriLab, "precompile_workload" => false; force = true)
# (LocalPreferences.toml, git-ignored).
@setup_workload begin
    decks = [joinpath(@__DIR__, "precompile", deck)
             for deck in ("small_2d.yaml", "correspondence_3d.yaml")]
    # precompiled by an MPI rank: its launcher variables (PMI_FD, ...) are inherited, but the
    # connection belongs to the rank, so MPI.Init would wait for it forever
    foreach(name -> delete!(ENV, name),
            filter(startswith(r"PMI|HYDI_|MPI_LOCAL|OMPI_|PRTE_"), collect(keys(ENV))))
    @compile_workload begin
        # models and solvers register in their __init__, which precompilation does not run
        init_submodules(PeriLab)
        mktempdir() do dir
            for deck in decks
                # a failing workload would silently precompile nothing
                main(["-s", "-o", dir, deck]) == 0 && continue
                logs = filter(endswith(".log"), readdir(dir; join = true))
                error("precompile workload $(basename(deck)) failed:\n" *
                      (isempty(logs) ? "no log" : read(last(logs), String)))
            end
        end
        # the API's POST /inspect starts a process each time: compiled, it took 10 s instead of 0.05 s
        redirect_stdout(devnull) do
            main([
                     "--inspect=$(joinpath(@__DIR__, "precompile", "toolpath.gcode"))",
                     "--type=Gcode"
                 ])
        end == 0 || error("precompile workload toolpath.gcode failed")
        # no simulation state in the package image
        Data_Manager.initialize_data()
    end
end

end # module
