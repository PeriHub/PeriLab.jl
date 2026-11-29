# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

module Logging_Module
using Logging
using LoggingExtras
using TimerOutputs
using DataFrames
using LibGit2
using PrettyTables
using Dates
using Printf

using ..Data_Manager
using ..PeriLabExceptions: PeriLabError

export init_logging
export get_current_git_info
export get_log_stream

log_file::String = ""
# stderr before silent mode redirected it to the log (`restore_stderr`)
const previous_stderr = Ref{Any}(nothing)
# run statistics for the summary at the end of the log (`write_summary`)
const RUN_STATS = Dict{String,Any}()
# the one handle all log writers share; separate handles would overwrite each other
log_stream::Union{Nothing,IOStream} = nothing

"""
    set_log_file(filename::String, debug::Bool, rank::Int64, size::Int64, output_dir::String = "")

The log file `<deck>_<timestamp>.log`, in `output_dir` if one is given (with the results of
the run), else next to the input deck. Under MPI only rank 0 logs (`""` for the others),
in debug mode every rank (`<deck>_<timestamp>_<size>.<rank>.log`).
"""
function set_log_file(filename::String, debug::Bool, rank::Int64, size::Int64,
                      output_dir::String = "")
    size > 1 && !debug && rank != 0 && return ""
    stem = split(filename, ".yaml")[1]
    isempty(output_dir) || (stem = joinpath(output_dir, basename(stem)))
    stamp = Dates.format(Dates.now(), "yyyy_mm_dd_HH_MM_SS")
    return size > 1 && debug ? "$(stem)_$(stamp)_$size.$rank.log" : "$(stem)_$(stamp).log"
end

"""
    get_log_file()

Get the log file.

# Returns
- `log_file::String`: The log file.
"""
function get_log_file()
    return log_file
end

"""
    print_exception(e::Exception, backtrace = nothing)

Writes an unexpected error, with its backtrace, to the log file; MPI ranks without a
log file write it to stderr. Under MPI the rank is aborted right after, before the error
could be rethrown and printed.
"""
function print_exception(e::Exception, backtrace = nothing)
    message = "[Error] " * sprint(showerror, e, backtrace)
    io = something(log_stream, stderr)
    println(io, message)
    flush(io)
end
"""
    AbortLogger

Forwards every message to `logger`; after an `@error` has been written it throws a
`PeriLabError`, which cancels the simulation. `catch_exceptions` is `false`, otherwise
Julia's logging would swallow the exception.
"""
struct AbortLogger{T<:AbstractLogger} <: AbstractLogger
    logger::T
end
Logging.min_enabled_level(l::AbortLogger) = Logging.min_enabled_level(l.logger)
Logging.shouldlog(l::AbortLogger, args...) = Logging.shouldlog(l.logger, args...)
Logging.catch_exceptions(::AbortLogger) = false
function Logging.handle_message(l::AbortLogger, level, message, args...; kwargs...)
    level == Logging.Warn && (RUN_STATS["warnings"] = get(RUN_STATS, "warnings", 0) + 1)
    Logging.handle_message(l.logger, level, message, args...; kwargs...)
    level >= Logging.Error && throw(PeriLabError("Fatal", string(message)))
end

function get_log_stream(id::Int64)
    try
        return current_logger().logger.loggers[id].logger.stream
    catch
        return nothing
    end
end
# function progress_wrap(f::Function, desc::String)
#     p = ProgressUnknown(desc=desc, spinner=true, color=:blue)
#     channel = Channel() do ch
#         while !isready(ch)
#             next!(p)
#         end
#         finish!(p)
#         take!(ch)
#     end

#     f()

#     put!(channel, 1)
# end

"""
    print_table(data::Matrix)

Print the table.

# Arguments
- `data::Matrix`: The data.
"""
function print_table(data::Matrix)
    highlighters = [
        TextHighlighter((data, i, j) -> i == 1 && j == 1, crayon"bold"),
        TextHighlighter((data, i, j) -> j == 2, crayon"dark_gray")
    ]
    if !Data_Manager.get_silent()
        pretty_table(data;
                     cell_alignment = [(1, 1) => :l],
                     formatters = [fmt__printf("%10.1f", [2])],
                     highlighters = highlighters,
                     show_column_labels = false,
                     table_format = TextTableFormat(; @text__no_vertical_lines,
                                                    horizontal_lines_at_data_rows = [1]))
        stream = Logging_Module.get_log_stream(2)
        if !isnothing(stream)
            pretty_table(stream,
                         data;
                         cell_alignment = [(1, 1) => :l],
                         formatters = [fmt__printf("%10.1f", [2])],
                         highlighters = highlighters,
                         show_column_labels = false,
                         table_format = TextTableFormat(; @text__no_vertical_lines,
                                                        horizontal_lines_at_data_rows = [1]))
        end
    else
        stream = Logging_Module.get_log_stream(1)
        if !isnothing(stream)
            pretty_table(stream,
                         data;
                         cell_alignment = [(1, 1) => :l],
                         formatters = [fmt__printf("%10.1f", [2])],
                         highlighters = highlighters,
                         show_column_labels = false,
                         table_format = TextTableFormat(; @text__no_vertical_lines,
                                                        horizontal_lines_at_data_rows = [1]))
        end
    end
end

"""
    progress_filter(log_args)

Filter progress messages.

# Arguments
- `log_args`: The log arguments.
# Returns
- `true`: If the message is not a progress message.
- `false`: If the message is a progress message.
"""
function progress_filter(log_args)
    if log_args.message isa TimerOutputs.TimerOutput ||
       log_args.message isa DataFrames.DataFrame
        return true
    end
    if log_args.message isa String
        if startswith(log_args.message, "Step:")
            return false
        end
        if startswith(log_args.message, "\n PeriLab version:")
            return false
        end
    end
    return true
end

"""
    init_logging(filename::String, debug::Bool, silent::Bool, rank::Int64, size::Int64, output_dir::String = "")

Initialize the logging; the log file is written to `output_dir` if one is given.

# Arguments
- `filename::String`: The filename.
- `debug::Bool`: If debug is true.
- `silent::Bool`: If silent is true.
- `rank::Int64`: The rank.
- `size::Int64`: The size.
"""
function init_logging(filename::String, debug::Bool, silent::Bool, rank::Int64, size::Int64,
                      output_dir::String = "")
    global log_file, log_stream

    filedirectory = dirname(filename)
    if isempty(filedirectory)
        filedirectory = pwd()
    end
    if !isdir(filedirectory)
        return
    end
    # the log goes into the output folder, which may not exist yet
    if !isempty(output_dir)
        try
            mkpath(output_dir)
        catch
            isdir(output_dir) || (output_dir = "") # another rank may have created it
        end
    end

    log_file = set_log_file(filename, debug, rank, size, output_dir)

    if log_file == ""
        # MPI ranks without their own log file only report errors
        global_logger(AbortLogger(MinLevelLogger(ConsoleLogger(stderr), Logging.Error)))
        return
    end
    # one handle for the file logger, error reports and (silent) stderr, which MPI's
    # abort message also uses
    log_stream = open(log_file, "w")
    if debug
        file_logger = FormatLogger(log_stream) do io, args
            println(io,
                    "[",
                    args.level,
                    "] ",
                    args._module,
                    ", ",
                    args.line,
                    " | ",
                    args.message)
        end
        filtered_logger = ActiveFilteredLogger(progress_filter, ConsoleLogger(stderr))
        demux_logger = TeeLogger(MinLevelLogger(filtered_logger, Logging.Debug),
                                 MinLevelLogger(file_logger, Logging.Debug))
    else
        file_logger = FormatLogger(log_stream) do io, args
            println(io, "[", args.level, "] ", args.message)
        end
        if silent
            previous_stderr[] = stderr
            redirect_stderr(log_stream)
            demux_logger = TeeLogger(MinLevelLogger(file_logger, Logging.Debug))
        else
            filtered_logger = ActiveFilteredLogger(progress_filter, ConsoleLogger(stderr))
            demux_logger = TeeLogger(MinLevelLogger(filtered_logger, Logging.Info),
                                     MinLevelLogger(file_logger, Logging.Debug))
        end
    end
    global_logger(AbortLogger(demux_logger))
end

"Ends the redirection of stderr to the log of a silent run, so the summary stays last."
function restore_stderr()
    isnothing(previous_stderr[]) && return
    redirect_stderr(previous_stderr[])
    previous_stderr[] = nothing
end

"Resets the statistics of `write_summary` at the start of a run."
function reset_run_stats!()
    empty!(RUN_STATS)
    merge!(RUN_STATS,
           Dict{String,Any}("warnings" => 0, "steps" => 0, "dt_min" => Inf,
                            "dt_max" => 0.0, "nodes" => 0))
end

"Counts a computed time step of size `dt` (`write_summary`)."
function count_step!(dt::Float64)
    RUN_STATS["steps"] = get(RUN_STATS, "steps", 0) + 1
    RUN_STATS["dt_min"] = min(get(RUN_STATS, "dt_min", Inf), dt)
    RUN_STATS["dt_max"] = max(get(RUN_STATS, "dt_max", 0.0), dt)
end

"""
    git_commit(repo_path)

`<sha>` or `<sha>-dirty` of the PeriLab checkout at `repo_path`; without one (package,
compiled app) the build's `PERILAB_COMMIT` environment variable, else `"unknown"`.
"""
function git_commit(repo_path::AbstractString)
    try
        repo = LibGit2.GitRepo(repo_path)
        sha = string(LibGit2.head_oid(repo))[1:9]
        return LibGit2.isdirty(repo) ? sha * "-dirty" : sha
    catch
        return get(ENV, "PERILAB_COMMIT", "unknown")
    end
end

"""
    write_summary(; status, error, commit, licensed, ranks, runtime, outputs, nan_detected, silent)

Writes the machine-readable run summary as the last lines of the log (and the console
unless `silent`), also after an abort:

    [Summary] status=completed|aborted error="<first error line>"
    [Summary] commit=<sha>[-dirty] licensed_modules=<names> ranks=<n> nodes=<n>
    [Summary] steps=<n> dt_min=<s> dt_max=<s> runtime_s=<s> warnings=<n> nan_detected=false
    [Summary] outputs=<file1>,<file2>
"""
function write_summary(; status::String, error::AbstractString = "", commit::String,
                       licensed::Vector{String}, ranks::Int64, runtime::Float64,
                       outputs::Vector{String}, nan_detected::Bool, silent::Bool)
    isnothing(log_stream) && return # MPI ranks without a log
    s = RUN_STATS
    message = replace(first(split(strip(error), '\n'; limit = 2)), '"' => '\'')
    dt_min = get(s, "dt_min", Inf)
    lines = ["[Summary] status=$status error=\"$message\"",
        "[Summary] commit=$commit licensed_modules=$(join(licensed, ',')) ranks=$ranks nodes=$(get(s, "nodes", 0))",
        @sprintf("[Summary] steps=%d dt_min=%.6e dt_max=%.6e runtime_s=%.1f warnings=%d nan_detected=%s",
                 get(s, "steps", 0), isfinite(dt_min) ? dt_min : 0.0,
                 get(s, "dt_max", 0.0), runtime, get(s, "warnings", 0), nan_detected),
        "[Summary] outputs=$(join(outputs, ','))"]
    for io in (silent ? (log_stream,) : (log_stream, stdout))
        foreach(line -> println(io, line), lines)
        flush(io)
    end
end

function get_current_git_info(repo_path::AbstractString, rank::Int64)
    dirty = false
    info = ""
    qa_vector = ["", ""]

    try
        repo = LibGit2.GitRepo(repo_path)
        head_name = LibGit2.headname(repo)
        head_oid = LibGit2.head_oid(repo)
        dirty = LibGit2.isdirty(repo)
        tag_list = LibGit2.tag_list(repo)

        if head_name == "main"
            info *= "Commit: $(string(head_oid)[1:7])"
            qa_vector[1] = "Commit: $(string(head_oid)[1:7])"
        else
            info *= "Branch: $head_name, Commit: $(string(head_oid)[1:7])"
            qa_vector[1] = "Commit: $(string(head_oid)[1:7])"
            qa_vector[2] = "Branch: $(string(head_name)[1:24])"
        end

        for tag in tag_list
            tag_hash = LibGit2.target(LibGit2.GitObject(repo, tag))
            if tag_hash == head_oid
                info *= ", Tag: $tag"
                qa_vector[1] = "Tag: $tag"
                break
            end
        end

        if dirty
            info *= ", Local changes detected"
            qa_vector[2] = "Local changes detected"
        end

        if rank == 0
            if dirty
                @warn info
            else
                @info info
            end
        end
    catch e
        if isa(e, LibGit2.GitError)
            qa_vector[1] = "Used as package"
        end
    end
    return qa_vector
end
end
