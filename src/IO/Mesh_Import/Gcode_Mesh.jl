# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause
"""
    Gcode_Mesh

Gcode mesh importer. Parses a Gcode file and simulates the additive printing
process to build the peridynamic mesh. The Gcode parsing logic is taken from the
MIT licensed GcodeParser.jl project (https://github.com/janvorisek/GcodeParser.jl).
"""
module Gcode_Mesh

using LinearAlgebra
using Statistics: median
using Rotations
using CSV, DataFrames
using ...IO: csv_reader
using NearestNeighbors
using ....Helpers: sub_in_place!, normalize_in_place!, progress_bar
using ....Data_Manager
using ....PeriLabExceptions: @abort
using ....InputDeck: PeriLabInput, gcode_block_ids

export mesh_import_name
export read_mesh
export inspect_toolpath

"""
    mesh_import_name()

Gives the mesh importer name. It is needed for comparison with the yaml input deck.

# Returns
- `name::String`: The name of the mesh importer.
"""
function mesh_import_name()
    return "Gcode"
end

function distance_along_line(dir::Vector{Float64}, point_diff::Vector{Float64})
    # Calculate the distance from the point to the line segment
    return dot(point_diff, dir) / dot(dir, dir)
end

"""
    stripComments(line::String)::String

Return a copy of string `line` with stripped comments inside parentheses and all characters after a semicolon.

This function also removes whitespace as it it not needed for further parsing.

# Examples
```julia-repl
julia> stripComments("G92 (G10(aaa)))) ((comment)G) Z0.2 ; this is a comment")
"G92Z0.2"
```
"""
function stripComments(line::String)::String
    re1 = r"\(.*\)"    # Remove anything inside the outer parentheses
    re2 = r"[^:]\;.*"  # Remove anything after a semi-colon to the end of the line, including preceding spaces

    line = replace(line, re1 => s"")
    line = replace(line, re2 => s"")
    line = filter(x -> !isspace(x), line) # Remove whitespace

    return line
end

"""
    parseLine(line::String, returnPair::Bool = true)::Array{Union{String,Pair{String,String}},1}

Parse a single line of g-code and return an array of `Pair{String,String}` or an array of `String` containing the parsed commands.

The first command usually defines what to do (ie. `G01` - linear interpolation) and following commands are the arguments (ie. `X 14.312`);

# Examples
```julia-repl
julia> parseLine("G10 X5.Y3. E6.")
4-element Array{Union{Pair{String,String}, String},1}:
 "G" => "10"
 "X" => "5."
 "Y" => "3."
 "E" => "6."
```

Return array of strings
```julia-repl
julia> parseLine("G10 X5.Y3. E6.", false)
4-element Array{Union{Pair{String,String}, String},1}:
 "G10"
 "X5."
 "Y3."
 "E6."
```
"""
function parseLine(line::String,
                   returnPair::Bool = true)::Array{Union{String,Pair{String,String}},1}
    line = stripComments(line)

    # Match commands
    gcode_regex = r"/(%.*)|({.*)|((?:\$\$)|(?:\$[a-zA-Z0-9#]*))|([a-zA-Z][0-9\+\-\.]+)|(\*[0-9]+)/igm"

    # array of matched strings
    matches = collect(String(m.match) for m in eachmatch(gcode_regex, line))

    if returnPair
        return collect(first(m, 1) => last(m, length(m) - 1) for m in matches)
    end

    return matches
end

function parseFile(path::String, callbacks::Dict{String,Function}, dataObject, silent)
    lines = readlines(path)
    iter = progress_bar(0, length(lines) - 1, silent)
    for i in iter
        x = lines[i]
        # 1-based line of the file, as shown in an editor (Source_Line of the mesh)
        dataObject === nothing || (dataObject["line"] = i)
        if occursin(";", x)
            if occursin(";WIDTH:", x) # slicer strand width (PrusaSlicer, OrcaSlicer, ...)
                dataObject === nothing ||
                    (dataObject["strand_width"] = tryparse(Float64, split(x, ":")[2]))
                continue
            elseif occursin(";Z:", x)
                command = "new_layer"
                z = parse(Float64, split(x, ":")[2])
                callbacks[command](dataObject, z)
                continue
            else
                command = strip(x[2:end])
            end
            if haskey(callbacks, command)
                if dataObject === nothing
                    callbacks[command]()
                else
                    callbacks[command](dataObject)
                end
            end
        else
            cmds = parseLine(x)
            if length(cmds) == 0
                continue
            end

            letter = cmds[1].first
            dataObject === nothing || lowercase(letter) != "g" ||
                (dataObject["g_words"] = get(dataObject, "g_words", 0) + 1)
            # Words that are only ever *parameters* to a motion command, never
            # commands themselves. A line consisting only of these (e.g. "B0
            # C0" right after a G1 move, common in modal g-code that doesn't
            # repeat the G-word on every line) reuses the last motion mode.
            axis_only_letters = ("x", "y", "z", "i", "j", "k", "r", "f", "e",
                                 "a", "b", "c", "u", "v", "w", "s", "p")
            if dataObject !== nothing && lowercase(letter) in axis_only_letters
                command = get(dataObject, "motion_mode", "G0")
            else
                number = cmds[1].second
                if startswith(number, "0")
                    number = string(parse(Int, number))
                end
                command = "$letter$number"
            end
            if haskey(callbacks, command)
                if dataObject === nothing
                    callbacks[command](cmds)
                else
                    callbacks[command](cmds, dataObject)
                    if command in ("G0", "G1", "G2", "G3")
                        dataObject["motion_mode"] = command
                    end
                end
            end
        end
    end
end

function write_mesh(gcode_file, commands_dict,
                    silent = false, pd_mesh = Dict(); record = nothing)

    # create any data object
    # it will be passed as a second parameter to your callbacks
    # here simple dictionary is used to store information during the print
    myPrinter = Dict{String,Any}()
    myPrinter["positioning"] = "absolute"
    myPrinter["x"] = 0.0
    myPrinter["y"] = 0.0
    myPrinter["previous_x"] = 0.0
    myPrinter["previous_y"] = 0.0
    myPrinter["previous_z"] = 0.0
    myPrinter["z"] = 0.0
    myPrinter["b"] = 0.0
    myPrinter["c"] = 0.0
    myPrinter["f"] = 0.0
    myPrinter["e"] = 0.0
    myPrinter["motion_mode"] = "G0"
    myPrinter["filamentUsage"] = 0.0 # store total filament usage (printed length of filament)
    myPrinter["distanceMoved"] = 0.0 # store total distance moved
    myPrinter["time"] = 0.0
    myPrinter["previous_time"] = 0.0
    myPrinter["previous_extruding"] = false
    myPrinter["relevant_component"] = true
    myPrinter["x_min"] = 1.e100
    myPrinter["x_max"] = 0.0
    myPrinter["y_min"] = 1.e100
    myPrinter["y_max"] = 0.0
    myPrinter["pd_mesh"] = pd_mesh
    myPrinter["layers"] = []
    myPrinter["finsihed"] = false
    myPrinter["layer_points"] = Vector{Float64}[]
    myPrinter["up_vector"] = [0, 0, 1]
    # record(dataobject, sx, sy, sz, ex, ey, ez) gets the printed segments instead of the mesh
    myPrinter["record"] = record
    myPrinter["strand_width"] = nothing

    # Setup a dictionary of callbacks for specified commands
    callbacks = Dict{String,Function}()
    callbacks["G0"] = move # just move the printhead
    callbacks["G1"] = linear  # move the printhead linear
    callbacks["G2"] = arc_cw   # clockwise arc with extrusion
    callbacks["G3"] = arc_ccw  # counter-clockwise arc with extrusion
    callbacks["G4"] = dwell
    callbacks["new_layer"] = new_layer

    if !isnothing(commands_dict["Start"])
        for command in split(commands_dict["Start"], ",")
            callbacks[command] = switch_on
        end
        myPrinter["relevant_component"] = false
    end
    if !isnothing(commands_dict["Stop"])
        for command in split(commands_dict["Stop"], ",")
            callbacks[command] = switch_off
        end
    end
    if !isnothing(commands_dict["End"])
        callbacks[commands_dict["End"]] = finished
    end

    # watch out for relative and absolute positioning
    callbacks["G90"] = (cmds, dataobject) -> dataobject["positioning"] = "absolute"
    callbacks["G91"] = (cmds, dataobject) -> dataobject["positioning"] = "relative"

    # parse g-code file and simulate print using our own callbacks and data object
    parseFile(gcode_file, callbacks, myPrinter, silent)

    return myPrinter
end

# ---------------------------------------------------------------------------
# Shared axis / feedrate / extrusion resolution
# ---------------------------------------------------------------------------

"""
    resolve_axis!(dataobject, cmds, axis::String)

Parse `axis` (one of "x","y","z","b","c") from `cmds` if present and update
`dataobject[axis]` according to the current positioning mode: absolute mode
sets the value directly, relative mode accumulates the delta. Works
uniformly for translational axes (X/Y/Z) and rotary axes (B/C). Returns the
signed delta that was applied (0.0 if the axis word wasn't present).
"""
function resolve_axis!(dataobject, cmds, axis::String)
    idx = findfirst((p -> lowercase(p.first) == axis), cmds)
    idx === nothing && return 0.0

    val = parse(Float64, cmds[idx].second)
    if dataobject["positioning"] === "absolute"
        delta = val - dataobject[axis]
        dataobject[axis] = val
    else
        delta = val
        dataobject[axis] += val
    end
    return delta
end

"""
    resolve_feedrate!(dataobject, cmds)

Parse F from `cmds` if present. Feedrate is always an absolute quantity,
regardless of G90/G91 positioning mode. Preserves the existing convention
that `F0` combined with an `X` word on the same line triggers a new-layer
flush (used by some slicers as a layer-change marker).
"""
function resolve_feedrate!(dataobject, cmds)
    f_idx = findfirst((p -> lowercase(p.first) == "f"), cmds)
    f_idx === nothing && return

    val = parse(Float64, cmds[f_idx].second)
    dataobject["f"] = val

    if val == 0.0 && findfirst((p -> lowercase(p.first) == "x"), cmds) !== nothing
        new_layer(dataobject)
    end
end

"""
    resolve_extrusion!(dataobject, cmds) -> (is_extruding::Bool, de::Float64)

Parse E from `cmds` if present, update `dataobject["e"]`, and report whether
this move deposits material and by how much. `is_extruding` is true whenever
the E word's own value is positive — the relative delta in G91 mode, or the
absolute total in G90 mode. If no `E` word is present, `is_extruding` is
`false` (there is currently no "no-E-in-file means every G1 extrudes"
convention implemented — only explicit positive E values count).
"""
function resolve_extrusion!(dataobject, cmds)
    e_idx = findfirst((p -> lowercase(p.first) == "e"), cmds)
    e_idx === nothing && return false, 0.0

    e_val = parse(Float64, cmds[e_idx].second)
    if dataobject["positioning"] === "absolute"
        de = e_val - dataobject["e"]
        dataobject["e"] = e_val
    else
        de = e_val
        dataobject["e"] += e_val
    end
    return e_val > 0.0, de
end

"""
    advance_clock!(dataobject, path_length)

Updates total distance moved and advances the clock by
`path_length / feedrate`. Must be called *before* any `deposit_mesh_points!`/
`trace_arc!` call for the same move, since mesh deposition reads
`dataobject["time"]`/`["previous_time"]` to compute each point's
Activation_Time — depositing before advancing the clock would timestamp
points using the *previous* move's time window instead of the current one.
"""
function advance_clock!(dataobject, path_length::Float64)
    dataobject["distanceMoved"] += path_length
    dataobject["previous_time"] = dataobject["time"]
    if dataobject["f"] > 0.0
        dataobject["time"] += path_length / dataobject["f"] * 60
    end
end

"""
    finalize_extrusion!(dataobject, is_extruding, path_length, de) -> has_motion::Bool

Called *after* mesh deposition for a move: records whether this move was an
extruding move with actual motion, and — if so — accumulates filament usage
and appends the current position to `layer_points` (used for the next
new_layer's up-vector estimate). Call `advance_clock!` first.
"""
function finalize_extrusion!(dataobject, is_extruding::Bool, path_length::Float64,
                             de::Float64)
    has_motion = path_length > 1e-9
    dataobject["previous_extruding"] = is_extruding && has_motion

    if is_extruding && has_motion
        dataobject["filamentUsage"] += de
        # push!, not vcat: copying all points of the layer per move took minutes for a 40k-line program
        push!(dataobject["layer_points"],
              [dataobject["x"], dataobject["y"], dataobject["z"]])
    end

    return has_motion
end

# ---------------------------------------------------------------------------
# Mesh deposition (shared by straight moves and each arc sub-chord)
# ---------------------------------------------------------------------------

"""
    deposit_mesh_points!(dataobject, sx, sy, sz, ex, ey, ez)

Sample points along the straight chord from (`sx`,`sy`,`sz`) to
(`ex`,`ey`,`ez`) at `pd_mesh["sampling"]` spacing, carrying over any leftover
distance from the previous call via `pd_mesh["remaining_distance"]`, and push
each sample to `pd_mesh["mesh_df"]` with its estimated activation time,
block id (when `pd_mesh["blocks"]` is set), and orientation angles. Shared by
straight moves and by each small sub-chord of an interpolated arc (see
`trace_arc!`) — replaces the former separate `write_pd_mesh`/
`write_pd_mesh_arc` pair, so block classification and the time-to-activation
guard now behave identically for lines and arcs.
"""
function deposit_mesh_points!(dataobject, sx::Number, sy::Number, sz::Number,
                              ex::Number, ey::Number, ez::Number)
    record = get(dataobject, "record", nothing)
    record === nothing || return record(dataobject, sx, sy, sz, ex, ey, ez)
    pd_mesh = dataobject["pd_mesh"]

    pd_mesh["start_point"][1] = sx
    pd_mesh["start_point"][2] = sy
    pd_mesh["start_point"][3] = sz
    pd_mesh["point"][1] = ex
    pd_mesh["point"][2] = ey
    pd_mesh["point"][3] = ez
    sub_in_place!(pd_mesh["point_diff"], pd_mesh["point"], pd_mesh["start_point"])
    distance = norm(pd_mesh["point_diff"])
    if distance < 1e-12
        return
    end
    # a segment that does not start where the previous one ended starts a new printed path
    # (a travel move or the laser off in between): Path of the mesh, e.g. for the Goldak source
    path_end = pd_mesh["path_end"]
    if isnothing(path_end) || norm(pd_mesh["start_point"] - path_end) > 1e-9
        pd_mesh["path"] += 1
    end
    pd_mesh["path_end"] = copy(pd_mesh["point"])

    roll, pitch, yaw = tait_bryant_angles(pd_mesh["point_diff"], dataobject["up_vector"])
    normalize_in_place!(pd_mesh["dir"], pd_mesh["point_diff"])

    dt = dataobject["time"] - dataobject["previous_time"]
    v = dt > 0 ? distance / dt : 0.0

    if distance + pd_mesh["remaining_distance"] < pd_mesh["sampling"]
        pd_mesh["remaining_distance"] += distance
        return
    end
    pd_mesh["remaining_distance"] = pd_mesh["sampling"] - pd_mesh["remaining_distance"]

    pd_mesh["start_point"][1] += pd_mesh["remaining_distance"] * pd_mesh["dir"][1]
    pd_mesh["start_point"][2] += pd_mesh["remaining_distance"] * pd_mesh["dir"][2]
    pd_mesh["start_point"][3] += pd_mesh["remaining_distance"] * pd_mesh["dir"][3]
    sub_in_place!(pd_mesh["point_diff"], pd_mesh["point"], pd_mesh["start_point"])
    distance = norm(pd_mesh["point_diff"])
    pd_mesh["remaining_distance"] = mod(distance, pd_mesh["sampling"])

    num_of_points::Int64 = floor(distance / pd_mesh["sampling"]) + 1
    if num_of_points > 1
        line_x = collect(range(pd_mesh["start_point"][1],
                               pd_mesh["point"][1] -
                               pd_mesh["remaining_distance"] * pd_mesh["dir"][1],
                               num_of_points))
        line_y = collect(range(pd_mesh["start_point"][2],
                               pd_mesh["point"][2] -
                               pd_mesh["remaining_distance"] * pd_mesh["dir"][2],
                               num_of_points))
        line_z = collect(range(pd_mesh["start_point"][3],
                               pd_mesh["point"][3] -
                               pd_mesh["remaining_distance"] * pd_mesh["dir"][3],
                               num_of_points))
    else
        line_x = [pd_mesh["start_point"][1]]
        line_y = [pd_mesh["start_point"][2]]
        line_z = [pd_mesh["start_point"][3]]
    end

    offsets = cross_section_offsets(pd_mesh, dataobject["up_vector"])
    for i in eachindex(line_x)
        pd_mesh["point"][1] = line_x[i]
        pd_mesh["point"][2] = line_y[i]
        pd_mesh["point"][3] = line_z[i]
        sub_in_place!(pd_mesh["point_diff"], pd_mesh["point"], pd_mesh["start_point"])
        dist_along_line = distance_along_line(pd_mesh["dir"], pd_mesh["point_diff"])
        time_to_activation = v > 0 ? dist_along_line / v : 0.0
        # new layer if the path point rose more than half a layer height
        if pd_mesh["point"][3] > pd_mesh["layer_z"] + pd_mesh["height"] / 2
            pd_mesh["layer"] += 1
            pd_mesh["layer_z"] = pd_mesh["point"][3]
        end

        for offset in offsets
            px = pd_mesh["point"][1] + offset[1]
            py = pd_mesh["point"][2] + offset[2]
            pz = pd_mesh["point"][3] + offset[3]
            block_id = 1
            if !isnothing(pd_mesh["blocks"])
                global x = px
                global y = py
                global z = pz
                for block in pd_mesh["blocks"]
                    if eval(Meta.parse(block[2]))
                        block_id = block[1]
                    end
                end
            end

            push!(pd_mesh["mesh_df"],
                  [
                      px,
                      py,
                      pz,
                      block_id,
                      pd_mesh["volume"],
                      time_to_activation + dataobject["previous_time"],
                      roll * 180 / pi,
                      pitch * 180 / pi,
                      yaw * 180 / pi,
                      pd_mesh["extent"]...,
                      pd_mesh["layer"],
                      get(dataobject, "line", 0),
                      pd_mesh["path"]
                  ])
        end
    end
end

"""
    cross_section_offsets(pd_mesh, up_vector)

Offsets of the nodes of one strand cross section from the path point: a grid of
`Nodes Across Width` x `Nodes Across Height` cell centers spanning width x height, across
the path direction `pd_mesh["dir"]` and along the up vector. One zero offset by default.
"""
function cross_section_offsets(pd_mesh, up_vector)
    nw, nh = pd_mesh["nodes_across"]
    (nw == 1 && nh == 1) && return ((0.0, 0.0, 0.0),)
    dir = pd_mesh["dir"]
    across = cross(Float64.(up_vector), dir)
    # vertical move: any horizontal direction is across
    across = norm(across) > 1e-12 ? normalize(across) : [1.0, 0.0, 0.0]
    up = cross(dir, across)
    sw, sh = pd_mesh["width"] / nw, pd_mesh["height"] / nh
    return [Tuple((a - (nw + 1) / 2) * sw * across + (b - (nh + 1) / 2) * sh * up)
            for b in 1:nh for a in 1:nw]
end

"""
    trace_arc!(dataobject, cx, cy, r, θ1, θ2,
              start_x, start_y, start_z, end_x, end_y, end_z;
              is_extruding) -> arc_len::Float64

Subdivide the circular arc centered at (`cx`,`cy`) with radius `r`, sweeping
from angle `θ1` to `θ2`, into `pd_mesh["sampling"]`-sized steps, interpolating
Z linearly from `start_z` to `end_z`. Mesh points are only deposited (via
`deposit_mesh_points!`) when `is_extruding` and the current component is
relevant — for a non-extruding arc the subdivision loop is skipped entirely
and the position simply jumps to the endpoint, since there is no plot to
draw. The final substep always lands exactly on (`end_x`,`end_y`,`end_z`) to
avoid trig round-off drift. Returns the total arc length traveled (0.0 for a
degenerate/zero-length arc).
"""
function trace_arc!(dataobject, cx::Float64, cy::Float64, r::Float64,
                    θ1::Float64, θ2::Float64,
                    start_x::Float64, start_y::Float64, start_z::Float64,
                    end_x::Float64, end_y::Float64, end_z::Float64;
                    is_extruding::Bool)
    arc_len = abs(θ2 - θ1) * r
    if arc_len < 1e-9
        dataobject["x"], dataobject["y"], dataobject["z"] = end_x, end_y, end_z
        return 0.0
    end

    pd_mesh = dataobject["pd_mesh"]
    do_mesh = is_extruding && dataobject["relevant_component"]

    if do_mesh
        n_steps = max(1, ceil(Int, arc_len / pd_mesh["sampling"]))
        prev_x, prev_y, prev_z = start_x, start_y, start_z
        # deposit_mesh_points! times each sub-chord against [previous_time, time]:
        # give every (equally long) sub-chord its share of the arc's time window
        t_start, t_end = dataobject["previous_time"], dataobject["time"]
        for k in 1:n_steps
            dataobject["previous_time"] = t_start + (t_end - t_start) * (k - 1) / n_steps
            dataobject["time"] = t_start + (t_end - t_start) * k / n_steps
            if k == n_steps
                nx, ny, nz = end_x, end_y, end_z
            else
                frac = k / n_steps
                θ = θ1 + (θ2 - θ1) * frac
                nx = cx + r * cos(θ)
                ny = cy + r * sin(θ)
                nz = start_z + (end_z - start_z) * frac
            end
            deposit_mesh_points!(dataobject, prev_x, prev_y, prev_z, nx, ny, nz)
            prev_x, prev_y, prev_z = nx, ny, nz
        end
        dataobject["previous_time"], dataobject["time"] = t_start, t_end
    end

    dataobject["x"], dataobject["y"], dataobject["z"] = end_x, end_y, end_z
    return arc_len
end

# ---------------------------------------------------------------------------
# Motion callbacks
# ---------------------------------------------------------------------------

"""
    move(cmds, dataobject)

G0 callback: non-extruding travel move. Updates X/Y/Z/B/C per the current
positioning mode and triggers a new-layer flush.
"""
function move(cmds, dataobject)
    start_x, start_y, start_z = dataobject["x"], dataobject["y"], dataobject["z"]
    dataobject["previous_x"] = start_x
    dataobject["previous_y"] = start_y
    dataobject["previous_z"] = start_z

    resolve_axis!(dataobject, cmds, "x")
    resolve_axis!(dataobject, cmds, "y")
    resolve_axis!(dataobject, cmds, "z")
    resolve_axis!(dataobject, cmds, "b")
    resolve_axis!(dataobject, cmds, "c")
    resolve_feedrate!(dataobject, cmds)

    path_length = sqrt((dataobject["x"] - start_x)^2 +
                       (dataobject["y"] - start_y)^2 +
                       (dataobject["z"] - start_z)^2)

    advance_clock!(dataobject, path_length)
    finalize_extrusion!(dataobject, false, path_length, 0.0)
    new_layer(dataobject)
end

"""
    linear(cmds, dataobject)

G1 callback. Two cases:
- If the line contains a `C` word, it's treated as a cylindrical rotation
  about the origin: the current radius (distance from origin) is held fixed
  while C sweeps from its old angle to its new one, traced via `trace_arc!`
  so the deposited path follows the true arc rather than a straight chord.
- Otherwise it's a straight-line move between the old and new X/Y/Z.

Extrusion is governed by an `E` word (see `resolve_extrusion!`). The clock is
advanced via `advance_clock!` *before* any mesh deposition (so activation
times are computed against this move's own time window), and filament/
layer_points bookkeeping is finalized afterward via `finalize_extrusion!`.
"""
function linear(cmds, dataobject)
    start_x, start_y, start_z = dataobject["x"], dataobject["y"], dataobject["z"]
    dataobject["previous_x"] = start_x
    dataobject["previous_y"] = start_y
    dataobject["previous_z"] = start_z

    has_c = findfirst((p -> lowercase(p.first) == "c"), cmds) !== nothing
    old_c = dataobject["c"]

    resolve_axis!(dataobject, cmds, "x")
    resolve_axis!(dataobject, cmds, "y")
    resolve_axis!(dataobject, cmds, "z")
    resolve_axis!(dataobject, cmds, "b")
    resolve_axis!(dataobject, cmds, "c")
    resolve_feedrate!(dataobject, cmds)

    is_extruding, de = resolve_extrusion!(dataobject, cmds)

    # First determine the geometry (endpoint + path length) without touching
    # the clock or the mesh yet. (if/else doesn't introduce its own scope in
    # Julia, so r/θ1/θ2/end_x/end_y/end_z/path_length assigned below remain
    # visible for the rest of the function.)
    if has_c
        # Cylindrical mapping: C rotates the current radius about the
        # origin. Radius and start Z are taken from the position *before*
        # this line's updates; the new C value (already resolved above)
        # gives the sweep's end angle.
        r = sqrt(start_x^2 + start_y^2)
        θ1 = deg2rad(old_c)
        θ2 = deg2rad(dataobject["c"])
        end_x = r * cos(θ2)
        end_y = r * sin(θ2)
        end_z = dataobject["z"]
        path_length = abs(θ2 - θ1) * r
    else
        end_x, end_y, end_z = dataobject["x"], dataobject["y"], dataobject["z"]
        dx = end_x - start_x
        dy = end_y - start_y
        dz = end_z - start_z
        path_length = sqrt(dx^2 + dy^2 + dz^2)
    end

    # Advance the clock BEFORE depositing mesh points: deposit_mesh_points!
    # reads dataobject["time"]/["previous_time"] to compute each point's
    # Activation_Time, so the clock must already reflect *this* move.
    advance_clock!(dataobject, path_length)

    if has_c
        trace_arc!(dataobject, 0.0, 0.0, r, θ1, θ2,
                   start_x, start_y, start_z,
                   end_x, end_y, end_z; is_extruding = is_extruding)
    elseif is_extruding && path_length > 1e-9 && dataobject["relevant_component"]
        deposit_mesh_points!(dataobject, start_x, start_y, start_z,
                             end_x, end_y, end_z)
    end

    finalize_extrusion!(dataobject, is_extruding, path_length, de)
end

function dwell(cmds, dataobject)
    s = findfirst((x -> lowercase(x.first) == "s"), cmds)
    p = findfirst((x -> lowercase(x.first) == "p"), cmds)
    wait_time = 0.0
    if s !== nothing
        wait_time = parse(Float64, cmds[s].second)
    end
    if p !== nothing
        wait_time = parse(Float64, cmds[p].second) / 1000
    end
    dataobject["previous_time"] = dataobject["time"]
    dataobject["time"] += wait_time
end

"""
    arc(cmds, dataobject, clockwise::Bool)

G02/G03 arc interpolation with extrusion. Computes the arc center and radius
from either I/J (center offset from the start point) or R (radius, with
center chosen to match the requested rotation direction), then traces it via
`trace_arc!`. Extrusion is governed by an `E` word exactly as in `linear`.
"""
function arc(cmds, dataobject, clockwise::Bool)
    start_x, start_y, start_z = dataobject["x"], dataobject["y"], dataobject["z"]
    dataobject["previous_x"] = start_x
    dataobject["previous_y"] = start_y
    dataobject["previous_z"] = start_z

    # --- Step 1: Parse I/J/R parameters ---
    has_r = false
    r_param = 0.0
    ic, jc = 0.0, 0.0
    for p in cmds
        lp = lowercase(p.first)
        if lp == "i"
            ic = parse(Float64, p.second)
        elseif lp == "j"
            jc = parse(Float64, p.second)
        elseif lp == "r"
            has_r = true
            r_param = parse(Float64, p.second)
        end
    end

    resolve_axis!(dataobject, cmds, "x")
    resolve_axis!(dataobject, cmds, "y")
    resolve_axis!(dataobject, cmds, "z")
    resolve_axis!(dataobject, cmds, "b")
    resolve_axis!(dataobject, cmds, "c")
    resolve_feedrate!(dataobject, cmds)

    end_x, end_y, end_z = dataobject["x"], dataobject["y"], dataobject["z"]

    # --- Step 2: Compute center and radius ---
    if has_r
        dx = end_x - start_x
        dy = end_y - start_y
        chord = sqrt(dx^2 + dy^2)
        if chord < 1e-12
            dataobject["previous_extruding"] = false
            return  # zero-length chord, cannot compute arc
        end
        r = abs(r_param)
        h = sqrt(max(0.0, r^2 - (chord / 2)^2))
        # R > 0: short arc (<= 180°), center right of the chord for G2, left for G3;
        # R < 0: long arc, center on the other side
        side = (clockwise ? 1.0 : -1.0) * sign(r_param)
        cx = (start_x + end_x) / 2 + side * h * dy / chord
        cy = (start_y + end_y) / 2 - side * h * dx / chord
    else
        cx = start_x + ic
        cy = start_y + jc
        r = sqrt(ic^2 + jc^2)
    end

    θ1 = atan(start_y - cy, start_x - cx)
    θ2 = atan(end_y - cy, end_x - cx)

    # Correct signed angle direction.
    # Clockwise (G02) motion must sweep with *decreasing* angle, so θ2 should
    # end up <= θ1 (subtract 2π if it's currently greater). Counterclockwise
    # (G03) must sweep with *increasing* angle, so θ2 should end up >= θ1
    # (add 2π if it's currently smaller).
    if abs(θ2 - θ1) < 1e-12 # end point = start point: full circle
        θ2 = θ1 + 2π * (clockwise ? -1.0 : 1.0)
    elseif clockwise
        θ2 > θ1 && (θ2 -= 2π)
    else
        θ2 < θ1 && (θ2 += 2π)
    end

    is_extruding, de = resolve_extrusion!(dataobject, cmds)

    arc_len = abs(θ2 - θ1) * r

    # Advance the clock BEFORE trace_arc! deposits mesh points (see note in
    # linear()) — otherwise every arc point's Activation_Time is computed
    # against the previous move's time window instead of this one's.
    advance_clock!(dataobject, arc_len)

    path_length = trace_arc!(dataobject, cx, cy, r, θ1, θ2,
                             start_x, start_y, start_z,
                             end_x, end_y, end_z; is_extruding = is_extruding)

    finalize_extrusion!(dataobject, is_extruding, path_length, de)
end

arc_cw(cmds, dataobject) = arc(cmds, dataobject, true)
arc_ccw(cmds, dataobject) = arc(cmds, dataobject, false)

function switch_on(dataobject)
    dataobject["relevant_component"] = true
end
function switch_off(dataobject)
    dataobject["relevant_component"] = false
end
function finished(dataobject)
    dataobject["relevant_component"] = false
    dataobject["finsihed"] = true
end
function new_layer(dataobject, z = -1)
    if dataobject["finsihed"] | !dataobject["relevant_component"]
        return
    end
    pd_mesh = dataobject["pd_mesh"]
    pd_mesh["remaining_distance"] = pd_mesh["sampling"] / 2

    if !isempty(dataobject["layer_points"])
        kdtree = KDTree(reduce(hcat, dataobject["layer_points"]))
        point = [dataobject["x"], dataobject["y"], dataobject["z"]]
        if z != -1
            point = [dataobject["x"], dataobject["y"], z]
        end
        idx, dist = nn(kdtree, point)
        point_diff = point - dataobject["layer_points"][idx]
        dataobject["up_vector"] = point_diff ./ norm(point_diff)
        empty!(dataobject["layer_points"])
    end
end
function tait_bryant_angles(orientation_vector, up_vector = [0, 0, 1])
    forward = orientation_vector ./ norm(orientation_vector)
    right = cross(up_vector, forward)
    right /= norm(right)

    up = cross(forward, right)
    up /= norm(up)

    R = hcat(forward, right, up)
    angles = Rotations.params(RotXYZ(R))

    return angles[1], angles[2], angles[3]
end

"""
    new_pd_mesh(sampling, width, height, nw, nh, blocks)

Empty mesh state for `deposit_mesh_points!`: sampling, strand cross section
(`nw` x `nh` nodes across width x height) and the empty mesh DataFrame.
Shared with the licensed Kuka importer.
"""
function new_pd_mesh(sampling, width, height, nw, nh, blocks)
    pd_mesh = Dict{String,Any}()
    pd_mesh["sampling"] = sampling
    pd_mesh["volume"] = sampling * width * height / (nw * nh)
    pd_mesh["previous_extruding"] = 0
    pd_mesh["width"] = width
    pd_mesh["height"] = height
    pd_mesh["nodes_across"] = (nw, nh)
    # node box in the strand frame (along the path, across, up), see Heat_Transfer
    pd_mesh["extent"] = (sampling, width / nw, height / nh)
    pd_mesh["remaining_distance"] = sampling / 2
    pd_mesh["blocks"] = blocks

    pd_mesh["mesh_df"] = DataFrame(x = Float64[],
                                   y = Float64[],
                                   z = Float64[],
                                   block_id = Int64[],
                                   volume = Float64[],
                                   Activation_Time = Float64[],
                                   Angles_x = Float64[],
                                   Angles_y = Float64[],
                                   Angles_z = Float64[],
                                   Extent_x = Float64[],
                                   Extent_y = Float64[],
                                   Extent_z = Float64[],
                                   Layer = Int64[],
                                   Source_Line = Int64[],
                                   Path = Int64[])
    pd_mesh["layer"] = 0
    pd_mesh["path"] = 0
    pd_mesh["path_end"] = nothing
    pd_mesh["layer_z"] = -Inf
    pd_mesh["dir"] = zeros(3)
    pd_mesh["start_point"] = zeros(3)
    pd_mesh["point"] = zeros(3)
    pd_mesh["point_diff"] = zeros(3)
    return pd_mesh
end

"""
    save_mesh(pd_mesh, txt_file)

Aborts if no node was deposited, otherwise writes the mesh to `txt_file`
(read back instead of the print path if `Overwrite Mesh` is false).
"""
function save_mesh(pd_mesh, txt_file)
    if size(pd_mesh["mesh_df"], 1) == 0
        @abort "No points found in the print path file, maybe its format is not supported?"
    end
    @info "Number of points: $(size(pd_mesh["mesh_df"],1))"
    @info "Printing time: $(maximum(pd_mesh["mesh_df"].Activation_Time)) seconds"

    # header from the columns: importers may add their own (e.g. Layer of the Kuka importer)
    write(txt_file, "header: " * join(names(pd_mesh["mesh_df"]), " ") * "\n")
    CSV.write(txt_file, pd_mesh["mesh_df"]; delim = (' '), append = true)
end

"""
    read_mesh(input::PeriLabInput, filename::String)

Reads a Gcode file and builds the peridynamic mesh by simulating the additive
printing process. The result is cached to a text file so subsequent runs do not
have to re-parse the gcode unless the user asks for it.

# Arguments
- `input::PeriLabInput`: The typed input deck.
- `filename::String`: The path to the gcode file.
# Returns
- `mesh::DataFrame`: The mesh data as a DataFrame.
"""
function read_mesh(input::PeriLabInput, filename::String)
    gcode = input.sections.discretization.gcode
    gcode === nothing && @abort "Discretization type \"Gcode\" needs a \"Gcode\" section"
    txt_file = replace(filename, ".gcode" => ".txt")
    if !gcode.overwrite_mesh && isfile(txt_file)
        @info "Read existing mesh $txt_file instead of the gcode file"
        return csv_reader(txt_file)
    end
    sampling = gcode.sampling
    width = gcode.width
    height = gcode.height
    blocks = gcode_block_ids(gcode)

    commands_dict = Dict{String,Any}()
    commands_dict["Start"] = gcode.start_command
    commands_dict["Stop"] = gcode.stop_command
    commands_dict["End"] = gcode.end_command

    if !isnothing(commands_dict["Stop"])
        if isnothing(commands_dict["Start"])
            @abort "Stop command is set but no start command"
        end
    end

    @info "Read gcode file $filename"
    @info "Params: Sampling $sampling, width $width "

    pd_mesh = new_pd_mesh(sampling, width, height, gcode.nodes_across_width,
                          gcode.nodes_across_height, blocks)

    @info "Writing mesh"
    write_mesh(filename, commands_dict, Data_Manager.get_silent(), pd_mesh)

    save_mesh(pd_mesh, txt_file)

    @info "Finished reading mesh data"

    return pd_mesh["mesh_df"]
end

const INSPECT_MAX_POINTS = 20_000

"""
    ToolpathRecord()

Collects the printed segments for `inspect_toolpath`: pass it as `dataobject["record"]` and
`deposit_mesh_points!` hands it each segment instead of meshing. A polyline ends at a gap or
where `dataobject["layer"]` (set by importers with explicit layers, e.g. Kuka) changes.
"""
mutable struct ToolpathRecord
    polylines::Vector{Vector{Vector{Float64}}}
    tags::Vector{Union{Nothing,Int}}
    widths::Vector{Float64}
    path_length::Float64
    print_time::Float64
    # printed path length per speed (length / clock time of the move)
    speeds::Dict{Float64,Float64}
end
ToolpathRecord() = ToolpathRecord([], [], Float64[], 0.0, 0.0, Dict{Float64,Float64}())

function (r::ToolpathRecord)(dataobject, sx, sy, sz, ex, ey, ez)
    start = Float64[sx, sy, sz]
    tag = get(dataobject, "layer", nothing)
    if isempty(r.polylines) || norm(last(r.polylines)[end] - start) > 1e-9 ||
       last(r.tags) != tag
        push!(r.polylines, [start])
        push!(r.tags, tag)
    end
    push!(last(r.polylines), Float64[ex, ey, ez])
    len = norm(last(r.polylines)[end] - start)
    r.path_length += len
    r.print_time = dataobject["time"]
    dt = dataobject["time"] - dataobject["previous_time"]
    if dt > 0 && len > 0
        # rounded: the chords of an arc get the same speed up to round-off
        v = round(len / dt; sigdigits = 6)
        r.speeds[v] = get(r.speeds, v, 0.0) + len
    end
    w = get(dataobject, "strand_width", nothing)
    w === nothing || push!(r.widths, w)
    return
end

"""
    inspect_toolpath(path; start_command = nothing, stop_command = nothing,
                     end_command = nothing)::Dict{String,Any}

Facts about a G-code program without meshing it (`PeriLab --inspect`): runs the importer's
parser (same clock, Start/Stop/End commands and arcs as `write_mesh`) and collects the
extruding moves, see `summarize_toolpath`. Throws if the file has no G0/G1/G2/G3 word at all.
"""
function inspect_toolpath(path::String; start_command = nothing, stop_command = nothing,
                          end_command = nothing)::Dict{String,Any}
    record = ToolpathRecord()
    # arcs are recorded as chords of about 1 mm; new_layer needs the pd_mesh keys
    pd_mesh = Dict{String,Any}("sampling" => 1.0, "remaining_distance" => 0.0)
    commands = Dict{String,Any}("Start" => start_command, "Stop" => stop_command,
                                "End" => end_command)
    printer = try
        write_mesh(path, commands, true, pd_mesh; record = record)
    catch e
        error("Cannot read $(basename(path)) as a G-code program: $(sprint(showerror, e))")
    end
    get(printer, "g_words", 0) == 0 &&
        error("No G0/G1/G2/G3 move found in $(basename(path)), is it a G-code program?")
    return summarize_toolpath(record)
end

"""
    summarize_toolpath(record::ToolpathRecord)::Dict{String,Any}

The `inspect_toolpath` result. Keys: `layer_heights` (`dominant`/`min`/`max` Z step between
layers, the first layer counted from Z = 0), `layer_count`, `strand_width_hint` (median of
the slicer `;WIDTH:` comments of the extruding moves, `nothing` without them),
`path_length`, `print_time` (clock at the end of the last extruding move, s),
`max_print_speed` (fastest extruding move, length per s; `nothing` without timed moves),
`print_speeds` (`speed` and printed `path_length` of every speed, slowest first), `bbox`
(`min`/`max`) and `paths` (per layer polylines, at most $INSPECT_MAX_POINTS points in total).
Without explicit layers a new layer starts where the path rises more than half the dominant
Z step, like `Layer` of the mesh.
"""
function summarize_toolpath(record::ToolpathRecord)::Dict{String,Any}
    polylines = record.polylines
    points = reduce(vcat, polylines; init = Vector{Float64}[])
    # Z steps: positive rises between consecutive printed points, from the bed (Z = 0) on;
    # rises below 0.01 are the slope of non-planar / spiral vase paths, not layer steps
    # ponytail: 0.01 assumes mm (as the deck lengths of Gcode/Kuka)
    zs = [0.0; getindex.(points, 3)]
    rises = [round(dz; digits = 6) for dz in diff(zs) if dz > 0.01]
    counts = Dict{Float64,Int}()
    for h in rises
        counts[h] = get(counts, h, 0) + 1
    end
    dominant = isempty(counts) ? 0.0 : argmax(h -> (counts[h], -h), keys(counts))
    steps = filter(>(dominant / 2), rises)

    paths = Dict{String,Any}[]
    if !isempty(record.tags) && all(!isnothing, record.tags)
        # explicit layers of the importer
        for (polyline, tag) in zip(polylines, record.tags)
            push!(paths, Dict{String,Any}("layer" => tag, "points" => polyline))
        end
        layer_count = length(unique(record.tags))
    else
        # layer of every point (rule of deposit_mesh_points!), polylines split at layer changes
        layer, layer_z = 0, -Inf
        for polyline in polylines, (i, p) in enumerate(polyline)
            new_layer = p[3] > layer_z + dominant / 2
            if new_layer
                layer, layer_z = layer + 1, p[3]
            end
            if i == 1 || new_layer
                # a layer change inside a polyline keeps the connecting segment in the new layer
                push!(paths,
                      Dict{String,Any}("layer" => layer,
                                       "points" => i == 1 ? [p] : [polyline[i - 1], p]))
            else
                push!(paths[end]["points"], p)
            end
        end
        layer_count = layer
    end
    decimate_paths!(paths, INSPECT_MAX_POINTS)

    empty = isempty(points)
    return Dict{String,Any}("layer_heights" => Dict("dominant" => dominant,
                                 "min" => isempty(steps) ? 0.0 :
                                          minimum(steps),
                                 "max" => isempty(steps) ? 0.0 :
                                          maximum(steps)),
                            "layer_count" => layer_count,
                            "strand_width_hint" =>
                                isempty(record.widths) ? nothing :
                                median(record.widths),
                            "path_length" => record.path_length,
                            "print_time" => record.print_time,
                            "max_print_speed" =>
                                isempty(record.speeds) ? nothing :
                                maximum(keys(record.speeds)),
                            "print_speeds" => [Dict("speed" => v,
                                  "path_length" => record.speeds[v])
                             for v in sort!(collect(keys(record.speeds)))],
                            "bbox" => Dict("min" =>
                                     empty ? zeros(3) :
                                     reduce((a, b) -> min.(a, b), points),
                                 "max" =>
                                     empty ? zeros(3) :
                                     reduce((a, b) -> max.(a, b), points)),
                            "paths" => paths)
end

"""
    decimate_paths!(paths, max_points)

Drops points evenly until all polylines together have at most `max_points` points, keeping
the first and last point of each polyline (and every n-th polyline only, if their end
points alone are too many).
"""
function decimate_paths!(paths, max_points)
    total = sum(p -> length(p["points"]), paths; init = 0)
    total <= max_points && return paths
    if 2 * length(paths) >= max_points
        keepat!(paths, 1:cld(2 * length(paths), max_points):length(paths))
        for p in paths
            p["points"] = unique([first(p["points"]), last(p["points"])])
        end
        return paths
    end
    inner = total - sum(p -> min(length(p["points"]), 2), paths)
    stride = cld(inner, max_points - 2 * length(paths))
    for p in paths
        pts = p["points"]
        length(pts) <= 2 && continue
        p["points"] = [pts[1]; pts[(1 + stride):stride:(end - 1)]; pts[end]]
    end
    return paths
end

end # module Gcode_Mesh
