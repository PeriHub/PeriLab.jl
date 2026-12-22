# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

module IO
using MPI
using DataFrames
using PrettyTables
using Logging
using TimerOutputs: @timeit
using Printf

using ..Data_Manager
using ..PeriLabExceptions: @abort

include("read_inputdeck.jl")
include("node_sets.jl")
include("rotational_symmetry.jl")
include("mesh_data.jl")
include("exodus_export.jl")
include("csv_export.jl")
include("../Compute/compute_global_values.jl")
using ..MPI_Communication: send_single_value_from_vector, synch_responder_to_controller,
                           synch_controller_to_responder,
                           synch_controller_bonds_to_responder_flattened,
                           send_vector_from_root_to_core_i, send_rows_from_root_to_core_i,
                           broadcast_value,
                           find_and_set_core_value_min, find_and_set_core_value_sum,
                           find_and_set_core_value_max,
                           find_and_set_core_value_avg, gather_values

using ..Helpers: progress_bar, NAN_DETECTED
using ..Logging_Module: get_log_stream
using ..InputDeck: solver_steps, BlockParams, PeriLabInput, output_filenames,
                   output_frequencies, fallback_output_frequencies, output_fieldnames,
                   active_computes, compute_names
using ..Geometry: rotation_tensor

using DataStructures
using NearestNeighbors: KDTree, nn
export initialize_data
export init_write_results
export get_results_mapping
export init_orientations
export write_results
export merge_exodus_files
export show_block_summary
export show_mpi_summary
global_values::Vector{Float64} = []
# largest |value| of every global force output so far (`check_force_jump`)
force_history = Dict{String,Float64}()

"""
    merge_exodus_files(result_files::Vector{Any}, output_dir::String)

Merges exodus output files

# Arguments
- `result_files::Vector{Any}`: The result files
- `output_dir::String`: The file directory
"""
function merge_exodus_files(result_files::Vector{Dict}, output_dir::String)
    for result_file in result_files
        if result_file["type"] == "Exodus"
            filename = result_file["filename"]
            @info "Merge output file " * filename
            merge_exodus_file(filename)
            filename = split(basename(filename), ".")[1] * ".e"
            new_path = joinpath(output_dir, filename)
            if abspath(filename) != abspath(new_path)
                mv(filename, new_path, force = true)
                mv("epu.log", joinpath(output_dir, "epu.log"), force = true)
            end
        end
    end
end

"""
    open_result_file(result_file::Dict)

Opens the result file

# Arguments
- `result_file::Dict`: The result file
"""
function open_result_file(result_file::Dict)
    if result_file["type"] == "Exodus"
        result_file["file"] = ExodusDatabase(result_file["filename"], "rw")
    elseif result_file["type"] == "CSV"
        result_file["file"] = open(result_file["filename"], "a")
    end
end

"""
    close_result_file(result_file::Dict)

Closes the result file

# Arguments
- `result_file::Dict`: The result file
"""
function close_result_file(result_file::Dict)
    if !isnothing(result_file["file"])
        close(result_file["file"])
    end
end

"""
    close_result_files(result_files::Vector{Dict})

Closes the result files

# Arguments
- `result_files::Vector{Dict}`: The result files
# Returns
- `true`: File is closed
- `false`: File was already closed
"""
function close_result_files(result_files::Vector{Dict})
    for result_file in result_files
        try
            close_result_file(result_file)
        catch
            @warn "File already closed"
        end
    end
    return true
end

"""
    close_result_files(result_files::Vector{Dict}, outputs::Dict{Int64,Dict{}})

Closes the result files if the flush_file flag is not set

# Arguments
- `result_files::Vector{Dict}`: The result files
- `outputs::Dict{Int64,Dict{}}`: The output settings

"""
function close_result_files(result_files::Vector{Dict}, outputs::Dict{Int64,Dict{}})
    for (id, result_file) in enumerate(result_files)
        if !outputs[id]["flush_file"]
            close_result_file(result_file)
        end
    end
end

"""
    delete_files(result_files::Vector{Dict})

Deletes the result files

# Arguments
- `result_files`: The result files
"""
function delete_files(result_files::Vector{Dict}, output_dir::String)
    for result_file in result_files
        if result_file["type"] == "Exodus"
            # while isfile(joinpath(output_dir, "epu.log")) == false
            #     sleep(1)
            # end
            @info "Delete output file " * result_file["filename"]
            rm(result_file["filename"])
        end
    end
end

"""
    get_file_size(result_files::Vector{Dict})

Gets the file size of the result files

# Arguments
- `result_files`: The result files
# Returns
- `total_file_size`: The total file size
"""
function get_file_size(result_files::Vector{Dict})
    total_file_size = 0
    for result_file in result_files
        file_stat = stat(result_file["filename"])  # Get file information
        total_file_size += file_stat.size  # Add the file size to the total
    end
    return total_file_size
end

"""
    clearNP1(name::String)

Clears the NP1 from the name

# Arguments
- `name::String`: The name
# Returns
- `name::String`: The cleared name
"""
function clearNP1(name::String)
    if "NP1" == name[(end - 2):end]
        return name[1:(end - 3)]
    end
    return name
end

"""
    is_bond_field_type(field_type)

Returns whether a field type produced by `Data_Manager.get_field_type` describes a
bond field.

!!! note
    This and `gather_bond_values` in `exodus_export.jl` are the only two places that
    encode how a bond field looks. Adjust both together if the naming or the storage
    layout of bond fields changes.

# Arguments
- `field_type`: The field type
# Returns
- `::Bool`: `true` for bond fields
"""
is_bond_field_type(field_type) = startswith(string(field_type), "Bond")

"""
    bond_component_size(datafield)

Returns the size of a single bond value, i.e. `()` for a scalar bond field, `(dof,)`
for a vector one such as `Deformed Bond Geometry`, and `(i_dof, j_dof)` for a tensor
one.

Bond fields are indexed as `field[node][neighbor]`, the bond value being a number, an
`SVector` or an `SMatrix`. Nodes without neighbours are skipped, so a boundary node cannot
make a vector field look scalar.

# Arguments
- `datafield`: The bond field, indexed by node
# Returns
- `::Tuple`: The component size
"""
function bond_component_size(datafield)
    for node_entry in datafield
        isempty(node_entry) && continue
        return size(first(node_entry))
    end
    return ()
end

"""
    split_output_fields(fields::Dict)

Splits an output field definition into its nodal, bond and global parts.

# Arguments
- `fields::Dict`: The `"Fields"` entry of an output definition
# Returns
- `nodal::Dict`, `bond::Dict`, `global_::Dict`
"""
function split_output_fields(fields::Dict)
    nodal = Dict(key => value
                 for (key, value) in fields
                 if !value["global_var"] && !get(value, "bond_var", false))
    bond = Dict(key => value
                for (key, value) in fields
                if !value["global_var"] && get(value, "bond_var", false))
    global_ = Dict(key => value for (key, value) in fields if value["global_var"])
    return nodal, bond, global_
end

"""
    bond_element_id_offset(element_ids, n_bond_elements)

Returns the offset after which this rank numbers its bond elements: bond element ids
start after all node elements and are then handed out rank by rank.

    rank 0:  base + 1                          ... base + n_0
    rank 1:  base + n_0 + 1                    ... base + n_0 + n_1
    rank 2:  base + n_0 + n_1 + 1              ... base + n_0 + n_1 + n_2

`base` is the total number of nodes over all ranks, so the bond ids start behind the
node elements. `n_r` is the bond count of rank `r`, obtained from an `Allgather`, so
every rank can compute the sum of all lower ranks itself.

Points and FE elements take their global ids from `loc_to_glob`, because there is
exactly one element per node. A node owns many bonds, so that map cannot be reused.

A directed bond `i -> j` is written only by the rank owning node `i`, so nothing has to
be merged; the ranges only have to be disjoint.

!!! warning "Collective"
    Calls `MPI.Allreduce` and `MPI.Allgather`, so every rank has to reach this function,
    including ranks that hold no bonds at all.

# Arguments
- `element_ids::AbstractVector`: Element ids already assigned on this rank, used as the
  base in the serial case and for the FE part
- `n_bond_elements::Int64`: Number of bond elements on this rank
# Returns
- `::Int64`: Offset for the first bond element id of this rank
"""
function bond_element_id_offset(element_ids::AbstractVector, n_bond_elements::Int64)
    local_max = Int64(maximum(element_ids; init = 0))

    if !Data_Manager.get_mpi_active()
        return local_max
    end

    comm = Data_Manager.get_comm()

    # Total number of nodes over all ranks: every node belongs to exactly one rank, so
    # summing the local master counts gives the global count. The FE part can push the
    # element ids beyond that, so the larger of the two is used as the base.
    n_global_nodes = MPI.Allreduce(Data_Manager.get_nnodes(), +, comm)
    global_max_element = MPI.Allreduce(local_max, MPI.MAX, comm)
    base = max(n_global_nodes, global_max_element)

    # Bond count per rank, known on every rank; the ranks follow each other in order.
    counts = MPI.Allgather(n_bond_elements, comm)
    rank = Data_Manager.get_rank()
    lower_ranks = sum(counts[1:rank]; init = 0)

    @debug "Bond element ids: base $base (nodes $n_global_nodes, max element " *
           "$global_max_element), counts per rank $counts, offset for rank $rank: " *
           "$(base + lower_ranks)"

    return base + lower_ranks
end

"""
    get_results_mapping(input::PeriLabInput, path::String)

Gets the results mapping

# Arguments
- `input::PeriLabInput`: The typed input deck
- `path::String`: The path
# Returns
- `output_mapping::Dict{Int64,Dict{}}`: The results mapping
"""
function get_results_mapping(input::PeriLabInput, path::String)
    field_keys = Data_Manager.get_all_field_keys()
    all_compute_names = compute_names(input.sections.compute_class_parameters)
    computes = active_computes(input.sections.compute_class_parameters, field_keys)
    output_mapping = Dict{Int64,Dict{}}()
    nsets = Data_Manager.get_nsets()

    for (id, (output_name, output)) in enumerate(input.sections.outputs)
        output_mapping[id] = Dict{}()
        output_mapping[id]["Fields"] = Dict{}()

        isempty(output.output_variables) &&
            @warn "No output variables are defined for " * output_name * "."
        fieldnames = output_fieldnames(output.output_variables, field_keys,
                                       all_compute_names,
                                       output.output_file_type)
        output_mapping[id]["flush_file"] = output.flush_file
        output_mapping[id]["write_after_damage"] = output.write_after_damage
        output_mapping[id]["start_time"] = output.start_time
        output_mapping[id]["end_time"] = output.end_time

        # Bond export settings have to be carried over, otherwise
        # init_bond_information_export never sees them and silently exports every block.
        output_mapping[id]["Bond Export"] = output.bond_export
        output_mapping[id]["Compression"] = output.compression
        if output.bond_blocks !== nothing
            output_mapping[id]["Bond Blocks"] = output.bond_blocks
        end

        for fieldname in fieldnames
            compute_name = ""
            compute_params = nothing
            global_var = false
            nodeset = []
            multi_ids = false
            node_ids = [-1]

            for (key, compute) in computes
                if fieldname[1] == key
                    fieldname[1] = compute.variable
                    fieldname[2] = "Constant"
                    if Data_Manager.has_key(fieldname[1] * "NP1")
                        fieldname[2] = "NP1"
                    end
                    compute_name = string(key)
                    compute_params = compute
                    global_var = true
                    if compute.compute_class == "Node_Set_Data"
                        nodeset = compute.node_set
                        num_nodes = length(nsets[nodeset])
                        if num_nodes > 1 && compute.calculation_type === nothing
                            if num_nodes > 10
                                @warn "Compute $key references $num_nodes nodes and will create output entries for each of them in $output_name, make sure this is intendend!"
                            end
                            multi_ids = true
                            node_ids = nsets[nodeset]
                        end
                    elseif compute.compute_class == "Nearest_Point_Data"
                        #find neares_point_id and reduce over cores

                        # owned nodes only, so exactly one rank reports the point
                        coor = Data_Manager.get_field("Coordinates")[1:Data_Manager.get_nnodes(),
                                                                     :]
                        point = [compute.x, compute.y, compute.z]
                        tree = KDTree(coor'; leafsize = 2)
                        nearest_point_id, nearest_point_distance = nn(tree, point)
                        if Data_Manager.get_mpi_active()
                            min_global_distance = find_and_set_core_value_min(Data_Manager.get_comm(),
                                                                              nearest_point_distance)
                            if min_global_distance != nearest_point_distance
                                #Point on other core is closer to point
                                nodeset = Int64[]
                            else
                                nodeset = [nearest_point_id]
                            end
                        else
                            nodeset = [nearest_point_id]
                        end
                    end
                end
            end
            # end

            # One resolved key for both lookups: the field class (false) decides how the
            # field is written, the vartype (true) is the scalar element type.
            field_key = fieldname[2] == "Constant" ? fieldname[1] :
                        fieldname[1] * fieldname[2]
            field_type = Data_Manager.get_field_type(field_key, false)
            sample_type = Data_Manager.get_field_type(field_key, true)

            bond_var = is_bond_field_type(field_type)

            if bond_var && global_var
                @abort "Field $(fieldname[1]) is a bond field and cannot be used as a global compute."
            end

            if !bond_var && !(field_type in [
                     "NodeScalarField",
                     "NodeVectorField",
                     "NodeTensorField",
                     "Element_Field"
                 ])
                @abort "Fieldtype $field_type of field $(fieldname[1]) is not supported."
            end

            datafield = Data_Manager.get_field(fieldname[1], fieldname[2])
            sizedatafield = size(datafield)
            if isempty(sizedatafield)
                @abort "No field " * fieldname[1] * " exists."
                return nothing
            end

            # A bond field is stored per node, so its component layout sits one level
            # down. Strip the neighbour dimension and reuse the nodal logic on the rest.
            if bond_var
                component_size = bond_component_size(datafield)
                n_sizedata = length(component_size) + 1
                sizedatafield = (sizedatafield[1], component_size...)
            else
                n_sizedata = length(sizedatafield)
            end

            output_template = Dict("fieldname" => fieldname[1],
                                   "time" => fieldname[2],
                                   "global_var" => global_var,
                                   "bond_var" => bond_var,
                                   "compute_params" => compute_params,
                                   "nodeset" => nodeset)

            for node_id in node_ids
                base_name = global_var ? compute_name : fieldname[1]
                if multi_ids
                    base_name *= "_" * string(node_id)
                end
                if fieldname[1] == "State Variables"
                    nstatev = n_sizedata == 1 ? 1 : sizedatafield[2]
                    for dof in 1:nstatev
                        temp_name = base_name * "_" * string(dof)
                        if multi_ids
                            temp_name *= "_" * string(node_id)
                        end
                        output_dict = copy(output_template)
                        output_dict["dof"] = dof
                        output_dict["type"] = sample_type
                        output_mapping[id]["Fields"][temp_name] = output_dict
                    end
                elseif n_sizedata == 1
                    output_dict = copy(output_template)
                    if !bond_var
                        output_dict["dof"] = 1
                    end
                    output_dict["type"] = sample_type
                    output_mapping[id]["Fields"][base_name] = output_dict
                elseif n_sizedata == 2
                    i_ref_dof = sizedatafield[2]
                    for dof in 1:i_ref_dof
                        temp_name = base_name * get_paraview_coordinates(dof, i_ref_dof)
                        output_dict = copy(output_template)
                        output_dict["dof"] = dof
                        output_dict["type"] = sample_type
                        output_mapping[id]["Fields"][temp_name] = output_dict
                    end
                elseif n_sizedata == 3
                    i_ref_dof = sizedatafield[2]
                    j_ref_dof = sizedatafield[3]
                    for i_dof in 1:i_ref_dof
                        for j_dof in 1:j_ref_dof
                            temp_name = base_name *
                                        get_paraview_coordinates(i_dof, i_ref_dof)
                            temp_name *= get_paraview_coordinates(j_dof, j_ref_dof)
                            output_dict = copy(output_template)
                            output_dict["i_dof"] = i_dof
                            output_dict["j_dof"] = j_dof
                            output_dict["type"] = sample_type
                            output_mapping[id]["Fields"][temp_name] = output_dict
                        end
                    end
                end
            end
        end
    end
    return output_mapping
end

"""
    initialize_data(filename, filedirectory, comm; no_strict = false, raw_deck = nothing)

Initialize data.

# Arguments
- `filename::String`: The name of the input file.
- `filedirectory::String`: The directory of the input file.
- `comm::MPI.Comm`: The MPI communicator
- `no_strict::Bool`: Report unknown input keys as warnings instead of errors.
- `raw_deck`: The already parsed yaml file, if any (it is not parsed again).
# Returns
- `input::PeriLabInput`: The typed input
- `steps::Vector{Int64}`: The solver steps
"""
function initialize_data(filename::String,
                         filedirectory::String,
                         comm::MPI.Comm;
                         no_strict::Bool = false, raw_deck = nothing)
    Data_Manager.set_directory(filedirectory)
    @timeit "MPI init data" begin
        Data_Manager.set_rank(MPI.Comm_rank(comm))
        Data_Manager.set_max_rank(MPI.Comm_size(comm))
        Data_Manager.set_comm(comm)
    end
    input = read_input_deck(filename; directory = filedirectory, no_strict = no_strict,
                            raw_deck = raw_deck)
    @timeit "init_data" init_data(input, filedirectory, comm)
    steps = solver_steps(input)
    return input, steps
end

"""
    init_orientations(blocks::Dict{String,BlockParams})

Initialize orientations.
"""
function init_orientations(blocks::Dict{String,BlockParams})
    set_angles(blocks)
    rotation::Bool = Data_Manager.get_rotation()
    element_rotation::Bool = Data_Manager.get_element_rotation()

    if !rotation && !element_rotation
        return
    end
    dof = Data_Manager.get_dof()
    orientations = Data_Manager.create_constant_node_vector_field("Orientations", Float64,
                                                                  3)
    rotation_tensor_field = Data_Manager.create_constant_node_tensor_field("Rotation Tensor",
                                                                           Float64,
                                                                           dof)
    angles = Data_Manager.get_field("Angles")

    # ghost nodes too: their rotation is used by the owned nodes (e.g. heat transfer faces)
    for iID in axes(angles, 1)
        rotation_tensor_field[iID, :, :] = rotation_tensor(angles[iID, :], dof)

        if dof == 2
            orientations[iID, :] = vcat(rotation_tensor_field[iID, :, 1], 0)
        elseif dof == 3
            orientations[iID, :] = rotation_tensor_field[iID, :, 1]
        end
    end
end

"""
    init_write_results(input::PeriLabInput, output_dir::String, path::String, PERILAB_VERSION::String, qa_vector::Vector{String}, reuse::Bool)

Initialize write results.

# Arguments
- `input::PeriLabInput`: The typed input deck
- `output_dir::String`: The output directory.
- `path::String`: The path
- `PERILAB_VERSION::String`: The PeriLab version
- `qa_vector::Vector{String}`: Additional QA records
# Returns
- `result_files::Array`: The result files
- `outputs::Dict`: The outputs
"""
function init_write_results(input::PeriLabInput,
                            output_dir::String,
                            path::String,
                            PERILAB_VERSION::String,
                            qa_vector::Vector{String}, reuse::Bool)
    empty!(force_history)
    filenames = output_filenames(input.sections.outputs, output_dir)
    if length(filenames) == 0
        @warn "No output file or output defined"
    end
    result_files::Vector{Dict} = []

    nnodes = Data_Manager.get_nnodes()
    # Responder nodes go into the file only when bonds are exported: a bond crossing a
    # rank boundary has to reference its partner, and exodus validates connectivity
    # against the nodes of the file. Without bond export the file keeps to the master
    # nodes, which is what a plain point run needs and what it always did.
    coordinates = Data_Manager.get_field("Coordinates")
    # Master nodes first, responder nodes after them. Taken from the data manager rather
    # than from the size of the coordinate field, which may hold further rows.
    n_total_nodes = nnodes + Data_Manager.get_num_responder()
    # Collected index by index on purpose: the node map has to line up position for
    # position with the rows of the coordinate matrix, because epu matches nodes across
    # the per-rank files through it. Slicing the return value of loc_to_glob would rely
    # on its iteration order, which is not the index order for every container type.
    global_ids = [Data_Manager.loc_to_glob(i) for i in 1:n_total_nodes]
    owned_global_ids = global_ids[1:nnodes]
    dof = Data_Manager.get_dof()
    nnsets = Data_Manager.get_nnsets()
    nlist = Data_Manager.get_nlist()
    block_Id = Data_Manager.get_field("Block_Id")

    comm = Data_Manager.get_comm()

    block_name_list = Data_Manager.get_block_name_list()
    block_id_list = Data_Manager.get_block_id_list()

    if Data_Manager.get_mpi_active()
        all_block_name_list = gather_values(comm, block_name_list)
        all_block_id_list = gather_values(comm, block_id_list)
        if Data_Manager.get_rank() == 0
            block_name_list = unique(vcat(all_block_name_list...))
            block_id_list = unique(vcat(all_block_id_list...))
        end
        block_name_list = broadcast_value(comm, block_name_list)
        block_id_list = broadcast_value(comm, block_id_list)

        #sort the block_name_list based on the ids in the block_id_list
        sorted_indices = sortperm(block_id_list)  # Get the indices that sort b
        block_name_list = block_name_list[sorted_indices]   # Reorder a using these indices
    end

    nsets = Data_Manager.get_nsets()
    outputs = get_results_mapping(input, path)

    # Block ids of the locally owned nodes only. Ghost entries would produce bonds and
    # block members the exodus file was not initialised for.
    local_block_Id = block_Id[1:nnodes]
    n_blocks = length(block_name_list)

    topology = nothing
    fem_block = nothing
    elem_global_ids = nothing
    num_fem_elements = 0

    if Data_Manager.fem_active()
        topology = Data_Manager.get_field("FE Topology")
        fem_block = Data_Manager.get_field("FEM Block")
        num_fem_elements = Data_Manager.get_num_elements()
        num_nodes_in_topo = length(unique(topology))
        elem_global_ids = Data_Manager.loc_to_glob(1:(num_fem_elements + nnodes - num_nodes_in_topo))
    end

    # Output node sets stay on the master nodes: a set built from the responder nodes as
    # well would make a Node_Set_Data compute count a shared node once per rank. They are
    # a copy: the Data_Manager node sets keep their global ids for the boundary conditions
    # of later solver steps.
    nsets = Dict{String,Vector{Int64}}(name =>
                                           Data_Manager.get_local_nodes(intersect(owned_global_ids,
                                                                                  nodes))
                                       for (name, nodes) in nsets)
    for output in values(outputs), field in values(output["Fields"])
        if field["global_var"] && field["compute_params"].compute_class == "Node_Set_Data"
            field["nodeset"] = nsets[field["nodeset"]]
        end
    end

    # Bond blocks per output file: the same object supplies the element and block counts
    # at initialisation, the connectivity, and the per-step values, so the three can
    # never drift apart.
    bond_blocks_per_file = Dict{Int64,OrderedDict{Int64,BondBlock}}()
    bond_counts_per_file = Dict{Int64,Int64}()
    n_file_nodes_per_file = Dict{Int64,Int64}()

    for (id, filename) in enumerate(filenames)
        rank = Data_Manager.get_rank()
        max_rank = Data_Manager.get_max_rank()
        if ".e" == filename[(end - 1):end]
            if Data_Manager.get_mpi_active()
                filename = filename *
                           "." *
                           string(max_rank) *
                           "." *
                           get_mpi_rank_string(rank, max_rank)
            end
            outputs[id]["Output File Type"] = "Exodus"

            _, bond_fields, _ = split_output_fields(outputs[id]["Fields"])

            # Bond variables need the bond blocks. If the user asked for bond output but
            # not for "Bond Export", switch it on — but only the export itself, never a
            # block selection: an explicit "Bond Blocks" entry stays authoritative, and
            # absence still means "all blocks".
            if !isempty(bond_fields) && !get(outputs[id], "Bond Export", false)
                @info "Bond output variables requested, enabling bond export for $filename"
                outputs[id]["Bond Export"] = true
            end

            bond_blocks, n_bond_elements,
            n_bond_blocks = init_bond_information_export(local_block_Id,
                                                         n_blocks,
                                                         nlist,
                                                         outputs[id])
            bond_blocks_per_file[id] = bond_blocks
            bond_counts_per_file[id] = n_bond_elements

            # Only a bond export needs the responder nodes in the file.
            #
            # DIAGNOSTIC: set PERILAB_FORCE_RESPONDER_NODES=true to put the responder
            # nodes into the file even without a bond export. The file then has more
            # nodes than SPHERE elements, exactly as in the bond case, but carries no
            # BAR2 blocks. If the component shift in the merged file shows up like this
            # too, it comes from the node/element count difference; if it does not, it
            # comes from the bond blocks.
            force_responder = lowercase(get(ENV, "PERILAB_FORCE_RESPONDER_NODES",
                                            "false")) == "true"
            n_file_nodes = (n_bond_elements > 0 || force_responder) ? n_total_nodes :
                           nnodes
            n_file_nodes_per_file[id] = n_file_nodes
            if force_responder && n_bond_elements == 0
                @info "PERILAB_FORCE_RESPONDER_NODES: file gets $n_file_nodes nodes " *
                      "for $nnodes point elements, no bond blocks"
            end

            if reuse
                push!(result_files,
                      open_result_file(filename))
            else
                push!(result_files,
                      create_result_file(filename,
                                         n_file_nodes,
                                         dof,
                                         n_blocks + n_bond_blocks,
                                         nnsets,
                                         num_fem_elements + n_bond_elements,
                                         topology;
                                         num_owned_nodes = nnodes,
                                         compression = get(outputs[id], "Compression",
                                                           false)))
            end
        elseif ".csv" == filename[(end - 3):end]
            if rank == 0
                if reuse
                    push!(result_files,
                          open_csv_result_file(filename))
                else
                    push!(result_files, create_result_file(filename, outputs[id]))
                end
            else
                push!(result_files,
                      Dict("filename" => filename, "file" => nothing, "type" => "CSV"))
            end
            outputs[id]["Output File Type"] = "CSV"
        end
    end

    for id in eachindex(result_files)
        if result_files[id]["type"] == "Exodus"
            bond_blocks = get(bond_blocks_per_file, id,
                              OrderedDict{Int64,BondBlock}())
            _, bond_fields, _ = split_output_fields(outputs[id]["Fields"])
            bond_output_names::Vector{String} = collect(keys(sort!(OrderedDict(bond_fields))))

            n_file_nodes = get(n_file_nodes_per_file, id, nnodes)
            coords = vcat(transpose(coordinates[1:n_file_nodes, :]))
            file_global_ids = global_ids[1:n_file_nodes]

            # Collective: every rank has to reach this, also one without bonds.
            element_ids = isnothing(elem_global_ids) ? owned_global_ids : elem_global_ids
            bond_offset = bond_element_id_offset(element_ids,
                                                 get(bond_counts_per_file, id, 0))

            if !reuse
                result_files[id]["file"] = init_results_in_exodus(result_files[id]["file"],
                                                                  dof,
                                                                  outputs[id],
                                                                  coords,
                                                                  local_block_Id,
                                                                  block_name_list,
                                                                  nsets,
                                                                  file_global_ids,
                                                                  PERILAB_VERSION,
                                                                  qa_vector,
                                                                  fem_block,
                                                                  topology,
                                                                  elem_global_ids;
                                                                  bond_blocks = bond_blocks,
                                                                  bond_output_names = bond_output_names,
                                                                  bond_id_offset = bond_offset)
            end

            # The bond blocks are needed again for every write, so they stay with the
            # result file rather than being rebuilt per step.
            result_files[id]["bond_blocks"] = bond_blocks
            result_files[id]["n_blocks"] = n_blocks
            result_files[id]["n_file_nodes"] = n_file_nodes
            # epu has to sum the shared nodes only when responder nodes were written.
            result_files[id]["responder_nodes"] = n_file_nodes > nnodes
        end

        if outputs[id]["flush_file"]
            close_result_file(result_files[id])
        end
    end

    return result_files, outputs
end

"""
    set_output_frequency(input::PeriLabInput, nsteps::Int64, step_id::Int64, reuse::Bool)

Sets the output frequency.

# Arguments
- `input::PeriLabInput`: The typed input deck
- `nsteps::Int64`: The number of steps
- `step_id::Int64`: The step id
"""
function set_output_frequency(input::PeriLabInput,
                              nsteps::Int64,
                              step_id::Int64,
                              reuse::Bool)
    frequencies = output_frequencies(input.sections.outputs, nsteps, step_id)
    if step_id <= 1 && !reuse
        output_frequency = Dict{String,Int64}[]
        for id in eachindex(frequencies)
            push!(output_frequency,
                  Dict{String,Int64}("Counter" => 0,
                                     "Output Frequency" => frequencies[id],
                                     "Step" => 1))
        end
    else
        output_frequency = Data_Manager.get_output_frequency()
        for id in eachindex(frequencies)
            output_frequency[id]["Output Frequency"] = frequencies[id]
            output_frequency[id]["Counter"] = 0
        end
    end
    Data_Manager.set_output_frequency(output_frequency)
end

"""
    set_fallback_output_frequency(input::PeriLabInput, nsteps::Int64, step_id::Int64, dt::Float64, fallback_dt::Float64)

Sets the output frequencies and counters when a fallback solver with `nsteps`
steps of `fallback_dt` takes over from steps of `dt`; see
`InputDeck.fallback_output_frequencies`.
"""
function set_fallback_output_frequency(input::PeriLabInput, nsteps::Int64, step_id::Int64,
                                       dt::Float64, fallback_dt::Float64)
    output_frequency = Data_Manager.get_output_frequency()
    frequencies,
    counters = fallback_output_frequencies(input.sections.outputs, nsteps, step_id,
                                           Int64[o["Output Frequency"]
                                                 for o in output_frequency],
                                           Int64[o["Counter"] for o in output_frequency],
                                           dt, fallback_dt)
    for id in eachindex(output_frequency)
        output_frequency[id]["Output Frequency"] = frequencies[id]
        output_frequency[id]["Counter"] = counters[id]
    end
    Data_Manager.set_output_frequency(output_frequency)
end

"""
    write_results(result_files::Vector{Any}, time::Float64, max_damage::Float64, outputs::Dict)

Write results.

# Arguments
- `result_files::Vector{Any}`: The result files
- `time::Float64`: The time
- `max_damage::Float64`: The maximum damage
- `outputs::Dict`: The outputs
# Returns
- `result_files::Vector{Any}`: The result files
"""
function write_results(result_files::Vector{Dict},
                       time::Float64,
                       max_damage::Float64,
                       outputs::Dict)
    for id in eachindex(result_files)
        output_type = outputs[id]["Output File Type"]
        # step 1 ist the zero step?!
        # typed as in `OutputParams`; compared untyped, `time` would be boxed every step
        if outputs[id]["write_after_damage"]::Bool && max_damage == 0.0
            continue
        end
        if outputs[id]["start_time"]::Float64 > time ||
           outputs[id]["end_time"]::Float64 < time
            continue
        end
        output_frequency = Data_Manager.get_output_frequency()
        output_frequency[id]["Counter"] += 1
        if output_frequency[id]["Counter"] == output_frequency[id]["Output Frequency"]
            output_frequency[id]["Step"] += 1

            nodal_outputs, bond_outputs,
            global_outputs = split_output_fields(outputs[id]["Fields"])

            if outputs[id]["flush_file"] &&
               ((Data_Manager.get_rank() == 0 && output_type == "CSV") ||
                output_type == "Exodus")
                open_result_file(result_files[id])
            end

            if output_type == "Exodus" && result_files[id]["type"] == "Exodus"
                wrote_time = false

                if length(nodal_outputs) > 0
                    result_files[id]["file"] = write_step_and_time(result_files[id]["file"],
                                                                   output_frequency[id]["Step"],
                                                                   time)
                    wrote_time = true
                    result_files[id]["file"] = write_nodal_results_in_exodus(result_files[id]["file"],
                                                                             output_frequency[id]["Step"],
                                                                             nodal_outputs)
                    check_finite_outputs(nodal_outputs, time)
                end

                if length(bond_outputs) > 0
                    if !wrote_time
                        result_files[id]["file"] = write_step_and_time(result_files[id]["file"],
                                                                       output_frequency[id]["Step"],
                                                                       time)
                        wrote_time = true
                    end
                    bond_blocks = get(result_files[id], "bond_blocks",
                                      OrderedDict{Int64,BondBlock}())
                    n_blocks = get(result_files[id], "n_blocks", 0)
                    nnodes = Data_Manager.get_nnodes()
                    block_Id = Data_Manager.get_field("Block_Id")
                    result_files[id]["file"] = write_bond_results_in_exodus(result_files[id]["file"],
                                                                            output_frequency[id]["Step"],
                                                                            bond_outputs,
                                                                            bond_blocks,
                                                                            block_Id[1:nnodes],
                                                                            n_blocks)
                end
            end

            if length(global_outputs) > 0
                global_values = get_global_values(global_outputs)
                if output_type == "Exodus"
                    result_files[id]["file"] = write_global_results_in_exodus(result_files[id]["file"],
                                                                              output_frequency[id]["Step"],
                                                                              global_values)
                end
                if Data_Manager.get_rank() == 0
                    if output_type == "CSV"
                        write_global_results_in_csv(result_files[id]["file"],
                                                    time,
                                                    global_values)
                    end
                end
            end

            if outputs[id]["flush_file"] &&
               ((Data_Manager.get_rank() == 0 && output_type == "CSV") ||
                output_type == "Exodus")
                close_result_file(result_files[id])
            end
            output_frequency[id]["Counter"] = 0
        end
    end

    return result_files
end

"""
    get_global_values(output::Dict,)

Get global values.

# Arguments
- `output::Dict`: The output
# Returns
- `global_values::Vector`: The global values
"""
function get_global_values(output::Dict)
    global_values = []
    block_ids = Data_Manager.get_block_id_list()
    block_name_list = Data_Manager.get_block_name_list()
    for varname in keys(sort!(OrderedDict(output)))
        compute = output[varname]["compute_params"]
        compute_class = compute.compute_class
        calculation_type = something(compute.calculation_type, "Single_Point")
        fieldname = compute.variable
        extra_equation = compute.equation
        field_type = Float64
        if Data_Manager.has_key(fieldname * "NP1")
            field_type = Data_Manager.get_field_type(fieldname * "NP1")
        else
            field_type = Data_Manager.get_field_type(fieldname)
        end
        global_value = field_type(0)
        nnodes = 0
        dof::Int64 = 1
        if haskey(output[varname], "dof")
            dof = output[varname]["dof"]
        else
            dof = [output[varname]["i_dof"], output[varname]["j_dof"]]
        end
        if compute_class == "Block_Data"
            if compute.block === nothing
                @abort "Missing Block for compute class $varname"
            end
            block = compute.block
            if block in block_name_list
                block_id = block_ids[findfirst(==(block), block_name_list)]
                global_value,
                nnodes = calculate_block(fieldname, dof,
                                         calculation_type, block_id)
            else
                if Data_Manager.get_max_rank() <= 1
                    error("ERROR: Block name '$block' not found. Available blocks: $(join(block_name_list, ", "))")
                end
            end
        elseif compute_class == "Node_Set_Data"
            global_value,
            nnodes = calculate_nodelist(fieldname, dof,
                                        calculation_type, output[varname]["nodeset"])
        elseif compute_class == "Nearest_Point_Data"
            neares_point_id = output[varname]["nodeset"]
            global_value,
            nnodes = calculate_nodelist(fieldname, dof,
                                        calculation_type, neares_point_id)
        end
        if Data_Manager.get_mpi_active()
            global_value = find_global_core_value!(global_value, calculation_type, nnodes)
        end
        if !isnothing(extra_equation)
            global x = global_value
            global_value = eval(Meta.parse(extra_equation))
        end
        if !all(isfinite, global_value)
            NAN_DETECTED[] = true
            @abort "Global output $varname is $global_value at t = $(Data_Manager.get_current_time()) s; the results are invalid (often a time step above the stable one: check Fixed dt and Safety Factor)."
        end
        occursin("Force", fieldname) && check_force_jump(varname, global_value)
        append!(global_values, global_value)
    end
    return global_values
end

"""
    check_force_jump(varname, value)

Warns once per output if a global force output jumps by more than a factor of 100 above
the largest value of the earlier outputs, e.g. non-physical spikes before a complete
failure or an unstable time step.
"""
function check_force_jump(varname::String, value)
    v = maximum(abs, value)
    previous = get(force_history, varname, 0.0)
    previous < 0 && return # warned already
    if previous > 0 && v > 100 * previous
        @warn "Global output $varname jumped to $v at t = $(Data_Manager.get_current_time()) s, more than 100 times its largest earlier value $previous. Check for non-physical spikes (complete failure, unstable time step, contact)."
        force_history[varname] = -1.0
    else
        force_history[varname] = max(previous, v)
    end
end

"""
    check_finite_outputs(nodal_outputs::Dict, time::Float64)

Aborts if a nodal output has NaN or Inf at an active node (inactive nodes may hold NaN as
"undefined", e.g. Crystallinity before printing; fields registered with
`Data_Manager.allow_nonfinite` use NaN/Inf as a value of their own). Covers every field
written, in every solver.
"""
function check_finite_outputs(nodal_outputs::Dict, time::Float64)
    nnodes = Data_Manager.get_nnodes()
    active = Data_Manager.has_key("Active") ? Data_Manager.get_field("Active") : nothing
    for (varname, out) in nodal_outputs
        Data_Manager.nonfinite_allowed(out["fieldname"]) && continue
        field = Data_Manager.get_field(out["fieldname"], out["time"])
        column = haskey(out, "dof") ? view(field, :, out["dof"]) :
                 view(field, :, out["i_dof"], out["j_dof"])
        # function barrier: the field type is unknown here, the loop is compiled per type
        i = first_nonfinite(column, active, min(nnodes, length(column)))
        i == 0 && continue
        NAN_DETECTED[] = true
        @abort "Output $varname is $(column[i]) at node $(Data_Manager.loc_to_glob(i)) at t = $time s; the results are invalid (often a time step above the stable one: check Fixed dt and Safety Factor)."
    end
end

"First of the nodes `1:n` (only active ones, if `active` is given) whose value is not finite; 0 if none."
function first_nonfinite(column, active, n::Int)
    for i in 1:n
        (isnothing(active) || active[i]) && !isfinite(column[i]) && return i
    end
    return 0
end

"""
    find_global_core_value!(global_value::Union{Int64,Float64}, calculation_type::String, nnodes::Int64)

Find global core value.

# Arguments
- `global_value::Union{Int64,Float64}`: The global value
- `calculation_type::String`: The calculation type
- `nnodes::Int64`: The number of nodes
# Returns
- `global_value::Union{Int64,Float64}`: The global value
"""
function find_global_core_value!(global_value::T,
                                 calculation_type::String,
                                 nnodes::Int64)::Float64 where {T<:Union{Int64,
                                                                         Float64}}
    comm = Data_Manager.get_comm()
    if calculation_type == "Sum"
        return find_and_set_core_value_sum(comm, global_value)
    elseif calculation_type == "Maximum"
        return find_and_set_core_value_max(comm, global_value)
    elseif calculation_type == "Minimum"
        return find_and_set_core_value_min(comm, global_value)
    elseif calculation_type == "Average"
        return find_and_set_core_value_avg(comm, global_value, nnodes)
    elseif calculation_type == "Single_Point"
        return find_and_set_core_value_max(comm, global_value) #TODO: Check if this works
    else
        @warn "Unknown calculation type $calculation_type"
        return 0.0
    end
end

"""
    get_mpi_rank_string(rank::Int64, max_rank::Int64)

Get MPI rank string.

# Arguments
- `value::Int64`: The rank
- `max_rank::Int64`: The max rank
# Returns
- `result::String`: The result
"""
function get_mpi_rank_string(rank::Int64, max_rank::Int64)
    max_rank_length::Int64 = length(string(max_rank))
    rank_length::Int64 = length(string(rank))
    return "0"^(max_rank_length - rank_length) * string(rank)
end

# Block summary columns that name a model of the block
const _BLOCK_MODEL_COLUMNS = Dict("Material" => :material_model, "Damage" => :damage_model,
                                  "Thermal" => :thermal_model,
                                  "Additive" => :additive_model,
                                  "Degradation" => :degradation_model)

function _block_summary_cell(block::BlockParams, column::String)
    column == "Density" && return @sprintf("%.3e", block.density)
    column == "Horizon" && return @sprintf("%.3e", block.horizon)
    field = get(_BLOCK_MODEL_COLUMNS, column, nothing)
    field === nothing && return ""
    return something(getfield(block, field), "")
end

"""
    show_block_summary(models::Vector{String}, blocks::Dict{String,BlockParams}, log_file::String, silent::Bool, comm::MPI.Comm)

Show block summary.

# Arguments
- `models::Vector{String}`: The model categories of the step
- `blocks::Dict{String,BlockParams}`: The blocks of the input deck
- `log_file::String`: The log file
- `silent::Bool`: The silent flag
- `comm::MPI.Comm`: The Comm_rank
"""
function show_block_summary(models::Vector{String},
                            blocks::Dict{String,BlockParams},
                            log_file::String,
                            silent::Bool,
                            comm::MPI.Comm)
    rank = MPI.Comm_rank(comm)
    size = MPI.Comm_size(comm)

    headers = ["Block"]

    for model_name in models
        if model_name != "Pre_Calculation"
            push!(headers, model_name)
        end
    end

    push!(headers, "Density")
    push!(headers, "Horizon")

    if size == 1
        push!(headers, "Num. Nodes")
    end
    # tbd
    #types = [Int64, String, String, String, String, Float64, Float64, Int64]
    #df = DataFrame([header => Vector{t}() for (header, t) in zip(headers, types)])
    #---
    block_Id = Data_Manager.get_field("Block_Id")
    block_name_list = Data_Manager.get_block_name_list()

    if Data_Manager.fem_active()
        push!(headers, "PD/FEM")
    end

    df = DataFrame([header => [] for header in headers])

    for id in eachindex(block_name_list)
        row = [block_name_list[id]]
        for name in headers[2:end]
            if name == "Num. Nodes"
                # get number of nodes
                num_nodes = string(length(findall(x -> x == id, block_Id)))
                push!(row, num_nodes)
            elseif name == "PD/FEM"
                fem = something(blocks[block_name_list[id]].fem, false)
                push!(row, fem ? "FEM" : "PD")
            else
                push!(row, _block_summary_cell(blocks[block_name_list[id]], name))
            end
        end
        push!(df, row)
    end

    # Gather all DataFrames to the root process (rank 0)
    all_dfs = gather_values(comm, df)

    if rank == 0 && size > 1
        merged_df = vcat(all_dfs...)
        blocks = unique(merged_df.Block)
        full_df = DataFrame()
        for block in blocks
            block_rows = filter(row -> row.Block == block, merged_df)
            new_row = block_rows[1, :]
            push!(full_df, new_row)
        end
        if !silent
            pretty_table(full_df; show_first_column_label_only = true)
            stream = get_log_stream(2)
            if !isnothing(stream)
                pretty_table(stream, full_df; show_first_column_label_only = true)
            end
        else
            stream = get_log_stream(1)
            if !isnothing(stream)
                pretty_table(stream, full_df; show_first_column_label_only = true)
            end
        end
    else
        if log_file != ""
            if !silent
                pretty_table(df; show_first_column_label_only = true)
                stream = get_log_stream(2)
                if !isnothing(stream)
                    pretty_table(stream, df; show_first_column_label_only = true)
                end
            else
                stream = get_log_stream(1)
                if !isnothing(stream)
                    pretty_table(stream, df; show_first_column_label_only = true)
                end
            end
        end
    end
end

"""
    show_mpi_summary(log_file::String, silent::Bool, comm::MPI.Comm)

Show MPI summary.

# Arguments
- `log_file::String`: The log file
- `silent::Bool`: The silent flag
- `comm::MPI.Comm`: The comm
"""
function show_mpi_summary(log_file::String,
                          silent::Bool,
                          comm::MPI.Comm)
    size = MPI.Comm_size(comm)

    if size == 1
        return size
    end

    rank = MPI.Comm_rank(comm)

    block_Id = Data_Manager.get_field("Block_Id")
    block_name_list = Data_Manager.get_block_name_list()
    block_id_list = Data_Manager.get_block_id_list()
    if Data_Manager.get_mpi_active()
        all_block_name_list = gather_values(comm, block_name_list)
        all_block_id_list = gather_values(comm, block_id_list)
        if Data_Manager.get_rank() == 0
            block_name_list = unique(vcat(all_block_name_list...))
            block_id_list = unique(vcat(all_block_id_list...))
        end
        block_name_list = broadcast_value(comm, block_name_list)
        block_id_list = broadcast_value(comm, block_id_list)
    end

    nlist = Data_Manager.get_nlist()
    headers = ["Rank"]
    headers = vcat(headers, block_name_list)
    append!(headers, ["Total"])

    df = DataFrame([header => [] for header in headers])

    row = [string(rank)]
    total = 0
    for id in block_id_list
        # get number of nodes
        # num_nodes = string(length(findall(x -> x == id, block_Id)))
        if findall(x -> x == id, block_Id) == []
            push!(row, "")
            continue
        end
        num_nodes = string(length(unique(vcat(nlist[findall(x -> x == id, block_Id)]...))))
        push!(row, num_nodes)
        total += parse(Int64, num_nodes)
    end
    push!(row, string(total))
    push!(df, row)
    # Gather all DataFrames to the root process (rank 0)
    all_dfs = gather_values(comm, df)

    if rank == 0
        merged_df = vcat(all_dfs...)
        if !silent
            pretty_table(merged_df; show_first_column_label_only = true)
            stream = get_log_stream(2)
            if !isnothing(stream)
                pretty_table(stream, merged_df; show_first_column_label_only = true)
            end
        else
            stream = get_log_stream(1)
            if !isnothing(stream)
                pretty_table(stream, df; show_first_column_label_only = true)
            end
        end
    else
        if log_file != ""
            if !silent
                pretty_table(df; show_first_column_label_only = true)
                stream = get_log_stream(2)
                if !isnothing(stream)
                    pretty_table(stream, df; show_first_column_label_only = true)
                end
            else
                stream = get_log_stream(1)
                if !isnothing(stream)
                    pretty_table(stream, df; show_first_column_label_only = true)
                end
            end
        end
    end
end

end
