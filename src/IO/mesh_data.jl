# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

using LinearAlgebra
using AbaqusReader
using DataFrames
using DataStructures: OrderedDict
using TimerOutputs: @timeit
import Gmsh: gmsh

using ..Data_Manager
include("bond_filter.jl")
import .Bond_Filter: apply_bond_filters
using .Rotational_Symmetry: add_rotational_ghosts, rotational_distribution, rotation_matrix,
                            axis_origin
# include("volume.jl")
# include("gcode.jl")
using ..Helpers: fastdot, get_nearest_neighbors, find_inverse_bond_id
using ..Logging_Module: print_table, RUN_STATS
using ..InputDeck: BlockParams, block_by_id, block_angles, PeriLabInput,
                   SurfaceExtrusionParams, mesh_scaling
using ..Geometry: bond_geometry!

#export load_mesh_and_distribute
export init_data

const TOLERANCE = 1.0e-14

"""
    csv_reader(filename::String)

Read csv and return it as a DataFrame.

# Arguments
- `filename::String`: The path to the mesh file.
# Returns
- `csvData::DataFrame`: The csv data a DataFrame.
"""
function csv_reader(filename::String)
    header_line, header = get_header(filename)
    return CSV.read(filename,
                    DataFrame;
                    delim = " ",
                    ignorerepeated = true,
                    header = header,
                    skipto = header_line + 1,
                    comment = "#")
end

include("Mesh_Import/Mesh_Import.jl")
using .Mesh_Import: read_mesh

"""
    init_data(input::PeriLabInput, path::String, comm::MPI.Comm)

Initializes the data for the mesh.

# Arguments
- `input::PeriLabInput`: The typed input deck.
- `path::String`: The path to the mesh file.
- `comm::MPI.Comm`: The MPI communicator.
"""
function init_data(input::PeriLabInput,
                   path::String,
                   comm::MPI.Comm)
    @timeit "init_data - mesh_data.jl" begin
        size = MPI.Comm_size(comm)
        rank = MPI.Comm_rank(comm) + 1
        fem_active::Bool = false
        weights = mixed_rank_weights(input, comm)
        if rank == 1
            @timeit "load_and_evaluate_mesh" distribution,
                                             mesh,
                                             ntype,
                                             overlap_map,
                                             nlist,
                                             bond_norm,
                                             dof,
                                             nsets,
                                             topology,
                                             element_distribution=load_and_evaluate_mesh(input,
                                                                                         path,
                                                                                         size;
                                                                                         weights = weights)
            if !isnothing(element_distribution)
                fem_active = true
            end

            RUN_STATS["nodes"] = length(mesh[!, "x"])
            data = ["Mesh input overview" "" ""
                    "Number of nodes" "."^10 length(mesh[!, "x"])
                    "Geometrical degrees of freedoms" "."^10 dof]
            if fem_active
                data = vcat(data, ["Number of finite elements" "."^10 length(topology)])
            end
            print_table(data)
        else
            dof::Int64 = 0
            distribution = nothing
            element_distribution = nothing
            mesh = DataFrame()
            nlist = nothing
            bond_norm = nothing
            nsets = nothing
            ntype = Dict("controllers" => 0, "responder" => 0)
            overlap_map = nothing
        end
        if size > 1
            @info "Synchronize data over cores"
            fem_active = broadcast_value(comm, fem_active)
            dof = broadcast_value(comm, dof)
            overlap_map = broadcast_value(comm, overlap_map)
            distribution = broadcast_value(comm, distribution)
            nsets = broadcast_value(comm, nsets)
            bond_norm = broadcast_value(comm, bond_norm)
        end
        # the rows (global ids) of this rank's nodes; only the root holds the whole list
        local_rows = size > 1 ? send_rows_from_root_to_core_i(comm, nlist, distribution) :
                     nlist[distribution[rank]]
        num_controller::Int64 = send_single_value_from_vector(comm, 0, ntype["controllers"],
                                                              Int64)
        num_responder::Int64 = send_single_value_from_vector(comm, 0, ntype["responder"],
                                                             Int64)
        Data_Manager.set_dof(dof)
        Data_Manager.set_overlap_map(overlap_map)
        Data_Manager.set_num_controller(num_controller)
        Data_Manager.set_num_responder(num_responder)
        Data_Manager.set_horizon_mesh_scaling(mesh_scaling(input.sections.discretization))
        @debug "Get node sets"
        define_nsets(nsets)
        # defines the order of the global nodes to the local core nodes
        @debug "Set distribution"
        Data_Manager.set_distribution(distribution[rank])
        Data_Manager.set_glob_to_loc(create_global_to_local_mapping(distribution[rank]))
        @timeit "get_local_overlap_map" overlap_map=get_local_overlap_map(overlap_map,
                                                                          distribution,
                                                                          size)
        @debug "Distribution to cores"
        @timeit "distribution_to_cores" distribution_to_cores(comm,
                                                              mesh,
                                                              distribution,
                                                              dof)
        @debug "Distribution of nlist"
        @timeit "distribute_neighborhoodlist_to_cores" distribute_neighborhoodlist_to_cores(comm,
                                                                                            nlist,
                                                                                            distribution;
                                                                                            local_rows)
        if size > 1
            create_bond_overlap_map!(overlap_map, Data_Manager.get_nlist(), distribution,
                                     rank)
        end

        if !isnothing(bond_norm)
            create_and_distribute_bond_norm(comm,
                                            local_rows,
                                            distribution,
                                            bond_norm,
                                            dof)
        end

        contact_basis(input, mesh, comm, rank)

        get_bond_geometry() # gives the initial length and bond damage
        Data_Manager.set_fem(fem_active)
        if fem_active
            @debug "Set and synchronize elements"
            element_distribution = broadcast_value(comm, element_distribution)
            topology = broadcast_value(comm, topology)
            Data_Manager.set_num_elements(length(element_distribution[rank]))
            @debug "Set local topology vector"
            get_local_element_topology(topology[element_distribution[rank]],
                                       distribution[rank])
        end
        @debug "Finish init data"
    end
    # barrier(comm)
    nlist = Data_Manager.get_nlist()
    Data_Manager.set_inverse_nlist(find_inverse_bond_id(nlist))
    mesh = nothing
    return nothing
end

"""
	set_angles(blocks::Dict{String,BlockParams})

Sets the node angles from the block angles of the input deck.

# Arguments
- `blocks::Dict{String,BlockParams}`: The blocks of the input deck
"""
function set_angles(blocks::Dict{String,BlockParams})
    block_ids = Data_Manager.get_field("Block_Id")
    mesh_block_ids = unique(block_ids)
    mesh_angles = false
    if "Angles" in Data_Manager.get_all_field_keys()
        Data_Manager.set_rotation(true)
        mesh_angles = true
    end
    if "Element Angles" in Data_Manager.get_all_field_keys()
        Data_Manager.set_element_rotation(true)
    end

    block_rotation = false
    dof = Data_Manager.get_dof()
    for block in mesh_block_ids
        if block_angles(block_by_id(blocks, block)..., dof) !== nothing
            block_rotation = true
            break
        end
    end
    if block_rotation
        if mesh_angles
            @warn "Angles defined in mesh will be overwritten by block angles"
        end
        Data_Manager.set_rotation(true)
        angles = Data_Manager.create_constant_node_vector_field("Angles", Float64, dof)

        for iID in eachindex(block_ids) # ghost nodes included
            angles_global = block_angles(block_by_id(blocks, block_ids[iID])..., dof)
            if isnothing(angles_global)
                angles_global = 0.0
            end
            angles[iID, :] .= angles_global
        end
    end
end

"""
    create_and_distribute_bond_norm(comm::MPI.Comm, local_rows::NestedNeighborhoodList, distribution::Vector{Vector{Int64}}, bond_norm, dof::Int64)

Creates "Bond Norm" from the global bond norms of `apply_bond_filters` and the local
list of the contact bonds ("FilteredNeighborhoodlist", the bond indices with a nonzero norm).

# Arguments
- `comm::MPI.Comm`: MPI communicator
- `local_rows::NestedNeighborhoodList`: The global neighborhood list rows of this rank
- `distribution::Vector{Vector{Int64}}`: The distribution
- `bond_norm`: The global bond norms
- `dof::Int64`: The degree of freedom
"""
function create_and_distribute_bond_norm(comm::MPI.Comm,
                                         local_rows::NestedNeighborhoodList,
                                         distribution::Vector{Vector{Int64}},
                                         bond_norm,
                                         dof::Int64)
    bond_norm_field = Data_Manager.create_constant_bond_vector_state("Bond Norm", Float64,
                                                                     dof)
    # the local rows hold the bonds to neighbors on this rank (see the neighborhood list)
    local_nodes = distribution[MPI.Comm_rank(comm) + 1]
    on_rank = Set(local_nodes)
    for (iID, node) in enumerate(local_nodes)
        bond_norm_field[iID] .= bond_norm[node][[nID in on_rank for nID in local_rows[iID]]]
    end
    filtered = [findall(!iszero, bond_norm_field[iID]) for iID in eachindex(local_nodes)]
    Data_Manager.create_field!("FilteredNeighborhoodlist", filtered,
                               "FilteredNeighborhoodlist")
end

function contact_basis(input::PeriLabInput, mesh::DataFrame, comm, rank::Int64)
    input.contact === nothing && return
    ## All coordinates and block Ids are stored at all cores. Reason is, that you might need them for self contact, etc.
    if rank == 1
        mesh_id = ["x", "y"]
        if Data_Manager.get_dof() == 3
            mesh_id = ["x", "y", "z"]
        end
        points = Matrix{Float64}(mesh[:, mesh_id])
        blocks = Vector{Int64}(mesh[:, "block_id"])
    end
    if rank > 1
        blocks = nothing
        points = nothing
    end
    points = broadcast_value(comm, points)
    blocks = broadcast_value(comm, blocks)
    Data_Manager.set_all_positions(points)
    Data_Manager.set_all_blocks(blocks)
end
"""
    get_local_element_topology(topology::Vector{Vector{Int64}}, distribution::Vector{Int64})

Get the local element topology

# Arguments
- `topology::Vector{Vector{Int64}}`: The topology
- `distribution::Vector{Int64}`: The distribution
"""
function get_local_element_topology(topology::Vector{Vector{Int64}},
                                    distribution::Vector{Int64})
    if isempty(topology[1])
        return
    end
    master_len = length(topology[1][:])
    for top in topology
        if length(top) != master_len
            @abort "Only one element type is supported. Please define the same numbers of nodes per element."
            return
            # - new field like the bond field has to be defined for elements in the Data_Manager
            # - can be avoided right now by setting zeros in the topology vector as empty nodes
        end
    end
    topo = Data_Manager.create_constant_free_size_field("FE Topology",
                                                        Int64,
                                                        (length(topology), master_len))
    ilocal = create_global_to_local_mapping(distribution)
    for el_id in eachindex(topology)
        topo[el_id, :] = local_nodes_from_dict(ilocal, topology[el_id])
    end
end

"""
    get_local_overlap_map()

Changes entries in the overlap map from the global numbering to the local computer core one.

# Arguments
- `overlap_map::Dict{Int64, Dict{Int64, String}}`: overlap map with global nodes.
- `distribution::Vector{Vector{Int64}}`: global nodes distribution at cores, needed for the gobal to local mapping
- `ranks Array{Int64}` : number of used computer cores
# Returns
- `overlap_map::Dict{Int64, Dict{Int64, String}}`: returns overlap map with local nodes.

Example:
```julia
get_local_overlap_map(overlap_map, distribution, ranks)  # returns local nodes
```
"""
function get_local_overlap_map(overlap_map,
                               distribution::Vector{Vector{Int64}},
                               ranks::Int64)
    if ranks == 1
        return overlap_map
    end
    for irank in 1:ranks
        ilocal = create_global_to_local_mapping(distribution[irank])
        for jrank in 1:ranks
            if irank != jrank
                overlap_map[irank][jrank]["Responder"] .= local_nodes_from_dict(ilocal,
                                                                                overlap_map[irank][jrank]["Responder"])
                overlap_map[irank][jrank]["Controller"] .= local_nodes_from_dict(ilocal,
                                                                                 overlap_map[irank][jrank]["Controller"])
            end
        end
    end
    return sort!(OrderedDict(overlap_map))
end

"""
    local_nodes_from_dict(create_global_to_local_mapping::Dict{Int,Int}, global_nodes::Vector{Int64})

Changes entries in the overlap map from the global numbering to the local computer core one.

# Arguments
- `create_global_to_local_mapping::Dict{Int,Int}`: global to local mapping
- `global_nodes::Vector{Int64}`: global nodes
# Returns
- `overlap_map::Dict{Int64, Dict{Int64, String}}`: returns overlap map with local nodes.
"""
function local_nodes_from_dict(create_global_to_local_mapping::Dict{Int,Int},
                               global_nodes::Vector{Int64})
    return Int64[create_global_to_local_mapping[global_node]
                 for
                 global_node in global_nodes
                 if haskey(create_global_to_local_mapping, global_node)]
end

"""
    distribute_neighborhoodlist_to_cores(comm::MPI.Comm, nlist, distribution)

Distributes the neighborhood list to the cores.

# Arguments
- `comm::MPI.Comm`: MPI communicator
- `nlist`: neighborhood list
- `distribution Array{Int64}`: global nodes distribution at cores
"""
function distribute_neighborhoodlist_to_cores(comm::MPI.Comm,
                                              nlist,
                                              distribution::Vector{Vector{Int64}};
                                              local_rows = nlist[distribution[MPI.Comm_rank(comm) + 1]])
    send_msg = 0
    length_nlist = Data_Manager.create_constant_node_scalar_field("Number of Neighbors",
                                                                  Int64)
    rank = MPI.Comm_rank(comm)
    if rank == 0
        send_msg = get_number_of_neighbornodes(nlist, false)
    end
    length_nlist .= send_vector_from_root_to_core_i(comm, send_msg, length_nlist,
                                                    distribution)
    local_nlist = get_local_neighbors(Data_Manager.get_local_nodes, copy(local_rows))
    # responder rows only hold the neighbors known on this rank; the bond structure
    # (CSR offsets of all bond fields) follows the local list
    length_nlist .= length.(local_nlist)
    nlist_core = Data_Manager.create_constant_bond_scalar_state("Neighborhoodlist",
                                                                Int64)
    for (id, neighbors) in enumerate(local_nlist)
        nlist_core[id] .= neighbors
    end
    nlist = 0
end

"""
    create_bond_overlap_map!(overlap_map, nlist, distribution, rank)

Adds the flat bond indices exchanged between the ranks to the overlap map. A responder row
only holds the bonds to neighbors that exist on its rank, in the order of the global
neighborhood list. The owner of the node holds the full row, so for every rank it sends
exactly these bonds (`"Bond Controller"`), and the responder receives its whole rows
(`"Bond Responder"`). Indices refer to `flatview` of a bond field.

# Arguments
- `overlap_map`: local overlap map, extended in place
- `nlist::BondScalarState{Int64}`: local neighborhood list
- `distribution::Vector{Vector{Int64}}`: global node ids of all ranks
- `rank::Int64`: this rank, starting at 1
"""
function create_bond_overlap_map!(overlap_map, nlist::BondScalarState{Int64},
                                  distribution::Vector{Vector{Int64}}, rank::Int64)
    ptr = Data_Manager.get_bond_ptr()
    global_ids = distribution[rank]
    for (jrank, maps) in overlap_map[rank]
        jrank == rank && continue
        on_jrank = Set(distribution[jrank])
        maps["Bond Controller"] = Int64[ptr[iID] + jID - 1
                                        for iID in maps["Controller"]
                                        for (jID, nID) in enumerate(nlist[iID])
                                        if global_ids[nID] in on_jrank]
        maps["Bond Responder"] = Int64[bond for iID in maps["Responder"]
                                       for bond in ptr[iID]:(ptr[iID + 1] - 1)]
    end
    return overlap_map
end

"""
    get_local_neighbors(mapping, nlist_core)

Gets the local neighborhood list from the global neighborhood list

# Arguments
- `mapping`: mapping function
- `nlist_core`: global neighborhood list
# Returns
- `nlist_core`: local neighborhood list
"""
function get_local_neighbors(mapping, nlist_core)
    for id in eachindex(nlist_core)
        nlist_core[id] = mapping(nlist_core[id])
    end
    return nlist_core
end

"""
    get_bond_geometry()

Gets the bond geometry
"""
function get_bond_geometry()
    dof = Data_Manager.get_dof()
    nnodes = Data_Manager.get_nnodes()
    nlist = Data_Manager.get_nlist()
    coor = Data_Manager.get_field("Coordinates")
    undeformed_bond = Data_Manager.create_constant_bond_vector_state("Bond Geometry",
                                                                     Float64, dof)
    undeformed_bond_length = Data_Manager.create_constant_bond_scalar_state("Bond Length",
                                                                            Float64)
    bond_geometry!(undeformed_bond,
                   undeformed_bond_length,
                   Vector{Int64}(1:nnodes),
                   nlist,
                   coor)
end

"""
    define_nsets(nsets::Dict{String,Vector{Int64}})

Defines the node sets

# Arguments
- `nsets::Dict{String,Vector{Int64}}`: Node sets read from files
"""
function define_nsets(nsets::Dict{String,Vector{Int64}})
    for nset in keys(nsets)
        Data_Manager.set_nset(nset, nsets[nset])
    end
end

"""
    distribution_to_cores(comm::MPI.Comm, mesh, distribution, dof::Int64)

Distributes the mesh data to the cores

# Arguments
- `comm::MPI.Comm`: MPI communicator
- `mesh`: Mesh
- `distribution Array{Int64}`: global nodes distribution at cores
- `dof::Int64`: Degree of freedom
"""
function distribution_to_cores(comm::MPI.Comm,
                               mesh::DataFrame,
                               distribution::Vector{Vector{Int64}},
                               dof::Int64)
    # init block_id field
    rank = MPI.Comm_rank(comm)
    if rank == 0
        meshdata = check_mesh_elements(mesh, dof)
    else
        meshdata = Dict()
    end
    meshdata = broadcast_value(comm, meshdata)
    # sorted: the broadcast copy of a Dict can iterate in a different order than on the
    # root, and every field is a collective send -> ranks would mix up the fields
    for fieldname in sort!(collect(keys(meshdata)))
        field_dof = length(meshdata[fieldname]["Mesh ID"])
        if field_dof == 1
            datafield = Data_Manager.create_constant_node_scalar_field(fieldname,
                                                                       meshdata[fieldname]["Type"])
        else
            datafield = Data_Manager.create_constant_node_vector_field(fieldname,
                                                                       meshdata[fieldname]["Type"],
                                                                       field_dof)
        end
        for (localDof, mesh_id) in enumerate(meshdata[fieldname]["Mesh ID"])
            if rank == 0
                send_msg = meshdata[fieldname]["Type"].(mesh[!, mesh_id])
                # example send_msg = Float64.(mesh[!, names(mesh)[idof]])
                # redefine from Float64 standard to Float64 for MPI
            else
                send_msg = 0
            end
            if field_dof == 1
                datafield .= send_vector_from_root_to_core_i(comm, send_msg, datafield,
                                                             distribution)
            else
                datafield[:,
                          localDof] = send_vector_from_root_to_core_i(comm,
                                                                      send_msg,
                                                                      datafield[:,
                                                                                localDof],
                                                                      distribution)
            end
        end
    end
end

"""
    check_mesh_elements(mesh, dof)

Process and analyze mesh data to create an dictionary containing information
about mesh elements for further processing.

# Arguments
- `mesh::DataFrame`: The input mesh data represented as a DataFrame.
- `dof::Int64`: The degrees of freedom (DOF) for the mesh elements.

# Returns
A dictionary containing information about mesh elements, which can be used for
further processing or uploading.

# Example
`julia
mesh_data = DataFrame(x1 = [1.0, 2.0, 3.0], x2 = [4.0, 5.0, 6.0], volume = [10.0, 20.0, 30.0])
dof = 3
result = check_mesh_elements(mesh_data, dof)
"""
function check_mesh_elements(mesh::DataFrame, dof::Int64)
    mnames = names(mesh)
    mesh_info_dict = Dict{String,Dict{String,Any}}()

    for (id, mesh_entry) in enumerate(mnames)
        field_dof = 1
        if ("y" == mesh_entry) ||
           ("z" == mesh_entry) ||
           (mesh_entry[1:(end - 1)] in keys(mesh_info_dict))
            continue
        end

        if "x" == mesh_entry
            name = "Coordinates"
            mesh_id = ["x", "y"]
            if dof == 3
                mesh_id = ["x", "y", "z"]
            end
        elseif "volume" == mesh_entry
            name = "Volume"
            mesh_id = ["volume"]
        elseif "block_id" == mesh_entry
            name = "Block_Id"
            mesh_id = ["block_id"]
        else
            if "_x" == mesh_entry[(end - 1):end]
                if id + 1 <= length(mnames)
                    if mnames[id+1][(end - 1):end] == "_y"
                        name = mesh_entry[1:(end - 2)]
                        mesh_id = [name * "_x", name * "_y"]
                        if dof == 3
                            mesh_id = [name * "_x", name * "_y", name * "_z"]
                        end
                    end
                end
            elseif mesh_entry[(end - 1):end] in ["_y", "_z"]
                continue
            else
                name = mesh_entry
                mesh_id = [name]
            end
        end

        if mesh[1, mesh_id[1]] isa Bool
            vartype = Bool
        elseif name in ["Coordinates", "Volume"]
            vartype = Float64
        else
            vartype = typeof(sum(sum(mesh[:, mid]) for mid in mesh_id))
        end
        mesh_info_dict[name] = Dict{String,Any}("Mesh ID" => mesh_id, "Type" => vartype)
    end
    if !(haskey(mesh_info_dict, "Coordinates"))
        @abort "No coordinates defined"
        return nothing
    end
    if !(haskey(mesh_info_dict, "Block_Id"))
        @abort "No blocks defined"
        return nothing
    end
    if !(haskey(mesh_info_dict, "Volume"))
        @abort "No volumes defined"
        return nothing
    end
    return mesh_info_dict
end

"""
    read_external_topology(filename::String)

Read external topoloy data from a file and return it as a DataFrame.

Elements can have different node counts, so the rows are ragged; shorter rows are
padded with `missing`. Parsed by hand because CSV.jl 1.x drops the fields of rows
longer than the first one instead of widening the table.

# Arguments
- `filename::String`: The path to the mesh file.
# Returns
- `external_topology::DataFrame`: The external topology data as a DataFrame.
"""
function read_external_topology(filename::String)
    if !isfile(filename)
        return nothing
    end
    @info "Read external topology file $filename"
    header_line, _ = get_header(filename)
    rows = [parse.(Int64, split(line))
            for line in Iterators.drop(eachline(filename), header_line)
            if !isempty(strip(line)) && !startswith(strip(line), "#")]
    return DataFrame([[get(row, i, missing) for row in rows]
                      for i in 1:maximum(length, rows)], :auto)
end

"""
    set_dof(mesh::DataFrame)

Set the degrees of freedom (DOF) for the mesh elements.

# Arguments
- `mesh::DataFrame`: The input mesh data represented as a DataFrame.
# Returns
- `dof::Int64`: The degrees of freedom (DOF) for the mesh elements.
"""
function set_dof(mesh::DataFrame)
    if "z" in names(mesh)
        return Int64(3)
    end
    @info "2d problem assumed, please define plane stress or plane strain if needed in Models"
    return Int64(2)
end

"""
    check_for_duplicate_in_dataframe(mesh::DataFrame)

check duplicated entries and throws an error if one is there. If not everything is ok.

# Arguments
- `mesh::DataFrame`: The input mesh data represented as a DataFrame.
"""
function check_for_duplicate_in_dataframe(mesh::DataFrame)
    duplicates = findall(nonunique(mesh))
    if length(duplicates) > 0
        @abort "Mesh contains duplicate nodes! Nodes: $duplicates"
    end
end

"""
    check_types_in_dataframe(mesh::DataFrame)

check if block_id in mesh contains only int.

# Arguments
- `mesh::DataFrame`: The input mesh data represented as a DataFrame.
"""
function check_types_in_dataframe(mesh::DataFrame)
    # check if block_id in mesh contains only int
    if !(eltype(mesh.block_id) <: Integer)
        @abort "block_id in mesh is $(eltype(mesh.block_id)), but it should be an Integer!"
    end
end

"""
    load_and_evaluate_mesh(input::PeriLabInput, path::String, ranksize::Int64)

Load and evaluate the mesh data.

# Arguments
- `input::PeriLabInput`: The typed input deck.
- `path::String`: The path to the mesh file.
- `ranksize::Int64`: The number of ranks.
# Returns
- `distribution::Array{Int64,1}`: The distribution of the mesh elements.
- `mesh::DataFrame`: The mesh data as a DataFrame.
- `ntype::Dict`: The type of the mesh elements.
- `overlap_map::Array{Array{Int64,1},1}`: The overlap map of the mesh elements.
- `nlist::Array{Array{Int64,1},1}`: The neighborhood list of the mesh elements.
- `dof::Int64`: The degrees of freedom (DOF) for the mesh elements.
- `nsets::Dict`: The node sets
- `topology::Int64`::Array{Int64,nelement:nodes}`: The topology of elements.
- `el_distribution::Array{Int64,1}`: The distribution of the finite elements.
"""
function load_and_evaluate_mesh(input::PeriLabInput,
                                path::String,
                                ranksize::Int64;
                                weights::Union{Nothing,Vector{Float64}} = nothing)
    discretization = input.sections.discretization
    if discretization.type == "Abaqus"
        @timeit "read_mesh" mesh, nsets=read_mesh(input, path)
    else
        # Gmsh, Gcode, Text File, Exodus
        @debug "Read node sets"
        @timeit "read_mesh" mesh=read_mesh(input, path)
        nsets = read_node_sets(discretization, path, mesh)
    end
    nnodes = size(mesh, 1) + 1
    mesh, surface_ns = extrude_surface_mesh(mesh, discretization.surface_extrusion)
    if !isnothing(surface_ns)
        for (key, values) in surface_ns
            nsets[key] = Vector{Int64}(values .+ nnodes)
        end
    end
    check_for_duplicate_in_dataframe(mesh)
    check_types_in_dataframe(mesh)
    # rotational symmetry: the node sets above hold slice nodes only; the ghosts follow them
    rs = discretization.rotational_symmetry
    nslice = size(mesh, 1)
    if rs !== nothing
        check_rotational_symmetry(input, mesh, ranksize)
        horizon = maximum(block.horizon for block in values(input.sections.blocks))
        mesh, partner, k = add_rotational_ghosts(mesh, rs, horizon)
        Data_Manager.set_rotational_ghosts(partner, k,
                                           Dict(kk => rotation_matrix(rs.axis,
                                                                kk * rs.sector_angle)
                                                for kk in unique(k)),
                                           axis_origin(rs))
        @info "Rotational symmetry: $nslice slice nodes, $(length(partner)) ghost nodes"
    end

    external_topology = nothing
    topology_file = external_topology_file(discretization, path)
    if !isnothing(topology_file)
        external_topology = read_external_topology(joinpath(path, topology_file))
    end
    if !isnothing(external_topology)
        @info "External topology files was read."
    end
    dof::Int64 = set_dof(mesh)
    @timeit "neighborhoodlist" nlist, _=create_neighborhoodlist(mesh, input.sections.blocks,
                                                                mesh_scaling(discretization),
                                                                dof)
    @debug "Finished init Neighborhoodlist"
    @timeit "apply_bond_filters" nlist, bond_norm=apply_bond_filters(nlist,
                                                                     mesh,
                                                                     discretization.bond_filters,
                                                                     dof)
    topology = nothing
    if !isnothing(external_topology)
        @info "Create a consistent neighborhood list with external topology definition."
        nlist,
        topology = create_consistent_neighborhoodlist(external_topology,
                                                      something(discretization.input_external_topology.add_neighbor_search,
                                                                false),
                                                      nlist,
                                                      dof)
    end
    @debug "Start distribution"
    coor = Matrix{Float64}(mesh[!, names(mesh)[1:dof]])
    @timeit "node_distribution" distribution, ptc,
                                ntype=node_distribution(nlist, coor, ranksize,
                                                        something(discretization.distribution_type,
                                                                  "Coordinate based");
                                                        weights = weights)

    if rs !== nothing
        distribution, ptc, ntype = rotational_distribution(nslice, size(mesh, 1) - nslice)
    end
    el_distribution = nothing
    if input.sections.fem !== nothing && !isnothing(external_topology)
        @debug "Start element distribution"
        el_distribution = element_distribution(topology, ptc, ranksize)
    end
    @debug "Finished distribution"
    @debug "Create Overlap"
    @timeit "overlap_map" overlap_map=create_overlap_map(distribution, ptc, ranksize)
    @debug "Finished Overlap"
    return distribution,
           mesh,
           ntype,
           overlap_map,
           nlist,
           bond_norm,
           dof,
           nsets,
           topology,
           el_distribution
end

"Aborts for what rotational symmetry does not support: MPI, 2D, FEM, contact, damage."
function check_rotational_symmetry(input::PeriLabInput, mesh::DataFrame, ranksize::Int64)
    ranksize == 1 ||
        @abort "Rotational Symmetry runs on one MPI rank only (the slice is small)."
    "z" in names(mesh) || @abort "Rotational Symmetry needs a 3D mesh."
    input.sections.fem === nothing || @abort "Rotational Symmetry does not support FEM."
    input.contact === nothing || @abort "Rotational Symmetry does not support contact."
    isempty(input.damages) || @abort "Rotational Symmetry does not support damage models."
    return nothing
end

function create_consistent_neighborhoodlist(external_topology::DataFrame,
                                            add_neighbor_search::Bool,
                                            nlist::NestedNeighborhoodList,
                                            dof::Int64)
    pd_neighbors::Bool = add_neighbor_search
    number_of_elements = length(external_topology[:, 1])
    topology::Vector{Vector{Int64}} = []
    for i_el in 1:number_of_elements
        push!(topology, collect(skipmissing(external_topology[i_el, :])))
    end
    # creates a field of length highest point number occuring in finite element
    nodes_to_element = [Any[] for _ in 1:maximum(maximum(topology))]
    fe_nodes = Vector{Int64}()
    for (el_id, topo) in enumerate(topology)
        for node in topo
            push!(nodes_to_element[node], el_id)
            push!(fe_nodes, node)
        end
    end
    fe_nodes = unique(fe_nodes)
    for fe_node in fe_nodes
        if !pd_neighbors # deletes the FE neighbor points from the PD points
            for nID in nlist[fe_node]
                index = findfirst(x -> x == fe_node, nlist[nID])
                if !isnothing(index)
                    deleteat!(nlist[nID], index)
                end
            end
            nlist[fe_node] = Int64[]
        end
        for el_id in nodes_to_element[fe_node]
            append!(nlist[fe_node], topology[el_id])
        end
        nlist[fe_node] = unique(nlist[fe_node])
        nlist[fe_node] = filter(x -> x != fe_node, nlist[fe_node])
    end
    return nlist, topology, nodes_to_element
end

"""
    create_neighborhoodlist(mesh::DataFrame, blocks::Dict{String,BlockParams}, scaling::Vector{Float64}, dof::Int64)

Create the neighborhood list of the mesh elements.

# Arguments
- `mesh::DataFrame`: The input mesh data represented as a DataFrame.
- `blocks::Dict{String,BlockParams}`: The blocks of the input deck (horizon per block).
- `scaling::Vector{Float64}`: Horizon scaling per direction.
- `dof::Int64`: The degrees of freedom (DOF) for the mesh elements.
# Returns
- `nlist::Array{Array{Int64,1},1}`: The neighborhood list of the mesh elements.
"""
function create_neighborhoodlist(mesh::DataFrame, blocks::Dict{String,BlockParams},
                                 scaling::Vector{Float64}, dof::Int64)
    coor = names(mesh)
    return neighbors(mesh, blocks, scaling, coor[1:dof])
end

"""
    get_number_of_neighbornodes(nlist::NestedNeighborhoodList)

Get the number of neighbors for each node.

# Arguments
- `nlist::NestedNeighborhoodList`: The neighborhood list of the mesh elements.
# Returns
- `length_nlist::Vector{Int64}`: The number of neighbors for each node.
"""
function get_number_of_neighbornodes(nlist::NestedNeighborhoodList, filtered::Bool)
    len = length(nlist)
    length_nlist = zeros(Int64, len)
    for id in 1:len
        if !filtered && length(nlist[id]) == 0
            @abort "Node $id has no neighbors please check the horizon."
        end
        length_nlist[id] = length(nlist[id])
    end
    return length_nlist
end

"""
    element_distribution(topology::Vector{Vector{Int64}}, ptc::Vector{Int64}, size::Int64)

Create the distribution of the finite elements. Is needed to avoid multiple element calls. Each element should run only one time at the cores.

# Arguments
- `topology::Vector{Vector{Int64}}`: The topology list of the mesh elements.
- `nlist::NestedNeighborhoodList`: The neighborhood list of the mesh elements.
- `size::Int64`: The number of ranks.
# Returns
- `distribution::Vector{Vector{Int64}}`: The distribution of the nodes.
- `etc::Vector{Int64}`: The number of nodes in each rank.
"""
function element_distribution(topology::Vector{Vector{Int64}},
                              ptc::Vector{Int64},
                              size::Int64)
    nelements = length(topology)
    if size == 1
        distribution = [collect(1:nelements)]
        etc::Vector{Int64} = []
    else
        distribution, etc = create_distribution(nelements, size)
        # check if at least one node of an element is at the same core
        temp = []
        for i_core in 1:size
            push!(temp, Vector{Int64}([]))
            #nchunks = length(distribution[i])
            for el_id in distribution[i_core]
                if !(i_core in ptc[topology[el_id]])
                    push!(temp[i_core], el_id)
                end
            end
        end
        for i_core in 1:size
            if length(temp[i_core]) > 0
                for el_id in temp[i_core]
                    # find core with the lowest number of elements on it
                    # first find cores where all the nodes are
                    # check the number of elements at all of these cores
                    # find the core with the lowest number of elements
                    # put the element there
                    min_core = ptc[topology[el_id][argmin(length.(distribution[ptc[topology[el_id]]]))]]
                    push!(distribution[min_core], el_id)
                    distribution[etc[el_id]] = filter(x -> x != el_id,
                                                      distribution[etc[el_id]])
                    etc[el_id] = min_core
                end
            end
        end
    end
    return distribution
end

"""
    node_distribution(nlist::NestedNeighborhoodList, coor, size::Int64, distribution_type)

Create the distribution of the nodes.

# Arguments
- `nlist::NestedNeighborhoodList`: The neighborhood list of the mesh elements.
- `coor::AbstractMatrix{Float64}`: Coordinates, one row per node.
- `size::Int64`: The number of ranks.
- `distribution_type::String`: The distribution type.
# Returns
- `distribution::Vector{Vector{Int64}}`: The distribution of the nodes.
- `ptc::Vector{Int64}`: Defines at which core / rank each node lies.
- `ntype::Dict`: The type of the nodes.
"""
function node_distribution(nlist::NestedNeighborhoodList,
                           coor::AbstractMatrix{Float64},
                           size::Int64,
                           distribution_type::String = "Coordinate based";
                           weights::Union{Nothing,Vector{Float64}} = nothing)
    nnodes = length(nlist)
    ntype = Dict("controllers" => Int64[], "responder" => Int64[])
    if size == 1
        append!(ntype["controllers"], nnodes)
        append!(ntype["responder"], 0)
        return [collect(1:nnodes)], Int64[], ntype
    end

    if weights !== nothing
        distribution, ptc = create_distribution(nnodes, size; weights = weights)
    elseif distribution_type == "Coordinate based"
        distribution, ptc = create_distribution_coordinate_based(coor, nlist, size)
    elseif distribution_type == "Neighbor based"
        distribution, ptc = create_distribution_neighbor_based(nnodes, nlist, size)
    elseif distribution_type == "Node based"
        distribution, ptc = create_distribution_node_based(nnodes, nlist, size)
    else
        distribution, ptc = create_distribution(nnodes, size)
    end
    # check neighborhood & overlap -> all nodes after chunk are overlap
    for i in 1:size
        nchunks = length(distribution[i])
        append!(ntype["controllers"], nchunks)

        tempid = Int64[]
        for j in 1:nchunks
            id = distribution[i][j]
            # find all nodes which are not in chunk
            # add them to list as responder nodes for data exchange
            # findall give the index of the valid statement
            # that means that this indices have to be used to obtain the values
            indices = findall(item -> item != i, ptc[nlist[id]])
            if length(indices) > 0
                append!(tempid, nlist[id][indices])
            end
        end
        # only single new elements where added
        append!(distribution[i], sort!(unique(tempid)))
        append!(ntype["responder"], length(unique(tempid)))
    end
    return distribution, ptc, ntype
end

"""
    _init_overlap_map_(size)

Initialize the overlap map.

# Arguments
- `size::Int64`: The number of ranks.
# Returns
- `overlap_map::Dict{Int64,Dict{Int64,Dict{String,Vector{Int64}}}}`: The overlap map.
"""
function _init_overlap_map_(size)
    #[[[], [[2], [1]], [[2], [5]]], [[[1], [3]], [], [[1, 2], [6, 7]]], [[], [[1, 2], [4, 5]], []]]
    overlap_map = Dict{Int64,Dict{Int64,Dict{String,Vector{Int64}}}}()
    for i in 1:size
        overlap_map[i] = Dict{Int64,Dict{String,Vector{Int64}}}()
        for j in 1:size
            if i != j
                overlap_map[i][j] = Dict{String,Vector{Int64}}("Responder" => Int64[],
                                                               "Controller" => Int64[])
            end
        end
    end

    return overlap_map
end

"""
    create_overlap_map(distribution, ptc, size)

Create the overlap map.

# Arguments
- `distribution::Array{Int64,1}`: The distribution of the nodes.
- `ptc::Array{Int64,1}`: The number of nodes in each rank.
- `size::Int64`: The number of ranks.
# Returns
- `overlap_map::Dict{Int64,Dict{Int64,Dict{String,Vector{Int64}}}}`: The overlap map.
"""
function create_overlap_map(distribution::Vector{Vector{Int64}},
                            ptc::Vector{Int64},
                            size::Int64)
    overlap_map = _init_overlap_map_(size)
    if size == 1
        return overlap_map
    end
    for icoreID in 1:size
        # distribution of nodes at core i
        vector = distribution[icoreID]
        # gives core ids of all nodes not controller at core icoreID
        for jcoreID in 1:size
            if icoreID == jcoreID
                continue
            end
            indices = findall(item -> item == jcoreID, ptc[vector])
            overlap_map[icoreID][jcoreID]["Responder"] = vector[indices]
            overlap_map[jcoreID][icoreID]["Controller"] = vector[indices]
        end
    end
    return overlap_map
end

"""
    create_distribution_node_based(nnodes::Int64,nlist::NestedNeighborhoodList, size::Int64)

Calculate the initial size of each chunk for a nearly equal number of nodes vs. cores this algorithm might lead to the problem, that the last core is not equally loaded

# Arguments
- `nnodes::Int64`: The number of nodes.
- `nlist::NestedNeighborhoodList`: The neighborhood list.
- `size::Int64`: The number of cores.
# Returns
- `distribution::Array{Int64,1}`: The distribution of the nodes.
- `point_to_core::Array{Int64,1}`: The number of nodes in each rank.
"""
function create_distribution_node_based(nnodes::Int64,
                                        nlist::NestedNeighborhoodList,
                                        size::Int64)
    if size > nnodes
        @abort "Number of cores $size exceeds number of nodes $nnodes."
        return nothing, nothing
    end
    chunk_size = div(nnodes, size)
    if size == 1
        return create_distribution(nnodes, size)
    end
    # Split the data into chunks
    distribution = Vector{Vector{Int64}}(undef, size - 1)
    for i in 1:(size - 1)
        distribution[i] = zeros(Int64, chunk_size)
    end
    # this leads to a coupling of elements
    #distribution::Vector{Vector{Int64}} = fill(Vector{Int64}(zeros(Int64, chunk_size)), size - 1)
    push!(distribution, zeros(Int64, chunk_size + nnodes - size * chunk_size))

    point_to_core::Vector{Int64} = zeros(Int64, nnodes)
    not_included_nodes::Vector{Bool} = fill(true, nnodes)
    isize::Int64 = 1

    for iID in 1:nnodes
        if not_included_nodes[iID]
            idx = findfirst(isequal(0), distribution[isize])
            if isnothing(idx)
                isize += 1
                idx = 1
            end
            distribution[isize][idx] = iID
            not_included_nodes[iID] = false
        end # muss das hinter die nächste schleife? -> test über die bool liste
        for jID in nlist[iID]
            if not_included_nodes[jID]
                idx = findfirst(isequal(0), distribution[isize])
                if isnothing(idx)
                    isize += 1
                    idx = 1
                end
                distribution[isize][idx] = jID
                not_included_nodes[jID] = false
            end
        end
    end
    if sum(not_included_nodes) > 0
        @abort "code must be improved"
    end
    for i in 1:size
        point_to_core[distribution[i]] .= i
    end
    return distribution, point_to_core
end

"""
    create_distribution_neighbor_based(nnodes::Int64,nlist::NestedNeighborhoodList, size::Int64)

Calculate the initial size of each chunk for a nearly equal number of nodes vs. cores this algorithm might lead to the problem, that the last core is not equally loaded

# Arguments
- `nnodes::Int64`: The number of nodes.
- `nlist::NestedNeighborhoodList`: The neighborhood list.
- `size::Int64`: The number of cores.
# Returns
- `distribution::Array{Int64,1}`: The distribution of the nodes.
- `point_to_core::Array{Int64,1}`: The number of nodes in each rank.
"""
function create_distribution_neighbor_based(nnodes::Int64,
                                            nlist::NestedNeighborhoodList,
                                            size::Int64)
    if size > nnodes
        @abort "Number of cores $size exceeds number of nodes $nnodes."
        return nothing, nothing
    end

    number_neighbors_sum = sum(length.(nlist))
    number_neighbors_per_core = div(number_neighbors_sum, size)

    if size == 1
        return create_distribution(nnodes, size)
    end
    # chunk_size = div(nnodes, size)
    # Split the data into chunks
    distribution = Vector{Vector{Int64}}()
    distr_sub_vector = Vector{Int64}()
    # for i in 1:size-1
    #     distribution[i] = zeros(Int64, chunk_size)
    # end
    point_to_core::Vector{Int64} = zeros(Int64, nnodes)
    not_included_nodes::Vector{Bool} = fill(true, nnodes)
    number_neighbors::Int64 = 0

    for iID in 1:nnodes
        if not_included_nodes[iID]
            number_neighbors += length(nlist[iID])
            push!(distr_sub_vector, iID)
            not_included_nodes[iID] = false
            if number_neighbors > number_neighbors_per_core
                push!(distribution, distr_sub_vector)
                distr_sub_vector = []
                number_neighbors = 0
            end
        end # muss das hinter die nächste schleife? -> test über die bool liste
        for jID in nlist[iID]
            if not_included_nodes[jID]
                number_neighbors += length(nlist[jID])
                push!(distr_sub_vector, jID)
                not_included_nodes[jID] = false
                if number_neighbors > number_neighbors_per_core
                    push!(distribution, distr_sub_vector)
                    distr_sub_vector = []
                    number_neighbors = 0
                end
            end
        end
    end
    push!(distribution, distr_sub_vector)
    if sum(not_included_nodes) > 0 || length(distribution) != size
        @abort "code must be improved"
    end
    for i in 1:size
        point_to_core[distribution[i]] .= i
    end
    return distribution, point_to_core
end

"""
    create_distribution_coordinate_based(coor, nlist, ranks)

Recursive coordinate bisection: splits the nodes along the longest edge of their
bounding box, weighted by their number of neighbors, until there is one part per rank.
The parts are compact, so few nodes are overlap nodes, independent of the node
numbering of the mesh.

# Arguments
- `coor::AbstractMatrix{Float64}`: Coordinates, one row per node.
- `nlist::NestedNeighborhoodList`: The neighborhood list.
- `ranks::Int64`: The number of ranks.
# Returns
- `distribution::Vector{Vector{Int64}}`: The nodes of each rank, ascending.
- `point_to_core::Vector{Int64}`: The rank of each node.
"""
function create_distribution_coordinate_based(coor::AbstractMatrix{Float64},
                                              nlist::NestedNeighborhoodList,
                                              ranks::Int64)
    nnodes = size(coor, 1)
    if ranks > nnodes
        @abort "Number of cores $ranks exceeds number of nodes $nnodes."
    end
    weight = length.(nlist) .+ 1
    distribution = Vector{Vector{Int64}}(undef, ranks)
    bisect_nodes!(distribution, collect(1:nnodes), 1, ranks, coor, weight)
    point_to_core = zeros(Int64, nnodes)
    for (rank, nodes) in enumerate(distribution)
        sort!(nodes)
        point_to_core[nodes] .= rank
    end
    return distribution, point_to_core
end

# splits `nodes` onto the ranks first_rank:first_rank+ranks-1
function bisect_nodes!(distribution, nodes, first_rank, ranks, coor, weight)
    if ranks == 1
        distribution[first_rank] = nodes
        return
    end
    extent = [maximum(view(coor, nodes, d)) - minimum(view(coor, nodes, d))
              for d in axes(coor, 2)]
    axis = argmax(extent)
    sort!(nodes; by = i -> coor[i, axis])
    left = ranks ÷ 2
    target = sum(view(weight, nodes)) * left / ranks
    split = searchsortedfirst(cumsum(view(weight, nodes)), target)
    # at least one node per rank on both sides
    split = clamp(split, left, length(nodes) - (ranks - left))
    bisect_nodes!(distribution, nodes[1:split], first_rank, left, coor, weight)
    bisect_nodes!(distribution, nodes[(split + 1):end], first_rank + left, ranks - left,
                  coor, weight)
end

"""
    create_distribution(nnodes::Int64, size::Int64; weights = nothing)

Calculate the initial size of each chunk for a nearly equal number of nodes vs. cores this algorithm might lead to the problem, that the last core is not equally loaded

With `weights` (one per rank, `Matrix Backend: Mixed`) the contiguous chunks have the
lengths `round(nnodes · w_r / Σw)`, at least one node each; the last chunk takes the rest.

# Arguments
- `nnodes::Int64`: The number of nodes.
- `size::Int64`: The number of cores.
- `weights::Union{Nothing,Vector{Float64}}`: Relative number of nodes per rank.
# Returns
- `distribution::Array{Int64,1}`: The distribution of the nodes.
- `point_to_core::Array{Int64,1}`: The number of nodes in each rank.
"""
function create_distribution(nnodes::Int64, size::Int64;
                             weights::Union{Nothing,Vector{Float64}} = nothing)
    if size > nnodes
        @abort "Number of cores $size exceeds number of nodes $nnodes."
    end
    weights === nothing || return weighted_distribution(nnodes, weights)
    chunk_size = div(nnodes, size)
    # Split the data into chunks
    distribution = fill(Int64[], size)
    point_to_core = zeros(Int64, nnodes)
    for i in 1:size
        start_idx = (i - 1) * chunk_size + 1
        end_idx = min(i * chunk_size, nnodes)
        if i == size && end_idx < nnodes
            end_idx = nnodes
        end
        distribution[i] = collect(start_idx:end_idx)
        point_to_core[start_idx:end_idx] .= i
    end
    return distribution, point_to_core
end

function weighted_distribution(nnodes::Int64, weights::Vector{Float64})
    size = length(weights)
    distribution = Vector{Vector{Int64}}(undef, size)
    point_to_core = zeros(Int64, nnodes)
    start_idx = 1
    for i in 1:size
        left = nnodes - start_idx + 1
        n = i == size ? left :
            clamp(round(Int64, nnodes * weights[i] / sum(weights)), 1, left - (size - i))
        distribution[i] = collect(start_idx:(start_idx + n - 1))
        point_to_core[distribution[i]] .= i
        start_idx += n
    end
    return distribution, point_to_core
end

"""
    mixed_rank_weights(input::PeriLabInput, comm::MPI.Comm)

Node weights of the ranks for a `Verlet Matrix Based` solver with `Matrix Backend: Mixed`
(`GPU Weight` for ranks on a GPU, else 1); `nothing` for every other solver or one rank.
Collective: every rank calls it.
"""
function mixed_rank_weights(input::PeriLabInput, comm::MPI.Comm)
    MPI.Comm_size(comm) == 1 && return nothing
    steps = input.sections.solver === nothing ?
            collect(values(input.sections.multistep_solver)) : [input.sections.solver]
    i = findfirst(s -> hasproperty(s.options, :matrix_backend) &&
                       s.options.matrix_backend == "Mixed", steps)
    i === nothing && return nothing
    # PD_Matrix (inside Solver_Manager) is loaded after IO, so it is looked up at runtime
    pd_matrix = parentmodule(@__MODULE__).Solver_Manager.PD_Matrix
    return pd_matrix.rank_weights(comm, "Mixed", steps[i].options.gpu_weight)
end

"""
    neighbors(mesh, blocks::Dict{String,BlockParams}, scaling::Vector{Float64}, coor)

Compute the neighbor list for each node in a mesh based on their proximity using a BallTree data structure.

# Arguments
- `mesh`: A mesh data structure containing the coordinates and other information.
- `blocks::Dict{String,BlockParams}`: The blocks of the input deck (horizon per block).
- `scaling::Vector{Float64}`: Horizon scaling per direction.
- `coor`: A vector of coordinate names along which to compute the neighbor list.

# Returns
An array of neighbor lists, where each element represents the neighbors of a node in the mesh.
"""
function neighbors(mesh::DataFrame, blocks::Dict{String,BlockParams},
                   scaling::Vector{Float64}, coor::Union{Vector{Int64},Vector{String}})
    @info "Init Neighborhoodlist"
    nnodes = length(mesh[!, coor[1]])
    dof = length(coor)
    data = zeros(nnodes, dof)
    neighborList = fill(Vector{Int64}([]), nnodes)

    for i in 1:dof
        data[:, i] = values(mesh[!, coor[i]])
    end
    block_ids = unique(mesh[!, "block_id"])
    # TODO include mesh horizon
    horizon = Dict(id => block_by_id(blocks, id)[2].horizon for id in block_ids)
    radius = [horizon[id] for id in mesh[!, "block_id"]]

    return get_nearest_neighbors(1:nnodes, dof, data, data, radius, neighborList;
                                 mesh_scaling = scaling)
end

"""
    glob_to_loc(distribution)

Get the global to local mapping

# Arguments
- `distribution`: The distribution
# Returns
- `create_global_to_local_mapping`: The global to local mapping
"""
function create_global_to_local_mapping(distribution)
    create_global_to_local_mapping = Dict{Int64,Int64}()
    for id in eachindex(distribution)
        create_global_to_local_mapping[distribution[id]] = id
    end
    return create_global_to_local_mapping
end

"""
    extrude_surface_mesh(mesh::DataFrame, extrusion::Union{Nothing,SurfaceExtrusionParams})

extrude the mesh at the surface of the block

# Arguments
- `mesh::DataFrame`: The input mesh data represented as a DataFrame.
- `extrusion::Union{Nothing,SurfaceExtrusionParams}`: The `Surface Extrusion` section, or `nothing`.
"""
function extrude_surface_mesh(mesh::DataFrame,
                              extrusion::Union{Nothing,SurfaceExtrusionParams})
    extrusion === nothing && return mesh, nothing
    direction = extrusion.direction
    step_x = extrusion.step_x
    step_y = extrusion.step_y
    step_z = extrusion.step_z
    number = extrusion.number

    # Finding min and max values for each dimension
    min_x, max_x = extrema(mesh.x)
    min_y, max_y = extrema(mesh.y)
    min_z = 0.0
    max_z = 0.0
    dof = 2
    if "z" in names(mesh)
        min_z, max_z = extrema(mesh.z)
        dof = 3
    end

    if direction == "X"
        coord_min = min_x
        coord_max = max_x
        row_min = min_y
        row_max = max_y
    elseif direction == "Y"
        coord_min = min_y
        coord_max = max_y
        row_min = min_x
        row_max = max_x
    end

    block_id = maximum(mesh.block_id) + 1

    id = 0

    node_sets = Dict("Extruded_1" => [], "Extruded_2" => [])

    for i in (coord_max + step_x):step_x:(coord_max + step_x * number),
        j in row_min:step_y:row_max,
        k in min_z:step_z:max_z
        if direction == "X"
            if dof == 2
                push!(mesh, (x = i, y = j, volume = step_x * step_y, block_id = block_id))
            else
                push!(mesh,
                      (x = i,
                       y = j,
                       z = k,
                       volume = step_x * step_y * step_z,
                       block_id = block_id))
            end
        elseif direction == "Y"
            if dof == 2
                push!(mesh, (x = j, y = i, volume = step_x * step_y, block_id = block_id))
            else
                push!(mesh,
                      (x = j,
                       y = i,
                       z = k,
                       volume = step_x * step_y * step_z,
                       block_id = block_id))
            end
        end
        append!(node_sets["Extruded_1"], [Int64(id)])
        id += 1
    end

    block_id += 1

    for i in (coord_min - step_x):(-step_x):(coord_min - step_x * number),
        j in row_min:step_y:row_max,
        k in min_z:step_z:max_z
        if direction == "X"
            if dof == 2
                push!(mesh, (x = i, y = j, volume = step_x * step_y, block_id = block_id))
            else
                push!(mesh,
                      (x = i,
                       y = j,
                       z = k,
                       volume = step_x * step_y * step_z,
                       block_id = block_id))
            end
        elseif direction == "Y"
            if dof == 2
                push!(mesh, (x = j, y = i, volume = step_x * step_y, block_id = block_id))
            else
                push!(mesh,
                      (x = j,
                       y = i,
                       z = k,
                       volume = step_x * step_y * step_z,
                       block_id = block_id))
            end
        end
        append!(node_sets["Extruded_2"], [Int64(id)])
        id += 1
    end
    return mesh, node_sets
end
