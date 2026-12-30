# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

module Model_Factory

using TimerOutputs: @timeit
using ...Data_Manager
using ...PeriLabExceptions: @abort
using ...Helpers:
                  check_inf_or_nan, find_active_nodes, invert,
                  determinant, matrix_style, eigvals, get_update_nodes,
                  compute_label, each_call
using ...InputDeck: PeriLabInput, ContactInput, CalculationOptions, block_by_id,
                    MODEL_ORDER
using ...ParameterSpec: model_parts
using ...IO.Rotational_Symmetry: synch! as rotational_synch!
include("./Pre_calculation/Pre_Calculation_Factory.jl")
include("./Surface_correction/Surface_correction.jl")
include("./Contact/Contact_Factory.jl")
include("./Additive/Additive_Factory.jl")
include("./Degradation/Degradation_Factory.jl")
include("./Damage/Damage_Factory.jl")
include("./Material/Material_Factory.jl")
include("./Thermal/Thermal_Factory.jl")
using .Additive
using .Degradation
using .Damage
using .Material
using .Pre_Calculation
using .Surface_Correction: init_surface_correction, compute_surface_correction
using .Thermal
using .Contact
# in future FEM will be outside of the Model_Factory
using ..FEM
export compute_models
export init_models
export read_properties

const _BLOCK_MODEL_FIELDS = Dict("Material Model" => :material, "Damage Model" => :damage,
                                 "Thermal Model" => :thermal, "Additive Model" => :additive,
                                 "Degradation Model" => :degradation)

# the typed model of category `name` of a block, or `nothing`
function typed_block_model(block::Int64, name::String)
    models = Data_Manager.get_block_models(block)
    if name == "Pre Calculation Model"
        return isempty(models.pre_calculation) ? nothing : models.pre_calculation
    end
    return getfield(models, _BLOCK_MODEL_FIELDS[name])
end
has_block_model(block::Int64, name::String) = typed_block_model(block, name) !== nothing
# (name, id) of all blocks of the deck, ordered by id, so every rank iterates them alike
function deck_blocks(input::PeriLabInput)
    sort!([(name, b.block_id)
           for (name, b) in input.sections.blocks];
          by = last)
end
block_model_parameters(block::Int64, name::String) = typed_block_model(block, name)
# local damping of a block's damage model, or `nothing`
function block_local_damping(block::Int64)
    return base_local_damping(Data_Manager.get_block_models(block).damage)
end
# function barrier: reading `base` of an untyped damage would copy it
base_local_damping(::Nothing) = nothing
base_local_damping(damage) = damage.base.local_damping
# Thermal Conductivity of a block's thermal model, or `nothing`
function block_thermal_conductivity(block::Int64)
    thermal = Data_Manager.get_block_models(block).thermal
    return thermal === nothing ? nothing : thermal.base.thermal_conductivity
end
# symmetry for the local damping; a block without material (e.g. a damage-only run) is 3D
function local_damping_symmetry(block::Int64)
    material = Data_Manager.get_block_models(block).material
    return material === nothing ? "3D" : material.symmetry
end

# N state the material models continue from (e.g. σ_NP1 = σ_N + C Δε); kept during solver
# steps without material models. Not `:copy` in every step: the stresses of ordinary materials
# are added to an NP1 state of zero.
const MATERIAL_HISTORY = ("Cauchy Stress", "Strain", "Plastic Strain", "Bond Cauchy Stress",
                          "Bond Strain", "Plastic Bond Strain", "Internal energy",
                          "Dissipated inelastic energy", "Stretch", "defGrad")

"""
	init_models(input::PeriLabInput, block_nodes::Dict{Int64,Vector{Int64}}, models::Vector{String}, all_models::Vector{String}, calculation::CalculationOptions, synchronise_field)

Initialize models

# Arguments
- `input::PeriLabInput`: The typed input deck.
- `block_nodes::Dict{Int64,Vector{Int64}}`: block nodes.
- `models::Vector{String}`: Model categories of the step.
- `all_models::Vector{String}`: Model categories of all steps.
- `calculation::CalculationOptions`: Which stress and strain fields to create.
"""
function init_models(input::PeriLabInput,
                     block_nodes::Dict{Int64,Vector{Int64}},
                     models::Vector{String},
                     all_models::Vector{String},
                     calculation::CalculationOptions,
                     synchronise_field)
    block_ids = last.(deck_blocks(input))
    if !("Pre_Calculation" in models) &&
       Pre_Calculation.needs_pre_calculation(block_ids, models)
        @warn "Pre Calculation Models is false in this solver step, but the models of the blocks need pre-calculations (e.g. the Shape Tensor of correspondence models), which would be missing or outdated. Pre-calculations are switched on."
        push!(models, "Pre_Calculation")
        "Pre_Calculation" in all_models || push!(all_models, "Pre_Calculation")
    end
    if "Pre_Calculation" in models
        @info "Check pre calculation models are initialized for material models"
        Pre_Calculation.check_dependencies(block_ids, models)
        for material in values(input.materials)
            material.base.accuracy_order === nothing ||
                Data_Manager.set_accuracy_order(material.base.accuracy_order)
        end
    end
    # rebuilt for every step: neither the models nor their order depend on earlier steps
    sort!(models; by = name -> findfirst(==(name), MODEL_ORDER))
    empty!(Data_Manager.get_active_models())
    for model_name in models
        add_model(model_name)
    end
    for model_name in all_models
        add_model(model_name, true)
    end

    if "Additive" in models || "Thermal" in models
        heat_capacity = Data_Manager.create_constant_node_scalar_field("Specific Heat Capacity",
                                                                       Float64)
        heat_capacity = set_heat_capacity(input, block_nodes, heat_capacity) # includes the neighbors
    end

    if Data_Manager.get_step() <= 1
        # also for materials that start in a later step (outputs are set up now)
        Material.init_table_output_fields(input.materials)
        for (active_model_name,
            active_model) in pairs(Data_Manager.get_active_models(true))
            @debug "Init $active_model_name fields"
            @timeit "$active_model_name model fields" active_model.init_fields()
        end
    end
    for (active_model_name, active_model) in pairs(Data_Manager.get_active_models())
        @info "Init $active_model_name"

        model_used = false
        for block in eachindex(block_nodes)
            if has_block_model(block, active_model_name)
                @timeit "init $active_model_name models" active_model.init_model(block_nodes[block],
                                                                                 block)
                if active_model_name == "Damage Model" &&
                   block_local_damping(block) !== nothing
                    Material.init_local_damping(block_nodes[block],
                                                local_damping_symmetry(block),
                                                block_local_damping(block))
                end
                model_used = true
                # put it in Data_Manager
            end
        end
        # every exchange needs its partner rank, so all ranks register the fields of all
        # blocks, also of blocks without nodes on this rank
        for (_, block) in deck_blocks(input)
            has_block_model(block, active_model_name) || continue
            @timeit "init fields_for_local_synchronization $active_model_name models" active_model.fields_for_local_synchronization(active_model_name,
                                                                                                                                    block)
        end
        # the pre calculations are active by default (Solver: Pre Calculation Models), but
        # only a deck with a Pre Calculation section defines one
        user_defined = active_model_name != "Pre Calculation Model" ||
                       input.pre_calculation_global !== nothing ||
                       !isempty(input.pre_calculations)
        if !model_used && user_defined
            @warn "$active_model_name is defined and activated, but not referenced in any block definition"
        end
    end

    init_surface_correction(input.sections.surface_correction, local_synch,
                            synchronise_field)

    if calculation.cauchy |
       calculation.von_mises
        Data_Manager.create_node_tensor_field("Cauchy Stress",
                                              Float64, Data_Manager.get_dof())
    end
    if calculation.strain
        Data_Manager.create_node_tensor_field("Strain", Float64, Data_Manager.get_dof())
    end
    if calculation.von_mises
        Data_Manager.create_node_scalar_field("von Mises Stress", Float64)
    end

    # FEM adds its nodal stresses and strains to NP1 in every step, so they must start at zero
    # ponytail: with FEM a pause still loses the history; hold it per block if that is needed
    Data_Manager.hold_np1(MATERIAL_HISTORY,
                          !("Material" in models) && !Data_Manager.fem_active())

    check_contact(input.contact)
    @info "Finalize Init Models"
end

check_contact(::Nothing) = nothing
check_contact(contact::ContactInput) = Contact.init_contact_model(contact)
check_contact(::Nothing, time::Float64, dt::Float64) = nothing
function check_contact(contact::ContactInput, time::Float64, dt::Float64)
    Contact.compute_contact_model(contact,
                                  time,
                                  dt)
end

# The update pass recomputes the nodes the damage model flags only if the damage model runs
# before the pre calculations (`MODEL_ORDER`; false without a damage model).
damage_before_pre_calculation(::Tuple{}) = false
# recursive: a loop over the heterogeneous `model_plan` tuple would box its elements
function damage_before_pre_calculation(plan::Tuple)
    name = first(plan).name
    name == "Damage Model" && return true
    name == "Pre Calculation Model" && return false
    return damage_before_pre_calculation(Base.tail(plan))
end

"""
    BlockModelCall{P}

The typed parameters `params` of one block for one model category.
"""
struct BlockModelCall{P}
    block::Int64
    nodes::Vector{Int64}
    params::P
end

"""
    CategoryCalls{F,C}

An active model category (`"Material Model"`, ...): its `compute_model` function
(`compute(nodes, params, block, time, dt)`) and the blocks with a model of this category
(a tuple of `BlockModelCall`).
"""
struct CategoryCalls{F,C<:Tuple}
    name::String
    label::String
    compute::F
    blocks::C
end

# the pre calculations of a block run as the typed `name => parameters` tuple
plan_parameters(::String, params) = params
function plan_parameters(name::String, names::Vector{String})
    return name == "Pre Calculation Model" ? Pre_Calculation.typed_pre_calculations(names) :
           names
end

"""
    model_plan(block_nodes::Dict{Int64,Vector{Int64}})

The active models of `block_nodes` as a tuple of `CategoryCalls`, in the order of the
active models. Its type holds the model and parameter types, so `compute_models` calls
every model statically; built once per run by the solver (`prepare_solver`).
"""
function model_plan(block_nodes::Dict{Int64,Vector{Int64}})
    return Tuple(CategoryCalls(name, compute_label(name), mod.compute_model,
                               Tuple(BlockModelCall(block, nodes,
                                                    plan_parameters(name,
                                                                    block_model_parameters(block,
                                                                                           name)))
                                     for (block, nodes) in pairs(block_nodes)
                                     if has_block_model(block, name)))
                 for (name, mod) in pairs(Data_Manager.get_active_models()))
end

# first pass: the active nodes of every block; the damage models run in the update pass
function compute_active!(cat::CategoryCalls, active_list::Vector{Bool}, fem_option::Bool,
                         fe_nodes::Vector{Bool}, time::Float64, dt::Float64,
                         synchronise_field::Function)
    cat.name == "Damage Model" && return nothing
    local_synch(cat.name, "upload_to_cores", synchronise_field)
    # maybe not needed?
    local_synch(cat.name, "download_from_cores", synchronise_field)
    each_call(compute_active_block!, cat.blocks, cat, active_list, fem_option, fe_nodes,
              time, dt)
end

function compute_active_block!(call::BlockModelCall, cat::CategoryCalls,
                               active_list::Vector{Bool}, fem_option::Bool,
                               fe_nodes::Vector{Bool}, time::Float64, dt::Float64)
    # "delete" the view of active nodes
    active_nodes = Data_Manager.get_field("Active Nodes")::Vector{Int64}
    active_nodes = find_active_nodes(active_list, active_nodes, call.nodes,
                                     cat.name != "Additive Model")
    if fem_option # TODO might lead to problems in 3D
        # find all non-FEM nodes in active nodes
        active_nodes = find_active_nodes(fe_nodes, active_nodes, call.nodes, false)
        isempty(active_nodes) && return nothing
    end
    @timeit cat.label cat.compute(active_nodes, call.params, call.block, time, dt)
    return nothing
end

# update pass: the nodes flagged in `Update`; the additive models ran in the first pass
function compute_updated!(cat::CategoryCalls, active_list::Vector{Bool},
                          update_list::Vector{Bool}, fem_option::Bool,
                          fe_nodes::Vector{Bool}, time::Float64, dt::Float64,
                          synchronise_field::Function)
    cat.name == "Additive Model" && return nothing
    local_synch(cat.name, "upload_to_cores", synchronise_field)
    # maybe not needed?
    local_synch(cat.name, "download_from_cores", synchronise_field)
    each_call(compute_updated_block!, cat.blocks, cat, active_list, update_list,
              fem_option, fe_nodes, time, dt)
    # the models after the damage evaluate the flagged nodes a second time in this step
    cat.name == "Damage Model" &&
        Data_Manager.start_from_step_start!(update_list)
    return nothing
end

function compute_updated_block!(call::BlockModelCall, cat::CategoryCalls,
                                active_list::Vector{Bool}, update_list::Vector{Bool},
                                fem_option::Bool, fe_nodes::Vector{Bool}, time::Float64,
                                dt::Float64)
    active_nodes = Data_Manager.get_field("Active Nodes")::Vector{Int64}
    update_nodes = Data_Manager.get_field("Update Nodes")::Vector{Int64}
    active_nodes = find_active_nodes(active_list, active_nodes, call.nodes)
    if fem_option
        # FEM active means FEM nodes
        active_nodes = find_active_nodes(fe_nodes, active_nodes, call.nodes, false)
        isempty(active_nodes) && return nothing
    end
    update_nodes = get_update_nodes(active_list, update_list, call.nodes, update_nodes,
                                    active_nodes, cat.name)
    isempty(update_nodes) && return nothing
    @timeit cat.label cat.compute(update_nodes, call.params, call.block, time, dt)
    return nothing
end

# local damping of the damage models of the plan: their typed parameters hold it, a lookup
# in the untyped block models would box it in every step
any_local_damping(::Tuple{}) = false
function any_local_damping(plan::Tuple)
    return has_local_damping(first(plan)) || any_local_damping(Base.tail(plan))
end
function has_local_damping(cat::CategoryCalls)
    return cat.name == "Damage Model" && any_block_damping(cat.blocks)
end
any_block_damping(::Tuple{}) = false
function any_block_damping(blocks::Tuple)
    return base_local_damping(first(blocks).params) !== nothing ||
           any_block_damping(Base.tail(blocks))
end

function local_damping!(cat::CategoryCalls, active_list::Vector{Bool}, fem_option::Bool,
                        fe_nodes::Vector{Bool}, dt::Float64)
    cat.name == "Damage Model" || return nothing
    each_call(block_local_damping!, cat.blocks, active_list, fem_option, fe_nodes, dt)
end

function block_local_damping!(call::BlockModelCall, active_list::Vector{Bool},
                              fem_option::Bool, fe_nodes::Vector{Bool}, dt::Float64)
    local_damping = base_local_damping(call.params)
    local_damping === nothing && return nothing
    active_nodes = Data_Manager.get_field("Active Nodes")::Vector{Int64}
    if fem_option
        active_nodes = find_active_nodes(active_list, active_nodes,
                                         find_active_nodes(fe_nodes, active_nodes,
                                                           call.nodes))
    else
        active_nodes = find_active_nodes(active_list, active_nodes, call.nodes)
    end
    @timeit "local_damping_due_to_damage" Material.compute_local_damping(active_nodes,
                                                                         local_damping, dt)
    return nothing
end

"""
	compute_models(block_nodes::Dict{Int64,Vector{Int64}}, dt::Float64, time::Float64, options::Vector{String}, synchronise_field)

Computes the material point models; builds the `model_plan` of `block_nodes` on every
call. Solvers that run many steps keep the plan and call
`compute_models(plan, block_nodes, ...)`.

# Arguments
- `block_nodes::Dict{Int64,Vector{Int64}}`: The block nodes
- `dt::Float64`: The time step
- `time::Float64`: The current time of the solver
- `options::Vector{String}`: The options
- `synchronise_field`: The synchronise field
"""
function compute_models(block_nodes::Dict{Int64,Vector{Int64}},
                        dt::Float64,
                        time::Float64,
                        options::Vector{String},
                        synchronise_field::Function)
    return compute_models(model_plan(block_nodes), block_nodes, dt, time, options,
                          synchronise_field)
end

"""
	compute_models(plan::Tuple, block_nodes::Dict{Int64,Vector{Int64}}, dt::Float64, time::Float64, options::Vector{String}, synchronise_field)

Computes the material point models of the `model_plan` `plan` of `block_nodes`.
"""
function compute_models(plan::Tuple,
                        block_nodes::Dict{Int64,Vector{Int64}},
                        dt::Float64,
                        time::Float64,
                        options::Vector{String},
                        synchronise_field::Function)
    fem_option = Data_Manager.fem_active()::Bool
    active_list = Data_Manager.get_field("Active")::Vector{Bool}
    # rotational symmetry: the ghosts get their partner's neighbour fields
    rotational_synch!(:upload)
    # unused without FEM
    fe_nodes = fem_option ? Data_Manager.get_field("FE Nodes")::Vector{Bool} : active_list

    # TODO check if pre calculation should run block wise. For mixed model applications it makes sense.
    # TODO add for pre calculation a whole model option, to get the neighbors as well, e.g. for bond associated
    # TODO check for loop order?
    Data_Manager.start_from_step_start!()
    Pre_Calculation.ONLY_FLAGGED_BONDS_CHANGED[] = damage_before_pre_calculation(plan)
    each_call(compute_active!, plan, active_list, fem_option, fe_nodes, time, dt,
              synchronise_field)
    Pre_Calculation.ONLY_FLAGGED_BONDS_CHANGED[] = false

    # Why not update_list.=false? -> avoid neighbors in MPI
    update_list = Data_Manager.get_field("Update")::Vector{Bool}
    for nodes in values(block_nodes)
        update_list[nodes] .= false
    end

    each_call(compute_updated!, plan, active_list, update_list, fem_option, fe_nodes,
              time, dt, synchronise_field)
    # must be here to avoid double distributions
    # distributes ones over all nodes
    if fem_option
        @timeit "FEM" begin
            nelements = Data_Manager.get_num_elements()

            @timeit "eval" FEM.eval_FEM(Vector{Int64}(1:nelements),
                                        time,
                                        dt)
            active_nodes = Data_Manager.get_field("Active Nodes")::Vector{Int64}

            FEM.force_densities(find_active_nodes(fe_nodes, active_nodes,
                                                  1:Data_Manager.get_nnodes(), true))
        end
    end

    if "Material" in options
        if "Damage" in options
            # the damping averages the damage of both bond ends: ghost neighbors need it
            any_local_damping(plan) &&
                synchronise_field(Data_Manager.get_comm(), DAMAGE_SYNCH,
                                  Data_Manager.get_overlap_map(), Data_Manager.get_field,
                                  "Damage", "upload_to_cores")
            each_call(local_damping!, plan, active_list, fem_option, fe_nodes, dt)
        end
        active_nodes = Data_Manager.get_field("Active Nodes")::Vector{Int64}
        active_nodes = find_active_nodes(active_list, active_nodes,
                                         1:Data_Manager.get_nnodes())

        compute_surface_correction(active_nodes,
                                   local_synch,
                                   synchronise_field)

        @timeit "distribute_force_densities" Material.distribute_force_densities(active_nodes)
    end

    if fem_option
        @timeit "coupling" FEM.Coupling.compute_coupling(Data_Manager.get_fem_params())
    end
    check_contact(Data_Manager.get_contact_properties(), time, dt)
    # rotational symmetry: what the models wrote to the ghosts belongs to their partners
    rotational_synch!(:download)
    #=
    Used for shape tensor or other fixed calculations, to avoid an update if its not needed.
    The damage update is done in the second loop.
    =#
    update_list = Data_Manager.get_field("Update")::Vector{Bool}
    for (block, nodes) in pairs(block_nodes)
        update_list[nodes] .= false
    end
end

"""
	compute_stiff_matrix_compatible_models(block_nodes::Dict{Int64,Vector{Int64}}, dt::Float64, time::Float64, options::Vector{String}, synchronise_field)

Computes the models models that are compatible with the stiffness matrix calculation.

# Arguments
- `block_nodes::Dict{Int64,Vector{Int64}}`: The block nodes
- `dt::Float64`: The time step
- `time::Float64`: The current time of the solver
- `options::Vector{String}`: The options
- `synchronise_field`: The synchronise field
"""
function compute_stiff_matrix_compatible_models(block_nodes::Dict{Int64,Vector{Int64}},
                                                dt::Float64,
                                                time::Float64,
                                                options::Vector{String},
                                                synchronise_field;
                                                phase::Symbol = :all)
    active_list = Data_Manager.get_field("Active")::Vector{Bool}
    rotational_synch!(:upload)
    update_list = Data_Manager.get_field("Update")::Vector{Bool}
    for (block, nodes) in pairs(block_nodes)
        update_list[nodes] .= false
    end
    for (active_model_name, active_model) in pairs(Data_Manager.get_active_models())

        #TODO: Change Thermal for Thermal Expansion only!
        if active_model_name == "Material Model" && !("Thermal" in options)
            # we need here an activation trigger for mixed models in future
            continue
        end
        # :parabolic: heat flow, additive activation, ... without the mechanics (thermal
        # sub-steps, first phase of a thermal static step); :mechanical: pre calculation,
        # thermal expansion and material
        phase === :parabolic && active_model_name == "Material Model" && continue
        phase === :mechanical &&
            !(active_model_name in ("Pre Calculation Model", "Thermal Model",
               "Material Model")) && continue
        # ghost values the model reads (e.g. bond forces for the damage models), as in
        # compute_models; nothing to do on one rank
        local_synch(active_model_name, "upload_to_cores", synchronise_field)
        local_synch(active_model_name, "download_from_cores", synchronise_field)

        for (block, nodes) in pairs(block_nodes)
            # "delete" the view of active nodes
            active_nodes = Data_Manager.get_field("Active Nodes")::Vector{Int64}

            active_nodes = find_active_nodes(active_list,
                                             active_nodes,
                                             nodes,
                                             active_model_name != "Additive Model")

            if phase !== :all && active_model_name == "Thermal Model" &&
               has_block_model(block, active_model_name)
                Thermal.compute_model(active_nodes,
                                      block_model_parameters(block, active_model_name),
                                      block, time, dt,
                                      Thermal.Thermal_Expansion.ThermalExpansionParams;
                                      only = phase === :mechanical)
            elseif has_block_model(block, active_model_name)
                # synch
                @timeit compute_label(active_model_name) active_model.compute_model(active_nodes,
                                                                                    block_model_parameters(block,
                                                                                                           active_model_name),
                                                                                    block,
                                                                                    time,
                                                                                    dt)
            end
        end
    end

    if phase !== :parabolic && ("Material" in options) && ("Thermal" in options)
        active_nodes = Data_Manager.get_field("Active Nodes")::Vector{Int64}
        active_nodes = find_active_nodes(active_list, active_nodes,
                                         1:Data_Manager.get_nnodes())
        @timeit "distribute_force_densities" Material.distribute_force_densities(active_nodes)
    end
    rotational_synch!(:download)
end

"""
    thermal_active_nodes(block_nodes)

`block => active nodes` of the blocks with a thermal model: the nodes of
`compute_heat_flow!` and `heat_flow_diagonal!` (valid until nodes are activated).
"""
function thermal_active_nodes(block_nodes::Dict{Int64,Vector{Int64}})
    active = Data_Manager.get_field("Active")::Vector{Bool}
    return [block => nodes[active[nodes]]
            for (block, nodes) in pairs(block_nodes)
            if has_block_model(block, "Thermal Model")]
end

"""
    compute_heat_flow!(thermal_nodes, time, dt)

`Heat Flow` (NP1) of the thermal models alone at the `thermal_nodes` (see
`thermal_active_nodes`), from `Temperature` (NP1): no thermal expansion, additive or other
models, and no pre calculation (the shape tensors of the last model evaluation are used).
Zeroes the heat flow first. One rank only (no ghost synchronization), e.g. the operator of
the implicit thermal step.
"""
function compute_heat_flow!(thermal_nodes::Vector{Pair{Int64,Vector{Int64}}},
                            time::Float64, dt::Float64)
    Data_Manager.get_field("Heat Flow", "NP1") .= 0
    for (block, nodes) in thermal_nodes
        Thermal.compute_model(nodes, block_model_parameters(block, "Thermal Model"),
                              block, time, dt,
                              Thermal.Thermal_Expansion.ThermalExpansionParams)
    end
    return nothing
end

"""
    heat_flow_diagonal!(diag, thermal_nodes, time)

Adds the diagonal `∂Q_i/∂T_i` of the heat flow of `compute_heat_flow!` (dt = 0) to `diag`.
"""
function heat_flow_diagonal!(diag::Vector{Float64},
                             thermal_nodes::Vector{Pair{Int64,Vector{Int64}}},
                             time::Float64)
    for (block, nodes) in thermal_nodes
        Thermal.heat_flow_diagonal!(diag, nodes,
                                    block_model_parameters(block, "Thermal Model"), block,
                                    time)
    end
    return nothing
end

"""
    apply_block_thermal_expansion!(nodes, block, time, dt)

Applies the `Thermal Expansion` part of the thermal model of `block` (if the thermal
models are active) to the deformed bond geometry of `nodes`.
"""
function apply_block_thermal_expansion!(nodes::AbstractVector{Int64}, block::Int64,
                                        time::Float64, dt::Float64)
    haskey(Data_Manager.get_active_models(), "Thermal Model") || return nothing
    thermal = Data_Manager.get_block_models(block).thermal
    thermal === nothing && return nothing
    for part in model_parts(thermal.model)
        part isa Thermal.Thermal_Expansion.ThermalExpansionParams || continue
        Thermal.Thermal_Expansion.compute_model(nodes, part, thermal, block, time, dt)
    end
    return nothing
end

function compute_matrix_based_bond_forces(block_nodes::Dict{Int64,Vector{Int64}},
                                          time::Float64,
                                          dt::Float64)
    active_list = Data_Manager.get_field("Active")::Vector{Bool}
    # rotational symmetry: the solved displacements of the ghosts
    rotational_synch!(:upload)

    # deformation
    for (block, nodes) in pairs(block_nodes)
        # "delete" the view of active nodes
        active_nodes = Data_Manager.get_field("Active Nodes")::Vector{Int64}

        active_nodes = find_active_nodes(active_list,
                                         active_nodes,
                                         nodes,
                                         true)
        material = Data_Manager.get_block_models(block).material

        if material.correspondence
            Pre_Calculation.compute_model(active_nodes,
                                          block_model_parameters(block,
                                                                 "Pre Calculation Model"),
                                          block,
                                          time,
                                          dt)
            # the stress after the solve is C (ε(u) - ε_th - ε*): the same eigenstrain
            # as the load of the step
            apply_block_thermal_expansion!(active_nodes, block, time, dt)
            @timeit "compute bond forces" Material.compute_correspondence_bond_forces(active_nodes,
                                                                                      material,
                                                                                      block,
                                                                                      time,
                                                                                      dt)
        end
    end
end

"""
    block_typed_model(input, block_name, field, category, models)

The parsed model a block names in `field` (e.g. `:damage_model`), or `nothing`.
Aborts if the name or the category's models section is missing.
"""
function block_typed_model(input::PeriLabInput, block_name::String, field::Symbol,
                           category::String, models::AbstractDict)
    block_params = get(input.sections.blocks, block_name, nothing)
    name = block_params === nothing ? nothing : getfield(block_params, field)
    name === nothing && return nothing
    if isempty(models)
        @abort "$category is defined in blocks, but no $(category)s definition block exists"
    end
    if !haskey(models, name)
        @abort "$category model with name $name is defined in blocks, but missing in the $(category)s definition."
    end
    return models[name]
end

"""
	read_properties(input::PeriLabInput, material_model::Bool)

Stores the typed models every block names (material, damage, additive, degradation,
thermal, pre-calculation) in `Data_Manager`; aborts on undefined model names.

# Arguments
- `input::PeriLabInput`: The typed input deck.
- `material_model::Bool`: Material model.
"""
function read_properties(input::PeriLabInput, material_model::Bool)
    dof = Data_Manager.get_dof()
    # every block of the deck, also those without nodes on this rank: the fields a model
    # synchronises must be the same on all ranks (see `init_models`)
    for (block_name, block) in deck_blocks(input)
        material = nothing
        if material_model
            wb = block_typed_model(input, block_name, :material_model, "Material Model",
                                   input.materials)
            if wb !== nothing
                material = Material.block_material(wb, dof)
                Material.check_material_symmetry(material, dof)
            end
        end
        damage = block_typed_model(input, block_name, :damage_model, "Damage Model",
                                   input.damages)
        switches = block_typed_model(input, block_name, :pre_calculation_model,
                                     "Pre Calculation Model", input.pre_calculations)
        switches === nothing && (switches = input.pre_calculation_global)
        models = BlockModels(material = material,
                             damage = damage === nothing ? nothing :
                                      Damage.block_damage(damage),
                             thermal = block_typed_model(input, block_name, :thermal_model,
                                                         "Thermal Model", input.thermals),
                             additive = block_typed_model(input, block_name,
                                                          :additive_model, "Additive Model",
                                                          input.additives),
                             degradation = block_typed_model(input, block_name,
                                                             :degradation_model,
                                                             "Degradation Model",
                                                             input.degradations),
                             pre_calculation = switches === nothing ? String[] :
                                               Pre_Calculation.active_pre_calculations(switches))
        Data_Manager.set_block_models(block, models)
    end
end

"""
	set_heat_capacity(input::PeriLabInput, block_nodes::Dict, heat_capacity::NodeScalarField{Float64})

Sets the heat capacity of the nodes in the dictionary.

# Arguments
- `input::PeriLabInput`: The typed input deck (`Specific Heat Capacity` of the blocks)
- `block_nodes::Dict`: The block nodes
- `heat_capacity::NodeScalarField{Float64}`: The heat capacity array
# Returns
- `heat_capacity::SubArray`: The heat capacity array
"""
function set_heat_capacity(input::PeriLabInput, block_nodes::Dict,
                           heat_capacity::NodeScalarField{Float64})
    for block in eachindex(block_nodes)
        name, params = block_by_id(input.sections.blocks, block)
        if params.specific_heat_capacity === nothing
            @abort "Specific Heat Capacity of $name is not defined"
        end
        heat_capacity[block_nodes[block]] .= params.specific_heat_capacity
    end
    return heat_capacity
end

"""
	add_model(model_name::String)

Includes the models in the Data_Manager and checks if the model definition is correct or not.

# Arguments
- `model_name::String`: The block nodes
"""
function add_model(model_name::String, all::Bool = false)
    try
        # to catch "Pre_Calculation"
        Data_Manager.add_active_model(replace(model_name, "_" => " ") * " Model",
                                      eval(Meta.parse(model_name)),
                                      all)
    catch
        @abort "Model $model_name is not specified and cannot be included."
    end
end

const DAMAGE_SYNCH = Dict("Damage" => Dict{String,Any}("upload_to_cores" => true,
                                           "download_from_cores" => false,
                                           "dof" => 1, "time" => "NP1"))

function local_synch(model, direction, synchronise_field)
    synch_fields = Data_Manager.get_local_synch_fields(model)
    for synch_field in keys(synch_fields)
        synchronise_field(Data_Manager.get_comm(),
                          synch_fields,
                          Data_Manager.get_overlap_map(),
                          Data_Manager.get_field,
                          synch_field,
                          direction)
    end
end

"""
	compute_thermodynamic_critical_time_step(nodes::AbstractVector{Int64}, lambda)

Critical time step of the explicit bond-based heat conduction [OterkusS2014](@cite):
`dt < rho c_v / (kappa sum_j V_j / |xi_ij|)` with the micro-conductivity
`kappa = lambda 6 / (pi delta^(dof+1))` of the thermal flow model (see
`Thermal_Flow.init_bond_weights!`), with the physical horizon `delta / s` of a Horizon
Mesh Scaling `s`. The largest eigenvalue of `lambda` is used for
anisotropic conductivities.

# Arguments
- `nodes::AbstractVector{Int64}`: The nodes to check.
- `lambda`: The thermal conductivity (scalar, per direction, or matrix).

# Returns
- `Float64`: The smallest critical time step of the nodes.
"""
function compute_thermodynamic_critical_time_step(nodes::AbstractVector{Int64},
                                                  lambda::Union{Float64,Int64})
    critical_time_step::Float64 = 1.0e50
    nlist = Data_Manager.get_nlist()
    density = Data_Manager.get_field("Density")
    undeformed_bond_length = Data_Manager.get_field("Bond Length")
    volume = Data_Manager.get_field("Volume")
    horizon = Data_Manager.get_field("Horizon")
    Cv = Data_Manager.get_field("Specific Heat Capacity")
    dof = Data_Manager.get_dof()
    lambda = matrix_style(lambda)
    eigLam = maximum(eigvals(lambda))
    # the scaled neighborhood: physical horizon delta / s (the shortest axis, conservative)
    scaling = Data_Manager.get_horizon_mesh_scaling()
    s = isempty(scaling) ? 1.0 : maximum(scaling[1:dof])

    for iID in nodes
        kappa = eigLam * 6.0 / (pi * (horizon[iID] / s)^(dof + 1))
        denominator = get_cs_denominator(volume[nlist[iID]], undeformed_bond_length[iID])
        t = density[iID] * Cv[iID] / (kappa * denominator)
        critical_time_step = test_timestep(t, critical_time_step)
    end
    return critical_time_step
end

"""
	get_cs_denominator(volume::AbstractVector{Float64}, undeformed_bond::AbstractVector{Float64})

Calculate the denominator for the critical time step calculation.

# Arguments
- `volume::AbstractVector{Float64}`: The volume field.
- `undeformed_bond::Union{SubArray,Vector{Float64},Vector{Int64}}`: The undeformed bond field.
# Returns
- `Float64`: The denominator for the critical time step calculation.
"""
function get_cs_denominator(volume::AbstractVector{Float64},
                            undeformed_bond::AbstractVector{Float64})::Float64
    return sum(volume ./ undeformed_bond)
end

"""
	compute_mechanical_critical_time_step(nodes::AbstractVector{Int64}, bulk_modulus::Float64)

Calculate the critical time step for a mechanical simulation using a bond-based approximation [LittlewoodDJ2013](@cite).

This function iterates over a collection of nodes and computes the critical time step for each node based on the given input data and parameters.

# Arguments
- `nodes::AbstractVector{Int64}`: The collection of nodes to calculate the critical time step for.
- `bulk_modulus::Float64`: The bulk modulus used in the calculations.

# Returns
- `Float64`: The calculated critical time step for the mechanical simulation.

# Dependencies
This function depends on the following data fields from the `Data_Manager` module:
- `get_nlist()`: Returns the neighbor list.
- `get_field("Density")`: Returns the density field.
- `get_field("Bond Length")`: Returns the bond distance field.
- `get_field("Volume")`: Returns the volume field.
- `get_field("Horizon")`: Returns the horizon field.
"""
function compute_mechanical_critical_time_step(nodes::AbstractVector{Int64},
                                               bulk_modulus::Union{Float64,Int64,SubArray,
                                                                   Vector{Float64}})
    critical_time_step::Float64 = 1.0e50
    nlist = Data_Manager.get_nlist()
    density = Data_Manager.get_field("Density")
    undeformed_bond_length = Data_Manager.get_field("Bond Length")
    volume = Data_Manager.get_field("Volume")
    horizon = Data_Manager.get_field("Horizon")
    mesh_scaling = Data_Manager.get_horizon_mesh_scaling()
    # per node moduli: the stiffest node bounds the time step
    max_bulk_modulus = maximum(bulk_modulus)

    for iID in nodes
        denominator = get_cs_denominator(volume[nlist[iID]], undeformed_bond_length[iID])
        # TODO Adapt to 2D applications
        springConstant = 18.0 * max_bulk_modulus /
                         (pi * horizon[iID] * horizon[iID] * horizon[iID] * horizon[iID] /
                          (sum(mesh_scaling)-2))

        t = density[iID] / (denominator * springConstant)
        critical_time_step = test_timestep(t, critical_time_step)
    end
    return sqrt(2 * critical_time_step)
end

"""
	test_timestep(t::Float64, critical_time_step::Float64)

Compare a time step `t` with a critical time step `critical_time_step` and update `critical_time_step` if `t` is smaller.

# Arguments
- `t::Float64`: The time step to compare with `critical_time_step`.
- `critical_time_step::Float64`: The current critical time step.

# Returns
- `critical_time_step::Float64`: The updated critical time step, which is either the original `critical_time_step` or `t`, whichever is smaller.
"""
function test_timestep(t::Float64, critical_time_step::Float64)
    if t < critical_time_step
        critical_time_step = t
    end
    return critical_time_step
end

"""
	compute_crititical_time_step(block_nodes::Dict{Int64,Vector{Int64}}, mechanical::Bool, thermo::Bool)

Calculate the critical time step for a simulation considering both mechanical and thermodynamic aspects.

This function computes the critical time step by considering mechanical and thermodynamic properties of different blocks. The resulting critical time step is based on the smallest critical time step found among the blocks.

# Arguments
- `block_nodes::Dict{Int64, Vector{Int64}}`: A dictionary mapping block IDs to collections of nodes.
- `mechanical::Bool`: If `true`, mechanical properties are considered in the calculation.
- `thermo::Bool`: If `true`, thermodynamic properties are considered in the calculation.

# Returns
- `Float64`: The calculated critical time step based on the smallest critical time step found among the blocks.

# Dependencies
This function may depend on the following functions:
- `compute_thermodynamic_critical_time_step`: Used if `thermo` is `true` to calculate thermodynamic critical time steps.
- `compute_mechanical_critical_time_step`: Used if `mechanical` is `true` to calculate mechanical critical time steps.
- The availability of specific properties from the data manager module.

# Errors
- If required properties are not available in the data manager, it may raise an error message.
"""
function compute_crititical_time_step(block_nodes::Dict{Int64,Vector{Int64}},
                                      mechanical::Bool,
                                      thermal::Bool)
    critical_time_step::Float64 = 1.0e50
    for iblock in eachindex(block_nodes)
        if thermal
            lambda = block_thermal_conductivity(iblock)
            # if Cv and lambda are not defined it is valid, because an analysis can take place, if material is still analysed
            if isnothing(lambda)
                if !mechanical
                    @warn "No time step can be calculated, because the heat conduction is not defined."
                    return critical_time_step
                end
            else
                # a model with its own estimate (e.g. correspondence Thermal Flow) can only
                # lower the bond-based one (e.g. additive: no active node at the start)
                t = compute_thermodynamic_critical_time_step(block_nodes[iblock], lambda)
                t = min(t,
                        something(Thermal.critical_time_step(block_nodes[iblock], iblock),
                                  t))
                critical_time_step = test_timestep(t, critical_time_step)
            end
        end
        if mechanical
            material = Data_Manager.get_block_models(iblock).material
            bulk_modulus = material === nothing ? nothing :
                           Material.critical_bulk_modulus(material)
            if isnothing(bulk_modulus)
                @abort "No time step for material is determined because of missing properties."
                return nothing
            end

            t = compute_mechanical_critical_time_step(block_nodes[iblock],
                                                      bulk_modulus)
            critical_time_step = test_timestep(t, critical_time_step)
        end
    end
    return critical_time_step
end

end
