# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

module Pre_Calculation

using TimerOutputs: @timeit_debug
using ....Data_Manager
using ....Helpers: compute_label
using ....ModuleLoader: find_registered_modules
using .....ParameterSpec
# true during the first model pass of `compute_models`: there only the nodes flagged "Update"
# can have changed bonds since their last computation, the damage models flag them and the
# update pass recomputes them. Not true in the other solver paths.
const ONLY_FLAGGED_BONDS_CHANGED = Ref(false)
for file in find_registered_modules(@__DIR__, "register_pre_calculation")
    include(file)
end

export init_fields
export init_model
export fields_for_local_synchronization
export compute_model
export check_dependencies

"""
    init_fields()

Initializes the fields.
"""
function init_fields()
    dof = Data_Manager.get_dof()
    Data_Manager.create_deformed_bond_states(dof)
    Data_Manager.create_node_vector_field("Displacements", Float64, dof)
end

"The parameters of the registered pre-calculation `name` (a switch: they have no keys)."
pre_calculation(name::String) = ParameterSpec.lookup_model(:pre_calculation, name)()

"Active names of `switches` (on/off per pre-calculation), in run order."
function active_pre_calculations(switches::AbstractDict{String,Bool})
    order_pre_calculations([name
                            for (name, on) in switches
                            if on])
end

"`names` in run order: the fixed order first, then the others sorted."
function order_pre_calculations(names)
    order = Data_Manager.get_pre_calculation_order()
    return vcat([n for n in order if n in names],
                sort!([n for n in names if !(n in order)]))
end

"""
    init_model(nodes::AbstractVector{Int64}, block::Int64)

Initializes the block's active pre-calculations
(`Data_Manager.get_block_models(block).pre_calculation`).

# Arguments
- `nodes::AbstractVector{Int64}`: The nodes.
- `block::Int64`: Block.
"""
function init_model(nodes::AbstractVector{Int64}, block::Int64)
    for name in Data_Manager.get_block_models(block).pre_calculation
        p = pre_calculation(name)
        model_module(p).init_model(nodes, p, nothing, block)
    end
end

"""
    compute_model(nodes::AbstractVector{Int64}, names::Vector{String}, block::Int64, time::Float64, dt::Float64)

Computes the block's active pre-calculations in run order.

# Arguments
- `nodes::AbstractVector{Int64}`: The nodes
- `names::Vector{String}`: The active pre-calculations of the block
- `block::Int64`: The block
- `time::Float64`: The current time
- `dt::Float64`: The time step
"""
function compute_model(nodes::AbstractVector{Int64}, names::Vector{String}, block::Int64,
                       time::Float64, dt::Float64)
    return compute_each(nodes, typed_pre_calculations(names), block, time, dt)
end

# the typed `name => parameters` tuple of `typed_pre_calculations` (`Model_Factory.model_plan`)
function compute_model(nodes::AbstractVector{Int64}, pre::Tuple, block::Int64,
                       time::Float64, dt::Float64)
    return compute_each(nodes, pre, block, time, dt)
end

# `name => parameters` of `names`, built once per list: the type of the tuple lets
# `compute_each` dispatch every pre-calculation statically.
# ponytail: keyed by the identity of the block's (never mutated) name list
const TYPED_PRE_CALCULATIONS = IdDict{Vector{String},Any}()
function typed_pre_calculations(names::Vector{String})
    return get!(() -> Tuple(name => pre_calculation(name) for name in names),
                TYPED_PRE_CALCULATIONS, names)
end

compute_each(nodes, ::Tuple{}, block, time, dt) = nothing
function compute_each(nodes, pre::Tuple, block, time, dt)
    name, p = first(pre)
    @timeit_debug compute_label(name) model_function(p, Val(:compute_model))(nodes, p,
                                                                             nothing,
                                                                             block, time,
                                                                             dt)
    return compute_each(nodes, Base.tail(pre), block, time, dt)
end

"""
    fields_for_local_synchronization(model, block)

Defines all synchronization fields for local synchronization

# Arguments
- `model::String`: Model class.
- `block::Int64`: block ID
"""
function fields_for_local_synchronization(model, block)
    for name in Data_Manager.get_block_models(block).pre_calculation
        model_module(pre_calculation(name)).fields_for_local_synchronization(model)
    end
end

"""
    required_pre_calculations(block_models, models)

Pre-calculations the models of a block need in a solver step with the model categories
`models`: Shape Tensor and Deformation Gradient (or Bond Associated Correspondence) of a
correspondence material, and what the parts of the thermal model declare with a
`required_pre_calculations(part)` method in their module (e.g. Shape Tensor of the
correspondence Thermal Flow). The contact bonds of a bond filter (`Allow Contact`) need the
Deformation Gradient of every material: the contact normal follows the deformed crack face.
"""
function required_pre_calculations(block_models, models)
    names = Set{String}()
    material = block_models.material
    if "Material" in models && material !== nothing && material.correspondence
        union!(names,
               material.base.bond_associated ? ["Bond Associated Correspondence"] :
               ["Shape Tensor", "Deformation Gradient"])
    end
    # also with Bond Associated Correspondence, which creates the field but does not compute it
    if "Material" in models && material !== nothing &&
       !isnothing(Data_Manager.get_filtered_nlist())
        union!(names, ["Shape Tensor", "Deformation Gradient"])
    end
    thermal = block_models.thermal
    if "Thermal" in models && thermal isa WithBase
        for part in model_parts(thermal.model)
            mod = model_module(part)
            isdefined(mod, :required_pre_calculations) &&
                union!(names, Base.@invokelatest mod.required_pre_calculations(part))
        end
    end
    return names
end

"`true` if a block of `block_ids` needs a pre-calculation in a step with the categories `models`."
function needs_pre_calculation(block_ids, models)
    return any(b -> !isempty(required_pre_calculations(Data_Manager.get_block_models(b),
                                                       models)), block_ids)
end

"Pre-calculations of the deformed configuration; they need a material in the step."
const DEFORMATION_PRE_CALCULATIONS = ("Deformed Bond Geometry", "Deformation Gradient")

"""
    check_dependencies(block_ids, models)

Adds the pre-calculations the block's models need (see `required_pre_calculations`), the
Deformed Bond Geometry of every material, drops the deformation ones in steps without a
material, adds the ones the active pre-calculations
depend on, and stores the block's list in run order.

# Arguments
- `block_ids`: IDs of the blocks.
- `models`: Model categories of the solver step.
"""
function check_dependencies(block_ids, models = String[])
    for block_id in block_ids
        block_models = Data_Manager.get_block_models(block_id)
        required = required_pre_calculations(block_models, models)
        material = block_models.material
        names = union(Set{String}(block_models.pre_calculation), required)
        if material === nothing || !("Material" in models)
            # no deformation without a material (deformed coordinates stay 0), even when
            # the deck switches these on globally
            setdiff!(names, DEFORMATION_PRE_CALCULATIONS)
        else
            push!(names, "Deformed Bond Geometry")
        end
        "Deformation Gradient" in names && push!(names, "Shape Tensor")
        Data_Manager.set_block_models(block_id,
                                      BlockModels(material, block_models.damage,
                                                  block_models.thermal,
                                                  block_models.additive,
                                                  block_models.degradation,
                                                  order_pre_calculations(collect(names))))
    end
end

end
