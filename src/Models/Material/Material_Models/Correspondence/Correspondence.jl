# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

module Correspondence

using TimerOutputs: @timeit_debug

using .....Data_Manager
using .....PeriLabExceptions: @abort
using ....Zero_Energy_Control
using .....ModuleLoader: find_registered_modules, licensed_modules
using ......ParameterSpec: model_parts, model_module, model_function
include("./Fourth_Order_Tensors.jl")
using .Fourth_Order_Tensors
include("./Correspondence_Law.jl")
using .Correspondence_Law
import .Correspondence_Law: has_point_laws, to_global_axes
include("./Abaqus_Support.jl")
for file in find_registered_modules(@__DIR__, "register_material")
    include(file)
end
include("../Material_template/correspondence_template.jl")

using LinearAlgebra
using StaticArrays: SVector
using Rotations
include("./Bond_Associated_Correspondence.jl")
using .Bond_Associated_Correspondence
using ....Material_Basis: compute_Piola_Kirchhoff_stress!
using .......Helpers: invert, rotate, node_tensor, determinant, smat, matrix_diff!,
                      fast_mul!, mat_mul!, each_call, MINBATCH, with_dof
using Polyester: @batch
using StaticArrays: SMatrix, MMatrix, SArray, MArray
using ....Element_Tangent: ElementTangent
import ....Element_Tangent: compute_tangent!
using .......Geometry: compute_strain!, compute_linear_strain!

export init_model
export compute_model
export fields_for_local_synchronization
export register_formulation

############################################################################################
# licensed formulations

"Formulations of licensed modules (type `CorrespondenceFormulation`), by name."
const FORMULATIONS = Dict{String,Module}()

global licensed = Any[]

"""
    register_formulation(name, formulation_module)

Called by a licensed formulation module (in `__init__`): `formulation_module` provides
`init_model(nodes, material)`, `compute_model(nodes, material, block, time, dt)` and
`fields_for_local_synchronization(model)`.
"""
function register_formulation(name::String, formulation_module::Module)
    (FORMULATIONS[name] = formulation_module; nothing)
end

"""
    load_licensed_models()

Includes the licensed correspondence formulations (license type
`CorrespondenceFormulation`) once; they register themselves.
"""
function load_licensed_models()
    isempty(licensed) || return licensed
    global licensed = licensed_modules(@__MODULE__, "CorrespondenceFormulation")
    return licensed
end

"""
    load_licensed_models(raw_deck)

Loads the licensed formulations only if a material of the raw input deck uses one
(`Horizon Partitions`), so that other runs never contact the license server.
"""
function load_licensed_models(raw_deck::AbstractDict)
    models = get(get(raw_deck, "PeriLab", Dict()), "Models", nothing)
    models isa AbstractDict || return Any[]
    materials = get(models, "Material Models", nothing)
    materials isa AbstractDict || return Any[]
    any(m -> m isa AbstractDict && haskey(m, "Horizon Partitions"), values(materials)) ||
        return Any[]
    return load_licensed_models()
end
load_licensed_models(raw_deck) = Any[]

"Licensed formulation of the material, or `nothing` for the point or bond-associated one."
function licensed_formulation(material)
    material.base.horizon_partitions === nothing && return nothing
    formulation = get(FORMULATIONS, "Horizon Partition", nothing)
    formulation === nothing &&
        @abort "\"Horizon Partitions\" needs the licensed horizon-partition correspondence formulation (feature 'correspondence')."
    return formulation
end

"""
    init_model(nodes, material, block)

Initializes the correspondence model and its parts for a block.

# Arguments
- `nodes::AbstractVector{Int64}`: The block nodes.
- `material::BlockMaterial`: The typed block material (base, moduli, symmetry).
- `block::Int64`: The block.
"""
function init_model(nodes::AbstractVector{Int64}, material, block::Int64)
    # a missing Symmetry means isotropic (the Hooke matrix uses material.hooke_symmetry);
    # in 2D the Hooke matrix aborts without plane strain / plane stress
    dof = Data_Manager.get_dof()
    Data_Manager.create_node_tensor_field("Strain", Float64, dof)
    Data_Manager.create_constant_node_tensor_field("Strain Increment", Float64, dof)
    Data_Manager.create_node_tensor_field("Cauchy Stress", Float64, dof)
    Data_Manager.create_node_scalar_field("von Mises Stress", Float64)
    for part in model_parts(material.model)
        model_module(part).init_model(nodes, part, material, block)
    end
    if material.base.bond_associated
        return Bond_Associated_Correspondence.init_model(nodes, material)
    end
    formulation = licensed_formulation(material)
    formulation === nothing || return Base.invokelatest(formulation.init_model, nodes,
                             material)
    Zero_Energy_Control.init_model(nodes, material, block)
end

"""
    fields_for_local_synchronization(model, material)

Registers the fields the correspondence parts synchronize locally.
"""
function fields_for_local_synchronization(model::String, material)
    for part in model_parts(material.model)
        model_module(part).fields_for_local_synchronization(model)
    end
    if material.base.bond_associated
        Bond_Associated_Correspondence.fields_for_local_synchronization(model)
    end
    formulation = licensed_formulation(material)
    formulation === nothing ||
        Base.invokelatest(formulation.fields_for_local_synchronization, model)
end

"""
    compute_model(nodes, material, block, time, dt)

Computes the correspondence forces of a block.

# Arguments
- `nodes::AbstractVector{Int64}`: The block nodes.
- `material::BlockMaterial`: The typed block material (base, moduli, symmetry).
- `block::Int64`: The block.
- `time::Float64`: The current time.
- `dt::Float64`: The current time step.
"""
function compute_model(nodes::AbstractVector{Int64}, material, block::Int64, time::Float64,
                       dt::Float64)
    if material.base.bond_associated
        return Bond_Associated_Correspondence.compute_model(nodes, material, block, time,
                                                            dt)
    end
    formulation = licensed_formulation(material)
    formulation === nothing ||
        return Base.invokelatest(formulation.compute_model, nodes, material, block, time,
                                 dt)
    return compute_correspondence_model(nodes, material, block, time, dt)
end

"""
    compute_correspondence_model(nodes, material, block, time, dt)

Computes the strains, the stresses of the material parts and the bond forces (including the
zero energy control) of `nodes`. If every material part is a law per point
(`has_point_law`), one threaded pass per point does all of it (`compute_points!`).

# Arguments
- `nodes::AbstractVector{Int64}`: The block nodes.
- `material::BlockMaterial`: The typed block material (base, moduli, symmetry).
- `block::Int64`: The block.
- `time::Float64`: The current time.
- `dt::Float64`: The current time step.
"""
function compute_correspondence_model(nodes::AbstractVector{Int64},
                                      material,
                                      block::Int64,
                                      time::Float64,
                                      dt::Float64)
    @timeit_debug "zero energy stiffness" Zero_Energy_Control.compute_zero_energy_control(nodes,
                                                                                          material,
                                                                                          block,
                                                                                          time,
                                                                                          dt)
    # with_dof: the dimension is static inside, the field bundles are concrete
    if has_point_laws(material)
        @timeit_debug "points" with_dof(D -> compute_points!(nodes,
                                                             point_fields(material, D, time,
                                                                          dt)))
    else
        # parts without a law per point compute on node arrays
        @timeit_debug "strain increment" compute_strain_increment!(nodes, material)
        @timeit_debug "stresses" compute_stresses!(nodes, material, time, dt)
        @timeit_debug "bond forces" with_dof(D -> compute_bond_forces!(nodes,
                                                                       formulation_fields(material,
                                                                                          D)))
    end
    if Data_Manager.has_key("Anisotropic Force Filter")
        @timeit_debug "anisotropic bond damage" filter_failed_axes!(nodes,
                                                                    Data_Manager.get_field("Bond Forces"),
                                                                    Data_Manager.get_bond_damage("NP1"))
    end
    return nothing
end

"""
    compute_strain_increment!(nodes, material)

Strain of step N+1 from the deformation gradient (Green-Lagrange, or the linear strain
with `Linear Strain`) and its increment to step N.
"""
function compute_strain_increment!(nodes::AbstractVector{Int64}, material)
    deformation_gradient = Data_Manager.get_field("Deformation Gradient")::NodeTensorField{Float64}
    strain_N = Data_Manager.get_field("Strain", "N")::NodeTensorField{Float64}
    strain_NP1 = Data_Manager.get_field("Strain", "NP1")::NodeTensorField{Float64}
    strain_increment = Data_Manager.get_field("Strain Increment")::NodeTensorField{Float64}
    if material.base.linear_strain
        compute_linear_strain!(nodes, deformation_gradient, strain_NP1)
    else
        compute_strain!(nodes, deformation_gradient, strain_NP1)
    end
    matrix_diff!(strain_increment, nodes, strain_NP1, strain_N)
    return nothing
end

"""
    compute_stresses!(nodes, material, time, dt)

Stresses of step N+1 of all material parts. With material orientations the parts compute
in material coordinates: stress of step N and strain increment are rotated forward, the
new stress back.
"""
function compute_stresses!(nodes::AbstractVector{Int64}, material, time::Float64,
                           dt::Float64)
    dof = Data_Manager.get_dof()
    strain_increment = Data_Manager.get_field("Strain Increment")::NodeTensorField{Float64}
    stress_N = Data_Manager.get_field("Cauchy Stress", "N")::NodeTensorField{Float64}
    stress_NP1 = Data_Manager.get_field("Cauchy Stress", "NP1")::NodeTensorField{Float64}
    rotation = Data_Manager.get_rotation()
    if rotation
        rotation_tensor = Data_Manager.get_field("Rotation Tensor")::NodeTensorField{Float64}
        rotate(nodes, stress_N, rotation_tensor, false)
        rotate(nodes, strain_increment, rotation_tensor, false)
    end
    # a law per point gets the stress of the preceding parts: start from step N
    for iID in nodes
        @views stress_NP1[iID, :, :] .= stress_N[iID, :, :]
    end
    # the parts of a composite have different types: a loop would box them
    each_call(compute_stresses_part!, model_parts(material.model), nodes, dof, material,
              time, dt, strain_increment, stress_N, stress_NP1)
    rotation && rotate(nodes, stress_NP1, rotation_tensor, true)
    return nothing
end

function compute_stresses_part!(part, nodes, dof::Int64, material, time::Float64,
                                dt::Float64, strain_increment, stress_N, stress_NP1)
    if has_point_law(typeof(part))
        fields = law_fields(part, material, time, dt)
        with_dof(D -> point_law_stresses!(nodes, part, fields, D, strain_increment,
                                          stress_N, stress_NP1))
        return nothing
    end
    model_function(part, Val(:compute_stresses))(nodes, dof, part, material, time, dt,
                                                 strain_increment, stress_N, stress_NP1)
    return nothing
end

"Stresses of a law per point on node arrays (composites with array-based parts)."
function point_law_stresses!(nodes::AbstractVector{Int64}, part, fields, ::Val{D},
                             strain_increment::Array{Float64,3},
                             stress_N::Array{Float64,3},
                             stress_NP1::Array{Float64,3}) where {D}
    for iID in nodes
        stress = point_stress(part, fields, iID, node_tensor(strain_increment, iID, Val(D)),
                              node_tensor(stress_N, iID, Val(D)),
                              node_tensor(stress_NP1, iID, Val(D)))
        store_tensor!(stress_NP1, iID, stress)
    end
    return nothing
end

"""
    filter_failed_axes!(nodes, bond_force, bond_damage)

Anisotropic bond damage: removes the bond force components along the failed material
axes, f = (I - sum_k chi_k a_k a_k^T) f. The axes a_k are the columns of the rotation
tensor. The scalar bond damage still scales the force as before.
"""
function filter_failed_axes!(nodes::AbstractVector{Int64},
                             bond_force::BondVectorState{Float64,D},
                             bond_damage::BondScalarState{Float64}) where {D}
    axis_failure = Data_Manager.get_field("Anisotropic Axis Failure")::BondVectorState{Bool,
                                                                                       D}
    rotation_tensor = Data_Manager.get_field("Rotation Tensor")::NodeTensorField{Float64}
    @inbounds for iID in nodes
        failure = axis_failure[iID]
        any(any, failure) || continue
        forces = bond_force[iID]
        R = node_tensor(rotation_tensor, iID, Val(D))
        for jID in eachindex(forces)
            any(failure[jID]) || continue
            # material components of the force, those along failed axes removed
            forces[jID] = R * ((transpose(R) * forces[jID]) .* .!failure[jID])
        end
    end
end

include("./Correspondence_Formulation.jl")

end
