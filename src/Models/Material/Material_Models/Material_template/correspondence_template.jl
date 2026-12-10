# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

module Correspondence_template

using .......Data_Manager
using .......ParameterSpec: @params, register_material
import ..Correspondence_Law: law_fields, point_stress, point_stress_tangent, has_point_law
export fe_support
export init_model
export fields_for_local_synchronization

"""
    CorrespondenceTemplateParams

Declare the YAML keys your model needs beyond the shared material keys (Symmetry,
moduli, … are in `material.base` / `material.moduli`). Register it under your model
name by uncommenting `__init__`. Put the copy in `Material_Models/Correspondence`: the
models defined there run in the correspondence formulation. The template stays
unregistered so that a copy never collides with it.

A correspondence material is a law per point (see `Correspondence_Law`): the
formulation computes strains, rotations and bond forces, the law only the stress of one
point (a node, or a bond in the bond-associated formulation).
"""
@params "Template of a correspondence material; copy it to add a new correspondence material" struct CorrespondenceTemplateParams
end
# __init__() = register_material("Correspondence Template", CorrespondenceTemplateParams)

"""
  fe_support()

Gives the information if the material supports the FEM part of PeriLab

- bool: true - for FEM support; false - for no FEM support
"""
function fe_support()
    return false
end

"""
  init_model(nodes::AbstractVector{Int64}, p::CorrespondenceTemplateParams, material, block::Int64)

Creates the fields of the law (e.g. history variables with `create_node_scalar_field`;
for the bond-associated formulation, `material.base.bond_associated`, bond fields).

  - `nodes::AbstractVector{Int64}`: List of block nodes.
  - `p::CorrespondenceTemplateParams`: The model parameters.
  - `material::BlockMaterial`: The typed block material (base, moduli, symmetry).
  - `block::Int64`: The block.
"""
function init_model(nodes::AbstractVector{Int64}, p::CorrespondenceTemplateParams, material,
                    block::Int64)
end

has_point_law(::Type{<:CorrespondenceTemplateParams}) = true

"""
    law_fields(p::CorrespondenceTemplateParams, material, time, dt)

Fields the law reads or writes, loaded once per call. Assert concrete field types
(`::Vector{Float64}`, `::Array{Float64,3}`): the formulation does not allocate then.
"""
function law_fields(p::CorrespondenceTemplateParams, material, time::Float64, dt::Float64)
    return (;)
end

"""
    point_stress(p::CorrespondenceTemplateParams, fields, point, strain_increment, stress_N, stress)

Stress of step N+1 of `point` (in material axes, `SMatrix`) from the strain increment,
the stress of step N and the stress `stress` of the preceding material parts. Read node
values at `node_of(point)`, history values with `history(field, point)` and write them
with `store_history!(field, point, value)` (step N+1 only). This template keeps the
stress of the preceding parts.
"""
function point_stress(p::CorrespondenceTemplateParams, fields, point, strain_increment,
                      stress_N, stress)
    return stress
end

"""
    point_stress_tangent(p::CorrespondenceTemplateParams, fields, point, strain_increment, stress_N, stress, tangent)

Algorithmic tangent `∂σ_{N+1}/∂Δε` (fourth order tensor, see `Fourth_Order_Tensors`) from
the tangent `tangent` of the preceding parts; consistent with `point_stress`. Without a
tangent, define `has_law_tangent(::Type{<:CorrespondenceTemplateParams}) = false` instead.
"""
function point_stress_tangent(p::CorrespondenceTemplateParams, fields, point,
                              strain_increment, stress_N, stress, tangent)
    return tangent
end

"""
    fields_for_local_synchronization(model::String)

Returns a user developer defined local synchronization. This happens before each model.
"""
function fields_for_local_synchronization(model::String)
    # download_from_cores = false
    # upload_to_cores = true
    # Data_Manager.set_local_synch(model, "Bond Forces", download_from_cores, upload_to_cores)
end

end
