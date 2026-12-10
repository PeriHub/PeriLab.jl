# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

module Correspondence_Elastic
using .......Data_Manager
using .......ParameterSpec: @params, register_material
using .....Material_Basis: hooke_matrix
using StaticArrays: SMatrix
import ..Correspondence_Law: law_fields, point_stress, point_stress_tangent, has_point_law
using ..Correspondence_Law: node_of
using ..Fourth_Order_Tensors: voigt_to_tensor4, node_voigt_matrix, engineering_voigt,
                              symmetric_tensor
export fe_support
export init_model
export fields_for_local_synchronization

"Parameters of Correspondence Elastic beyond the shared material keys (none)."
@params "Linear elastic correspondence material based on the deformation gradient" struct CorrespondenceElasticParams
end
__init__() = register_material("Correspondence Elastic", CorrespondenceElasticParams)

"""
  fe_support()

Gives the information if the material supports the FEM part of PeriLab

# Arguments

# Returns
- bool: true - for FEM support; false - for no FEM support

Example:
```julia
println(fe_support())
false
```
"""
function fe_support()
    return true
end

has_point_law(::Type{<:CorrespondenceElasticParams}) = true

"Hooke matrix of every point (Voigt, field \"Material Gradient\")."
function law_fields(p::CorrespondenceElasticParams, material, time::Float64, dt::Float64)
    return (hooke_matrix = Data_Manager.get_field("Material Gradient")::Array{Float64,3},)
end

"""
    point_stress(p::CorrespondenceElasticParams, fields, point, strain_increment, stress_N, stress)

``σ_{N+1} = σ_N + C : Δε`` with the Hooke matrix `C` of the node of `point` (Voigt,
engineering shear strain). The stress of preceding parts is not used.
"""
@inline function point_stress(p::CorrespondenceElasticParams, fields, point,
                              strain_increment::SMatrix{D,D,Float64},
                              stress_N::SMatrix{D,D,Float64}, stress) where {D}
    hooke = node_voigt_matrix(fields.hooke_matrix, node_of(point), Val(D))
    return stress_N + symmetric_tensor(hooke * engineering_voigt(strain_increment))
end

"Tangent `∂σ/∂Δε` of `point`: the Hooke matrix of its node; independent of the preceding parts."
function point_stress_tangent(p::CorrespondenceElasticParams, fields, point,
                              strain_increment::SMatrix{D,D,Float64}, stress_N, stress,
                              tangent) where {D}
    return voigt_to_tensor4(node_voigt_matrix(fields.hooke_matrix, node_of(point), Val(D)),
                            Val(D))
end

"""
    init_model(nodes, p, material, block)

Initializes the model fields of `nodes`.

# Arguments
- `nodes::AbstractVector{Int64}`: The block nodes.
- `p`: The model parameters (the model's `@params` struct).
- `material::BlockMaterial`: The typed block material (base, moduli, symmetry).
"""
function init_model(nodes::AbstractVector{Int64}, p::CorrespondenceElasticParams, material,
                    block::Int64)
    dof::Int64 = Data_Manager.get_dof()
    hooke::NodeTensorField{Float64} = Data_Manager.create_constant_node_tensor_field("Material Gradient",
                                                                                     Float64,
                                                                                     Int64((dof *
                                                                                            (dof +
                                                                                             1)) /
                                                                                           2))
    for iID in nodes
        @views hooke[iID, :, :] = hooke_matrix(material, dof, iID)
    end
end

"""
	fields_for_local_synchronization(model::String)

Returns a user developer defined local synchronization. This happens before each model.



# Arguments

"""
function fields_for_local_synchronization(model::String)
    #download_from_cores = false
    #upload_to_cores = true
    #Data_Manager.set_local_synch(model, "Bond Forces", download_from_cores, upload_to_cores)
end

end
