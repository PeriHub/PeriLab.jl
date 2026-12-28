# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

module Shape_Tensor

using LinearAlgebra: Symmetric, eigvals
using ......Data_Manager
using ......Helpers: find_active_nodes, get_active_update_nodes, node_tensor, with_dof
import ..ONLY_FLAGGED_BONDS_CHANGED
using ......Geometry: compute_shape_tensors!
export init_model
export compute_model
export fields_for_local_synchronization

using ......ParameterSpec: @params, register_pre_calculation
"Switch only: this pre-calculation has no parameters."
@params "Computes the shape tensor of each node, needed for the deformation gradient" struct ShapeTensorParams
end
__init__() = register_pre_calculation("Shape Tensor", ShapeTensorParams)

"""
    init_model(nodes, p, pre_calculation, block)

Inits the shape tensor calculation.

# Arguments
- `nodes::AbstractVector{Int64}`: List of block nodes.
- `p::ShapeTensorParams`: The model parameters.
- `pre_calculation`: `nothing` (pre-calculations have no shared parameters).
- `block::Int64`: The current block.

"""
function init_model(nodes::AbstractVector{Int64}, p::ShapeTensorParams, pre_calculation,
                    block::Int64)
    dof = Data_Manager.get_dof()
    Data_Manager.create_constant_node_tensor_field("Shape Tensor", Float64, dof)
    Data_Manager.create_constant_node_tensor_field("Inverse Shape Tensor", Float64, dof)

    # should be done here, because the shape tensor is needed for the matrix based correspondence models
    nlist = Data_Manager.get_nlist()
    volume = Data_Manager.get_field("Volume")
    omega = Data_Manager.get_field("Influence Function")
    bond_damage = Data_Manager.get_bond_damage("NP1")
    undeformed_bond = Data_Manager.get_field("Bond Geometry")
    shape_tensor = Data_Manager.get_field("Shape Tensor")
    inverse_shape_tensor = Data_Manager.get_field("Inverse Shape Tensor")

    compute_shape_tensors!(shape_tensor,
                           inverse_shape_tensor,
                           nodes,
                           nlist,
                           volume,
                           omega,
                           bond_damage,
                           undeformed_bond)
    init_minimum_eigenvalue!(shape_tensor, nodes, block)
end

"""
    compute_model(nodes, p, pre_calculation, block, time, dt)

Compute the shape tensor.

# Arguments
- `nodes::AbstractVector{Int64}`: List of block nodes.
- `p::ShapeTensorParams`: The model parameters.
- `pre_calculation`: `nothing` (pre-calculations have no shared parameters).
- `block::Int64`: The current block.
- `time::Float64`: The current time.
- `dt::Float64`: The current time step.
"""
function compute_model(nodes::AbstractVector{Int64}, p::ShapeTensorParams, pre_calculation,
                       block::Int64, time::Float64, dt::Float64)
    nlist::BondScalarState{Int64} = Data_Manager.get_nlist()
    volume::NodeScalarField{Float64} = Data_Manager.get_field("Volume")
    omega::BondScalarState{Float64} = Data_Manager.get_field("Influence Function")
    bond_damage::BondScalarState{Float64} = Data_Manager.get_bond_damage("NP1")
    undeformed_bond::BondVectorField{Float64} = Data_Manager.get_field("Bond Geometry")
    shape_tensor::NodeTensorField{Float64} = Data_Manager.get_field("Shape Tensor")
    inverse_shape_tensor::NodeTensorField{Float64} = Data_Manager.get_field("Inverse Shape Tensor")
    # K only changes with the bond damage, so in the first pass of `compute_models` only the
    # flagged nodes (e.g. all at the first step) are computed. Additive and degradation models
    # change bonds without the flag.
    active_models = Data_Manager.get_active_models()
    if ONLY_FLAGGED_BONDS_CHANGED[] && !haskey(active_models, "Additive Model") &&
       !haskey(active_models, "Degradation Model")
        nodes = get_active_update_nodes(Data_Manager.get_field("Active")::Vector{Bool},
                                        Data_Manager.get_field("Update")::Vector{Bool},
                                        nodes,
                                        Data_Manager.get_field("Update Nodes")::Vector{Int64})
    end

    compute_shape_tensors!(shape_tensor,
                           inverse_shape_tensor,
                           nodes,
                           nlist,
                           volume,
                           omega,
                           bond_damage,
                           undeformed_bond)
    detach_nodes!(inverse_shape_tensor, nodes, block)
    detach_ill_conditioned!(inverse_shape_tensor, shape_tensor, nodes, block)
end

"""
    detach_nodes!(inverse_shape_tensor, nodes, block)

Sets the inverse shape tensor of the `nodes` whose damage index reached the `Detach Damage`
of the block material to zero: the deformation gradient, the correspondence bond forces and
the zero energy control then vanish for them, as for a node without bonds. Off (no effect)
for the default 1 and without damage models.
"""
function detach_nodes!(inverse_shape_tensor::NodeTensorField{Float64},
                       nodes::AbstractVector{Int64}, block::Int64)
    material = Data_Manager.get_block_models(block).material
    material === nothing && return nothing
    threshold::Float64 = material.base.detach_damage
    (threshold >= 1.0 || !Data_Manager.has_key("DamageNP1")) && return nothing
    damage = Data_Manager.get_damage("NP1")
    for iID in nodes
        damage[iID] >= threshold && (inverse_shape_tensor[iID, :, :] .= 0.0)
    end
    return nothing
end

const REFERENCE_EIGENVALUE = "Shape Tensor Initial Minimum Eigenvalue"

function eigenvalue_ratio(block::Int64)::Float64
    material = Data_Manager.get_block_models(block).material
    return material === nothing ? 0.0 : material.base.detach_eigenvalue_ratio
end

function minimum_eigenvalue(shape_tensor, iID::Int64, dof::Val)
    return minimum(eigvals(Symmetric(node_tensor(shape_tensor, iID, dof))))
end

"""
    init_minimum_eigenvalue!(shape_tensor, nodes, block)

Stores the smallest eigenvalue of the initial shape tensor of the `nodes`, the reference of
`Detach Eigenvalue Ratio`. The models are initialized again for every solver step, so only
nodes without a value (NaN) are set: a later step would store the damaged shape tensor.
"""
function init_minimum_eigenvalue!(shape_tensor::NodeTensorField{Float64},
                                  nodes::AbstractVector{Int64}, block::Int64)
    eigenvalue_ratio(block) > 0 || return nothing
    reference = Data_Manager.create_constant_node_scalar_field(REFERENCE_EIGENVALUE,
                                                               Float64;
                                                               default_value = NaN)
    with_dof() do dof
        for iID in nodes
            isnan(reference[iID]) &&
                (reference[iID] = minimum_eigenvalue(shape_tensor, iID, dof))
        end
    end
    return nothing
end

"""
    detach_ill_conditioned!(inverse_shape_tensor, shape_tensor, nodes, block)

Sets the inverse shape tensor of the `nodes` whose smallest eigenvalue of the shape tensor is
below `Detach Eigenvalue Ratio` of the block material times its initial value to zero, as
`detach_nodes!`. Off for the default 0. Broken bonds only decrease the eigenvalue, so a
detached node stays detached.
"""
function detach_ill_conditioned!(inverse_shape_tensor::NodeTensorField{Float64},
                                 shape_tensor::NodeTensorField{Float64},
                                 nodes::AbstractVector{Int64}, block::Int64)
    ratio = eigenvalue_ratio(block)
    ratio > 0 || return nothing
    reference = Data_Manager.get_field(REFERENCE_EIGENVALUE)::NodeScalarField{Float64}
    with_dof(dof -> _detach_ill_conditioned!(inverse_shape_tensor, shape_tensor, nodes,
                                             ratio, reference, dof))
    return nothing
end

function _detach_ill_conditioned!(inverse_shape_tensor, shape_tensor, nodes, ratio,
                                  reference, dof::Val)
    for iID in nodes
        if minimum_eigenvalue(shape_tensor, iID, dof) < ratio * reference[iID]
            @views inverse_shape_tensor[iID, :, :] .= 0.0
        end
    end
    return nothing
end

"""
    fields_for_local_synchronization(model::String)

Returns a user developer defined local synchronization. This happens before each model.



# Arguments

"""
function fields_for_local_synchronization(model::String)
    # download_from_cores = false
    # upload_to_cores = true
    # Data_Manager.set_local_synch(model, "Bond Forces", download_from_cores, upload_to_cores)
end

end
