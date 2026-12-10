# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

module Bondbased_Elastic

using .......Data_Manager
using ......ParameterSpec: @params, register_material
using .......PeriLabExceptions: @abort
using ....Material_Basis: compute_bond_based_constants
using ....Element_Tangent: ElementTangent
import ....Element_Tangent: compute_tangent!, has_tangent
using .......Helpers: MINBATCH
using LinearAlgebra: I
using Polyester: @batch
using StaticArrays: SMatrix
using TimerOutputs: @timeit
export init_model
export fe_support
export compute_model

"Parameters of Bond-based Elastic beyond the shared material keys (none)."
@params "Linear elastic bond-based material; the Poisson's ratio is fixed by the formulation" struct BondbasedElasticParams
end
__init__() = register_material("Bond-based Elastic", BondbasedElasticParams)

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
    return false
end

"""
  init_model(nodes::AbstractVector{Int64}, p::BondbasedElasticParams, material, block::Int64)

Initializes the material model.

# Arguments
  - `nodes::AbstractVector{Int64}`: List of block nodes.
  - `p::BondbasedElasticParams`: Model parameters.
  - `material::BlockMaterial`: Typed block material (symmetry, moduli).
"""
function init_model(nodes::AbstractVector{Int64},
                    p::BondbasedElasticParams,
                    material,
                    block::Int64)
    constant = Data_Manager.create_constant_node_scalar_field("Bond Based Constant",
                                                              Float64)
    horizon = Data_Manager.get_field("Horizon")
    symmetry::String = material.symmetry
    compute_bond_based_constants(nodes, symmetry, constant, horizon)
end

"""
    model_fields(p::BondbasedElasticParams, material)

Fields and moduli the bond forces and the tangent read, loaded once per call.
"""
function model_fields(p::BondbasedElasticParams, material, ::Val{D}) where {D}
    return (constant = Data_Manager.get_field("Bond Based Constant")::Vector{Float64},
            youngs_modulus = material.moduli.youngs_modulus,
            bond_length = Data_Manager.get_field("Bond Length")::BondScalarState{Float64},
            deformed_bond = Data_Manager.get_field("Deformed Bond Geometry",
                                                   "NP1")::BondVectorState{Float64,D},
            deformed_bond_length = Data_Manager.get_field("Deformed Bond Length",
                                                          "NP1")::BondScalarState{Float64},
            bond_damage = Data_Manager.get_bond_damage("NP1"),
            bond_force = Data_Manager.get_field("Bond Forces")::BondVectorState{Float64,D})
end
function model_fields(p::BondbasedElasticParams, material)
    return model_fields(p, material, Val(Data_Manager.get_dof()))
end

"""
	compute_model(nodes::AbstractVector{Int64}, p::BondbasedElasticParams, material, block::Int64, time::Float64, dt::Float64)

Computes the elastic bond forces of `nodes` into the field `"Bond Forces"`.

# Arguments
- `nodes::AbstractVector{Int64}`: List of block nodes.
- `p::BondbasedElasticParams`: Model parameters.
- `material::BlockMaterial`: Typed block material (symmetry, moduli).
- `time::Float64`: The current time.
- `dt::Float64`: The current time step.
"""
function compute_model(nodes::AbstractVector{Int64},
                       p::BondbasedElasticParams,
                       material,
                       block::Int64,
                       time::Float64,
                       dt::Float64)
    @timeit "bond forces" compute_bond_forces!(nodes, p, material,
                                               Val(Data_Manager.get_dof()))
    return nothing
end

# function barrier: the fields are typed inside, their NamedTuple is not allocated
function compute_bond_forces!(nodes::AbstractVector{Int64}, p::BondbasedElasticParams,
                              material, dimension::Val)
    return compute_bond_forces!(nodes, p, model_fields(p, material, dimension))
end

function compute_bond_forces!(nodes::AbstractVector{Int64}, p::BondbasedElasticParams,
                              fields::NamedTuple)
    check_deformed_bond_lengths(nodes, fields.deformed_bond_length)
    @batch minbatch=MINBATCH for i in nodes
        bond_forces!(fields.bond_force[i], p, fields, i)
    end
    return nothing
end

function check_deformed_bond_lengths(nodes::AbstractVector{Int64}, deformed_bond_length)
    for i in nodes
        any(iszero, deformed_bond_length[i]) &&
            @abort "Length of bond is zero due to its deformation."
    end
    return nothing
end

"""
    bond_forces!(bond_force_i, p::BondbasedElasticParams, fields, i::Int64)

Bond forces of point `i`,

``t_q = \\frac{c_i E_i}{2} d_q \\frac{l_q - L_q}{L_q} n_q``,

with the bond based constant `c_i`, the bond damage `d_q`, the undeformed and deformed
bond lengths `L_q`, `l_q` and the deformed bond direction `n_q`.
"""
function bond_forces!(bond_force_i::AbstractVector, p::BondbasedElasticParams, fields,
                      i::Int64)
    stiffness = bond_stiffness_constant(fields, i)
    deformed_bond = fields.deformed_bond[i]
    deformed_length = fields.deformed_bond_length[i]
    bond_length = fields.bond_length[i]
    damage = fields.bond_damage[i]
    @inbounds @fastmath for q in eachindex(bond_force_i)
        bond_force_i[q] = stiffness * damage[q] * (deformed_length[q] - bond_length[q]) /
                          bond_length[q] * deformed_bond[q] / deformed_length[q]
    end
    return nothing
end

"""
    compute_tangent!(tangent::ElementTangent, p::BondbasedElasticParams, fields, i::Int64)

Tangent of the bond forces of point `i` with respect to the bond displacements,

``B_q = \\frac{c_i E_i}{2} d_q \\left[\\frac{n_q n_q^T}{L_q} + \\frac{l_q - L_q}{L_q l_q}(I - n_q n_q^T)\\right]``.

The bonds are not coupled (no point quantity).
"""
function compute_tangent!(tangent::ElementTangent{D}, p::BondbasedElasticParams, fields,
                          i::Int64) where {D}
    stiffness = bond_stiffness_constant(fields, i)
    deformed_bond = fields.deformed_bond[i]
    deformed_length = fields.deformed_bond_length[i]
    bond_length = fields.bond_length[i]
    damage = fields.bond_damage[i]
    identity_matrix = SMatrix{D,D,Float64}(I)
    @inbounds for q in eachindex(tangent.bond_stiffness)
        direction = deformed_bond[q] / deformed_length[q]
        axial = direction * direction'
        stretch = (deformed_length[q] - bond_length[q]) / bond_length[q]
        tangent.bond_stiffness[q] = stiffness * damage[q] *
                                    (axial / bond_length[q] +
                                     stretch / deformed_length[q] *
                                     (identity_matrix - axial))
    end
    return tangent
end

has_tangent(::Type{BondbasedElasticParams}) = true

function bond_stiffness_constant(fields, i::Int64)
    0.5 * fields.constant[i] *
    node_value(fields.youngs_modulus, i)
end

node_value(value::Real, ::Int64) = value
node_value(values::AbstractVector, i::Int64) = values[i]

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
