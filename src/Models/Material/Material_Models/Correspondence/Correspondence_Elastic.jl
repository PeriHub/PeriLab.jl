# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

module Correspondence_Elastic
using .......Data_Manager
using .......ParameterSpec: @params, register_material
using .....Material_Basis: hooke_matrix
using .......Helpers: get_fourth_order, fast_mul!, get_mapping, tensor_buffer
using StaticArrays: SMatrix, MMatrix
import ..Correspondence_Law: law_fields, point_stress, point_stress_tangent, has_point_law
using ..Fourth_Order_Tensors: voigt_to_tensor4
export compute_stresses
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

"""
    _elastic_stresses!(nodes, dof, strain_increment, stress_N, stress_NP1)

Adds the elastic stress increment (the node's Hooke matrix, field "Material Gradient",
times the strain increment) to `stress_N` and stores the result in `stress_NP1`.
"""
function _elastic_stresses!(nodes::AbstractVector{Int64},
                            dof::Int64,
                            strain_increment::NodeTensorField{Float64},
                            stress_N::NodeTensorField{Float64},
                            stress_NP1::NodeTensorField{Float64})
    mapping = if dof == 2
        get_mapping(2)::SMatrix{3,2,Int64,6}
    elseif dof == 3
        get_mapping(3)::SMatrix{6,2,Int64,12}
    else
        get_mapping(dof)
    end

    hooke_matrix::NodeTensorField{Float64} = Data_Manager.get_field("Material Gradient")

    @inbounds for iID in nodes
        # Voigt-Notation
        for m in axes(mapping, 1)
            i = mapping[m, 1]
            j = mapping[m, 2]

            sNP1 = stress_N[iID, i, j]

            # Constitutive Relation: σ_ij^(n+1) = σ_ij^n + C_ijkl * Δε_kl
            for k in axes(mapping, 1)
                i_k = mapping[k, 1]
                j_k = mapping[k, 2]
                factor = (i_k == j_k) ? 1.0 : 2.0   # Voigt: γ = 2ε für Schub
                sNP1 += hooke_matrix[iID, m, k] *
                        factor * strain_increment[iID, i_k, j_k]
            end

            stress_NP1[iID, i, j] = sNP1
            if i != j
                stress_NP1[iID, j, i] = sNP1
            end
        end
    end
end

"""
    compute_stresses(nodes, dof, p, material, time, dt, strain_increment, stress_N, stress_NP1)

Computes the stresses of `nodes`.

# Arguments
- `nodes::AbstractVector{Int64}`: The block nodes.
- `dof::Int64`: Degrees of freedom.
- `p`: The model parameters (the model's `@params` struct).
- `material::BlockMaterial`: The typed block material (base, moduli, symmetry).
- `time::Float64`: The current time.
- `dt::Float64`: The current time step.
- `strain_increment`: Strain increment.
- `stress_N`: Stress of step N.
- `stress_NP1`: Stress of step N+1, updated in place.
"""
function compute_stresses(nodes::AbstractVector{Int64}, dof::Int64,
                          p::CorrespondenceElasticParams, material,
                          time::Float64, dt::Float64,
                          strain_increment::NodeTensorField{Float64},
                          stress_N::NodeTensorField{Float64},
                          stress_NP1::NodeTensorField{Float64})
    return _elastic_stresses!(nodes, dof, strain_increment, stress_N, stress_NP1)
end

has_point_law(::Type{<:CorrespondenceElasticParams}) = true

"Hooke matrix of every point (Voigt, field \"Material Gradient\")."
function law_fields(p::CorrespondenceElasticParams, material)
    return (hooke_matrix = Data_Manager.get_field("Material Gradient")::Array{Float64,3},)
end

"""
    point_stress(p::CorrespondenceElasticParams, fields, i, strain_increment, stress_N, stress)

``σ_{N+1} = σ_N + C : Δε`` with the Hooke matrix `C` of point `i` (Voigt, engineering
shear strain). The stress of preceding parts is not used.
"""
function point_stress(p::CorrespondenceElasticParams, fields, i::Int64,
                      strain_increment::SMatrix{D,D,Float64},
                      stress_N::SMatrix{D,D,Float64}, stress) where {D}
    hooke = fields.hooke_matrix
    mapping = voigt_mapping(Val(D))
    stress_NP1 = MMatrix(stress_N)
    @inbounds for m in axes(mapping, 1)
        row, column = mapping[m, 1], mapping[m, 2]
        value = stress_N[row, column]
        for k in axes(mapping, 1)
            k_row, k_column = mapping[k, 1], mapping[k, 2]
            factor = k_row == k_column ? 1.0 : 2.0
            value += hooke[i, m, k] * factor * strain_increment[k_row, k_column]
        end
        stress_NP1[row, column] = value
        stress_NP1[column, row] = value
    end
    return SMatrix(stress_NP1)
end

"Tangent `∂σ/∂Δε` of point `i`: its Hooke matrix; independent of the preceding parts."
function point_stress_tangent(p::CorrespondenceElasticParams, fields, i::Int64,
                              strain_increment::SMatrix{D,D,Float64}, stress_N, stress,
                              tangent) where {D}
    return voigt_to_tensor4(hooke_voigt(fields.hooke_matrix, i, Val(D)), Val(D))
end

hooke_voigt(hooke, i::Int64, ::Val{2}) = SMatrix{3,3,Float64}(view(hooke, i, :, :))
hooke_voigt(hooke, i::Int64, ::Val{3}) = SMatrix{6,6,Float64}(view(hooke, i, :, :))

voigt_mapping(::Val{2}) = get_mapping(2)::SMatrix{3,2,Int64,6}
voigt_mapping(::Val{3}) = get_mapping(3)::SMatrix{6,2,Int64,12}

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
    compute_stresses_ba(nodes, nlist, dof, p, material, time, dt, strain_increment, stress_N, stress_NP1)

Computes the bond-associated stresses of `nodes`.

# Arguments
- `nodes::AbstractVector{Int64}`: The block nodes.
- `nlist`: The neighborhood list.
- `dof::Int64`: Degrees of freedom.
- `p`: The model parameters (the model's `@params` struct).
- `material::BlockMaterial`: The typed block material (base, moduli, symmetry).
- `time::Float64`: The current time.
- `dt::Float64`: The current time step.
- `strain_increment`: Strain increment.
- `stress_N`: Stress of step N.
- `stress_NP1`: Stress of step N+1, updated in place.
"""
function compute_stresses_ba(nodes, nlist, dof::Int64, p::CorrespondenceElasticParams,
                             material, time::Float64, dt::Float64, strain_increment,
                             stress_N, stress_NP1)
    @views mapping = get_mapping(dof)
    sNP1 = tensor_buffer(stress_NP1)
    # without dependent tables the moduli are constant: the Hooke matrix stored at init
    hooke_field = Data_Manager.get_field("Material Gradient")::NodeTensorField{Float64}
    constant_moduli = isempty(material.tables)
    for iID in nodes
        hookeMatrix = constant_moduli ? view(hooke_field, iID, :, :) :
                      hooke_matrix(material, dof, iID)
        @fastmath @inbounds @simd for jID in eachindex(nlist[iID])
            fast_mul!(sNP1, hookeMatrix, strain_increment[iID][jID], stress_N[iID][jID],
                      mapping)
            stress_NP1[iID][jID] = SMatrix(sNP1)
        end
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
