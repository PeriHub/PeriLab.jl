# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

module Thermal_Expansion
using LinearAlgebra
using StaticArrays
using TimerOutputs: @timeit
using .....Data_Manager
using .....PeriLabExceptions: @abort
using .....Helpers: with_dof
using ...Pre_Calculation: Deformation_Gradient
export fields_for_local_synchronization
export compute_model
export init_model

using ......ParameterSpec: @params, register_thermal, ParseContext, add_error!, join_path
import ......ParameterSpec: check!
@params "Thermal strain from the change of temperature" struct ThermalExpansionParams
    "[Thermal expansion](https://en.wikipedia.org/wiki/Thermal_expansion) coefficient, the thermal strain per temperature change: one value, or one per direction"
    thermal_expansion_coefficient::Union{Float64,
                                         Vector{Float64}} = req("Thermal Expansion Coefficient")
    "Temperature without thermal strain; 0 if not given"
    reference_temperature::Union{Nothing,Float64} = opt("Reference Temperature";
                                                        default = nothing)
    "Temperature below which a node keeps its stress (liquid nodes are stress-free in the current configuration; additive prints: Tg or crystallisation temperature). Enables residual stresses with the Linear Static Matrix Based solver (node field Stress-Free Strain)"
    solidification_temperature::Union{Nothing,Float64} = opt("Solidification Temperature";
                                                             default = nothing)
    "Viscosity of the melt at the Melt Temperature (stress unit × s, e.g. 1e-3 MPa s = 1000 Pa s). Switches on the viscous melt above the Solidification Temperature (Tg): Maxwell relaxation of the stress with the WLF viscosity through (Tg, Viscosity at Solidification) and (Melt Temperature, Melt Viscosity), not below this value"
    melt_viscosity::Union{Nothing,Float64} = opt("Melt Viscosity"; default = nothing,
                                                 min = 0.0)
    "Temperature of the Melt Viscosity, e.g. the print temperature"
    melt_temperature::Union{Nothing,Float64} = opt("Melt Temperature"; default = nothing)
    "Viscosity at the Solidification Temperature (Tg) of the WLF equation, required with Melt Viscosity (stress unit × s, e.g. 1e6 MPa s = 1e12 Pa s)"
    viscosity_at_solidification::Union{Nothing,Float64} = opt("Viscosity at Solidification";
                                                              default = nothing, min = 0.0)
    "Constant C1 of the WLF equation log10(η/η_s) = -C1 (T - T_s) / (C2 + T - T_s); C2 follows from the melt point"
    wlf_c1::Float64 = opt("WLF C1"; default = 17.44, min = 0.0)
end

function check!(p::ThermalExpansionParams, path::String, ctx::ParseContext)
    p.melt_viscosity === nothing && return nothing
    p.solidification_temperature === nothing &&
        add_error!(ctx, join_path(path, "Melt Viscosity"),
                   "needs a Solidification Temperature (Tg)")
    p.viscosity_at_solidification === nothing &&
        add_error!(ctx, join_path(path, "Melt Viscosity"),
                   "needs a Viscosity at Solidification")
    p.melt_temperature === nothing &&
        add_error!(ctx, join_path(path, "Melt Viscosity"), "needs a Melt Temperature")
    (p.melt_temperature === nothing || p.solidification_temperature === nothing ||
     p.viscosity_at_solidification === nothing) && return nothing
    p.melt_temperature > p.solidification_temperature ||
        add_error!(ctx, join_path(path, "Melt Temperature"),
                   "must be above the Solidification Temperature")
    p.wlf_c1 > log10(p.viscosity_at_solidification / p.melt_viscosity) ||
        add_error!(ctx, join_path(path, "WLF C1"),
                   "must be larger than log10(Viscosity at Solidification / Melt Viscosity), else no WLF curve passes through both points")
    return nothing
end

"Eigenstrain field of the residual stresses (Static_Thermomechanics.STRESS_FREE_STRAIN)."
const STRESS_FREE_STRAIN = "Stress-Free Strain"
"Temperature of the last mechanical state (Static_Thermomechanics.MECHANICAL_TEMPERATURE)."
const MECHANICAL_TEMPERATURE = "Mechanical Temperature"
__init__() = register_thermal("Thermal Expansion", ThermalExpansionParams)
function thermal_expansion_matrix(alpha::T,
                                  ::Val{2}) where {T<:Union{Float64,Vector{Float64}}}
    if length(alpha) == 1
        return alpha_mat = SMatrix{2,2,Float64}(alpha, 0.0, 0.0, alpha)
    elseif length(alpha) == 2
        return alpha_mat = SMatrix{2,2,Float64}(alpha[1], 0.0, 0.0, alpha[2])
    elseif length(alpha) == 4
        @abort "Full heat expansion matrix is not implemented yet."
        return alpha_mat = SMatrix{2,2,Float64}(0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    end
end
function thermal_expansion_matrix(alpha::T,
                                  ::Val{3}) where {T<:Union{Float64,Vector{Float64}}}
    if length(alpha) == 1
        return alpha_mat = SMatrix{3,3,Float64}(alpha, 0.0, 0.0, 0.0, alpha, 0.0, 0.0, 0.0,
                                                alpha)
    elseif length(alpha) == 3
        return alpha_mat = SMatrix{3,3,Float64}(alpha[1], 0.0, 0.0, 0.0, alpha[2], 0.0, 0.0,
                                                0.0,
                                                alpha[3])
    elseif length(alpha) == 9
        @abort "Full heat expansion matrix is not implemented yet."
        return alpha_mat = SMatrix{3,3,Float64}(0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)
    end
end

"""
    init_model(nodes, p, thermal, block)

Inits the thermal model. This template has to be copied, the file renamed and edited by the user to create a new thermal. Additional files can be called from here using include and `import .any_module` or `using .any_module`.
# Arguments
- `nodes::AbstractVector{Int64}`: List of block nodes.
- `p`: The model parameters.
- `thermal::WithBase`: The typed thermal model of the block.
- `block::Int64`: The current block.

"""
function init_model(nodes::AbstractVector{Int64}, p::ThermalExpansionParams, thermal,
                    block::Int64)
    if p.reference_temperature === nothing
        @warn "No reference temperature defined. Assuming 0"
    end
    if p.solidification_temperature !== nothing
        dof = Data_Manager.get_dof()
        Data_Manager.create_constant_node_tensor_field(STRESS_FREE_STRAIN, Float64, dof)
        # NaN: no mechanical state yet, the first static step sets the node stress-free
        Data_Manager.create_constant_node_scalar_field(MECHANICAL_TEMPERATURE,
                                                       Float64) .= NaN
        # reference of the zero energy control force, set with ε* (Static_Thermomechanics)
        Data_Manager.create_constant_bond_vector_state("Zero Energy Reference", Float64,
                                                       dof)
    end
end

"""
    compute_model(nodes, p, thermal, block, time, dt)

Calculates the thermal expansion of the material.

# Arguments
- `nodes::AbstractVector{Int64}`: List of block nodes.
- `p::ThermalExpansionParams`: The model parameters.
- `thermal::WithBase`: The typed thermal model of the block.
- `block::Int64`: The current block.
- `time::Float64`: The current time.
- `dt::Float64`: The current time step.
Example:
```julia
```
"""
function compute_model(nodes::AbstractVector{Int64}, p::ThermalExpansionParams, thermal,
                       block::Int64, time::Float64, dt::Float64)
    temperature_NP1::NodeScalarField{Float64} = Data_Manager.get_field("Temperature",
                                                                       "NP1")
    alpha::Union{Float64,
                 Vector{Float64}} = p.thermal_expansion_coefficient
    ref_temp::Float64 = something(p.reference_temperature, 0.0)
    undeformed_bond_length::BondScalarState{Float64} = Data_Manager.get_field("Bond Length")
    deformed_bond_length::BondScalarState{Float64} = Data_Manager.get_field("Deformed Bond Length",
                                                                            "NP1")

    # the dof as a compile time constant: the bond vectors and the expansion matrix are
    # typed by it, so the kernel is called statically
    @timeit "apply_thermal_expansion!" thermal_expansion!(nodes, temperature_NP1, ref_temp,
                                                          alpha, deformed_bond_length,
                                                          undeformed_bond_length)

    if Data_Manager.has_key("Deformation Gradient")
        #TODO all forces computed are from the original configuration
        p_gradient = Deformation_Gradient.DeformationGradientParams()
        @timeit "Deformation_Gradient" Deformation_Gradient.compute_model(nodes, p_gradient,
                                                                          nothing, block,
                                                                          time, dt)
    end
end

# function barrier: called with the concrete type of `alpha`, the closure captures only
# the typed arguments
function thermal_expansion!(nodes::AbstractVector{Int64},
                            temperature_NP1::NodeScalarField{Float64}, ref_temp::Float64,
                            alpha::Union{Float64,Vector{Float64}},
                            deformed_bond_length::BondScalarState{Float64},
                            undeformed_bond_length::BondScalarState{Float64})
    with_dof(D -> thermal_expansion!(nodes, temperature_NP1, ref_temp, alpha,
                                     deformed_bond_length, undeformed_bond_length, D))
end
function thermal_expansion!(nodes::AbstractVector{Int64},
                            temperature_NP1::NodeScalarField{Float64}, ref_temp::Float64,
                            alpha::Union{Float64,Vector{Float64}},
                            deformed_bond_length::BondScalarState{Float64},
                            undeformed_bond_length::BondScalarState{Float64},
                            ::Val{D}) where {D}
    apply_thermal_expansion!(Data_Manager.get_field("Deformed Bond Geometry",
                                                    "NP1")::BondVectorState{Float64,D},
                             deformed_bond_length, nodes, temperature_NP1, ref_temp,
                             thermal_expansion_matrix(alpha, Val(D)),
                             Data_Manager.get_field("Bond Geometry")::BondVectorState{Float64,
                                                                                      D},
                             undeformed_bond_length, D,
                             Data_Manager.has_key(STRESS_FREE_STRAIN) ?
                             Data_Manager.get_field(STRESS_FREE_STRAIN) : nothing)
    return nothing
end

"""
    apply_thermal_expansion!(deformed_bond, deformed_bond_length, nodes,
                            temperature_NP1, ref_temp, alpha_mat,
                            undeformed_bond, undeformed_bond_length, dof)

Apply thermal expansion corrections to deformed bonds and bond lengths.

# Arguments
- `deformed_bond`: Array of deformed bond vectors (modified in-place)
- `deformed_bond_length`: Array of deformed bond lengths (modified in-place)
- `nodes`: Node indices to process
- `temperature_NP1`: Current temperature field
- `ref_temp`: Reference temperature
- `alpha_mat`: Thermal expansion coefficient matrix
- `undeformed_bond`: Array of undeformed bond vectors
- `undeformed_bond_length`: Array of undeformed bond lengths
- `dof`: Degrees of freedom
"""
function apply_thermal_expansion!(deformed_bond::BondVectorState{Float64,D},
                                  deformed_bond_length::BondScalarState{Float64},
                                  nodes::AbstractVector{Int64},
                                  temperature_NP1::NodeScalarField{Float64},
                                  ref_temp::Float64,
                                  alpha_mat::AbstractMatrix{Float64},
                                  undeformed_bond::BondVectorState{Float64},
                                  undeformed_bond_length::BondScalarState{Float64},
                                  dof::Int64,
                                  eps_star::Union{Nothing,NodeTensorField{Float64}} = nothing) where {D}
    # Precompute average thermal expansion coefficient
    avg_alpha = sum(alpha_mat) / dof

    for iID in nodes
        temp_diff::Float64 = temperature_NP1[iID] - ref_temp

        if eps_star === nothing
            # Skip if no temperature difference
            iszero(temp_diff) && continue
            @inbounds @fastmath @views for jID in eachindex(undeformed_bond[iID])
                xi = undeformed_bond[iID][jID]
                deformed_bond[iID][jID] -= SVector(ntuple(j -> temp_diff *
                                                               alpha_mat[j, j] *
                                                               xi[j], Val(D)))
            end
            deformed_bond_length[iID] .-= avg_alpha * temp_diff .*
                                          undeformed_bond_length[iID]
        else
            # eigenstrain ε_th + ε*; the length follows the vector (ε* has shear terms)
            eigen = SMatrix{D,D}(alpha_mat) * temp_diff +
                    SMatrix{D,D}(view(eps_star, iID, 1:D, 1:D))
            @inbounds for jID in eachindex(undeformed_bond[iID])
                deformed_bond[iID][jID] -= eigen * undeformed_bond[iID][jID]
                deformed_bond_length[iID][jID] = norm(deformed_bond[iID][jID])
            end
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
    #download_from_cores = false
    #upload_to_cores = true
    #Data_Manager.set_local_synch(model, "Bond Forces", download_from_cores, upload_to_cores)
end

end # Module end
