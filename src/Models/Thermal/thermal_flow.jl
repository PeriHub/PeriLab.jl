# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

module Thermal_Flow
using LinearAlgebra
using StaticArrays
using TimerOutputs: @timeit
using .....Data_Manager
using .....PeriLabExceptions: @abort
using .....Helpers: node_tensor, MINBATCH, SHAPE_TENSOR_RTOL
using Polyester: @batch
export compute_model
export init_model
export fields_for_local_synchronization

using ......ParameterSpec: @params, register_thermal

@enum ThermalFlowType BondBased Correspondence

@params "Heat conduction between nodes" struct ThermalFlowParams
    "Formulation of the heat flow: per bond, or from the temperature gradient as in correspondence materials"
    type::ThermalFlowType = opt("Type"; default = BondBased)
    "Stabilization of the correspondence heat flow against temperature patterns the nodal gradient does not see (e.g. a checkerboard, which otherwise grows): \"Global\" adds a bond-based flow driven by the part of the bond temperature difference the gradient does not explain, zero for linear fields (as Zero Energy Control: Global of correspondence materials)"
    zero_energy_control::Union{Nothing,String} = opt("Zero Energy Control";
                                                     default = nothing,
                                                     allowed = ["Global"],
                                                     when = Dict("Type" =>
                                                                     ["Correspondence"]))
end

__init__() = register_thermal("Thermal Flow", ThermalFlowParams)

"The correspondence flow needs the shape tensor (enabled automatically, see `Pre_Calculation.check_dependencies`)."
function required_pre_calculations(p::ThermalFlowParams)
    p.type == Correspondence ?
    ["Shape Tensor"] : String[]
end

"""
    init_model(nodes, p, thermal, block)

Inits the thermal model. This template has to be copied, the file renamed and edited by the user to create a new thermal. Additional files can be called from here using include and `import .any_module` or `using .any_module`.

# Arguments
- `nodes::AbstractVector{Int64}`: List of block nodes.
- `p::ThermalFlowParams`: The model parameters.
- `thermal::WithBase`: The typed thermal model of the block (`thermal.base`: Thermal Conductivity).
- `block::Int64`: The current block.

"""
function init_model(nodes::AbstractVector{Int64}, p::ThermalFlowParams, thermal,
                    block::Int64)
    if thermal.base.thermal_conductivity === nothing
        @abort "Thermal Conductivity not defined."
    end
    p.type == BondBased || return nothing
    dof = Data_Manager.get_dof()
    s = mesh_scaling(dof)
    if any(!=(s[1]), s)
        @abort "Block $block: Thermal Flow \"Bond based\" does not support an anisotropic Horizon Mesh Scaling ($s): its scalar kernel assumes a spherical neighborhood, the conductivity across the short axis is wrong by orders of magnitude. Use Type: Correspondence with Zero Energy Control: Global."
    end
    weight = Data_Manager.create_constant_bond_scalar_state("Thermal Bond Weight", Float64)
    # an isotropic scaling s shrinks the neighborhood to the physical horizon delta / s
    init_bond_weights!(weight, nodes, dof, Data_Manager.get_nlist(),
                       first(thermal.base.thermal_conductivity),
                       Data_Manager.get_field("Bond Length"),
                       Data_Manager.get_field("Horizon") ./ s[1],
                       Data_Manager.get_field("Volume"))
end

"The Horizon Mesh Scaling of the `dof` directions (ones if none is set)."
function mesh_scaling(dof::Int64)
    s = Data_Manager.get_horizon_mesh_scaling()
    return isempty(s) ? ones(dof) : s[1:dof]
end

"The conductivity `lambda` (scalar or per direction) as a diagonal `dof` x `dof` matrix."
function conductivity_matrix(lambda, dof::Int64)
    return SMatrix{dof,dof,Float64}(Diagonal(length(lambda) == 1 ?
                                             fill(first(lambda), dof) :
                                             collect(lambda[1:dof])))
end

"""
    init_bond_weights!(weight, nodes, dof, nlist, lambda, undeformed_bond_length, horizon, volume)

Constant part of the bond-based heat flow: `lambda kernel V_j / |xi|` with the kernel
`6 / (pi delta^(dof+1))` [OterkusS2014b](@cite).
"""
function init_bond_weights!(weight, nodes::AbstractVector{Int64}, dof::Int64, nlist,
                            lambda::Float64, undeformed_bond_length, horizon, volume)
    for iID in nodes
        kernel = 6.0 / (pi * horizon[iID]^(dof + 1))
        for (jID, neighborID) in enumerate(nlist[iID])
            weight[iID][jID] = lambda * kernel * volume[neighborID] /
                               undeformed_bond_length[iID][jID]
        end
    end
end

"""
    compute_model(nodes, p, thermal, block, time, dt)

Calculates the thermal behavior of the material. This template has to be copied, the file renamed and edited by the user to create a new flow. Additional files can be called from here using include and `import .any_module` or `using .any_module`.

# Arguments
- `nodes::AbstractVector{Int64}`: List of block nodes.
- `p::ThermalFlowParams`: The model parameters.
- `thermal::WithBase`: The typed thermal model of the block (`thermal.base`: Thermal Conductivity).
- `block::Int64`: Current block
- `time::Float64`: The current time.
- `dt::Float64`: The current time step.
Example:
```julia
```
"""
function compute_model(nodes::AbstractVector{Int64}, p::ThermalFlowParams, thermal,
                       block::Int64, time::Float64, dt::Float64)
    dof::Int64 = Data_Manager.get_dof()
    nlist::BondScalarState{Int64} = Data_Manager.get_nlist()
    bond_damage::BondScalarState{Float64} = Data_Manager.get_bond_damage("NP1")
    heat_flow::NodeScalarField{Float64} = Data_Manager.get_field("Heat Flow", "NP1")

    undeformed_bond::BondVectorField{Float64} = Data_Manager.get_field("Bond Geometry")
    volume::NodeScalarField{Float64} = Data_Manager.get_field("Volume")
    temperature::NodeScalarField{Float64} = Data_Manager.get_field("Temperature", "NP1")
    active = Data_Manager.get_field("Active")::Vector{Bool}

    lambda::Float64 = thermal.base.thermal_conductivity
    rotation::Bool = Data_Manager.get_element_rotation()
    rotation_tensor = nothing
    if rotation
        rotation_tensor = Data_Manager.get_field("Rotation Tensor")::Array{Float64,3}
    end
    if p.type == BondBased
        @timeit "heat_flow" compute_heat_flow_state_bond_based!(nodes, nlist,
                                                                Data_Manager.get_field("Thermal Bond Weight")::BondScalarState{Float64},
                                                                bond_damage, active,
                                                                temperature, heat_flow)
        return

    elseif p.type == Correspondence
        Kinv = Data_Manager.get_field("Inverse Shape Tensor")
        @timeit "heat_flow_correspondence" compute_heat_flow_state_correspondence!(nodes,
                                                                                   dof,
                                                                                   nlist,
                                                                                   conductivity_matrix(lambda,
                                                                                                       dof),
                                                                                   rotation_tensor,
                                                                                   bond_damage,
                                                                                   undeformed_bond,
                                                                                   Kinv,
                                                                                   Data_Manager.get_field("Shape Tensor"),
                                                                                   temperature,
                                                                                   volume,
                                                                                   heat_flow;
                                                                                   zero_energy = p.zero_energy_control ==
                                                                                                 "Global",
                                                                                   horizon = Data_Manager.get_field("Horizon"),
                                                                                   scaling = SVector{dof}(mesh_scaling(dof)))
    end
end

"""
[BrighentiR2021](@cite)
is a prototype with some errors
"""
function compute_heat_flow_state_correspondence!(nodes::AbstractVector{Int64},
                                                 dof::Int64,
                                                 nlist::BondScalarState{Int64},
                                                 lambda::AbstractMatrix{Float64},
                                                 rotation_tensor::Union{Nothing,
                                                                        Array{Float64,3}},
                                                 bond_damage::BondScalarState{Float64},
                                                 undeformed_bond::BondVectorState{Float64,
                                                                                  D},
                                                 Kinv::Array{Float64,3},
                                                 shape_tensor::Array{Float64,3},
                                                 temperature::NodeScalarField{Float64},
                                                 volume::NodeScalarField{Float64},
                                                 heat_flow::NodeScalarField{Float64};
                                                 zero_energy::Bool = false,
                                                 horizon = nothing,
                                                 scaling = ones(SVector{D,Float64})) where {D}
    conductivity = SMatrix{D,D,Float64,D * D}(lambda)
    @inbounds for iID in nodes
        neighbors = nlist[iID]
        bonds = undeformed_bond[iID]
        damage = bond_damage[iID]
        H = zero(SVector{D,Float64})
        for jID in eachindex(neighbors)
            neighborID = neighbors[jID]
            temp_state = (temperature[neighborID] - temperature[iID]) *
                         volume[neighborID] *
                         damage[jID]
            H += temp_state * bonds[jID]
        end
        K = gradient_operator(Kinv, shape_tensor, iID, Val(D))
        nablaT = K * H
        Λ = rotated_conductivity(conductivity, rotation_tensor, iID)
        q = Λ * nablaT
        # zero energy control (thermal analogue of Z = C : K⁻¹ of correspondence
        # materials): z (T_j - T_i - ∇T_i·ξ) per bond, zero for linear temperature fields
        z = zero_energy ? zero_energy_stiffness(Λ, K, horizon[iID], scaling) : 0.0
        for jID in eachindex(neighbors)
            neighborID = neighbors[jID]
            stab = z *
                   (temperature[neighborID] - temperature[iID] - dot(nablaT, bonds[jID]))
            # broken bonds (e.g. to nodes not printed yet) carry no heat
            # (stab enters like the bond-based flow: heat_flow_i -= w (T_j - T_i))
            flow = damage[jID] * (dot(K * bonds[jID], q) + stab)
            heat_flow[iID] -= flow * volume[neighborID]
            heat_flow[neighborID] += flow * volume[iID]
        end
    end
end

"""
    heat_flow_diagonal!(diag, nodes, p::ThermalFlowParams, thermal, block, time)

Adds the diagonal `∂Q_i/∂T_i` of the heat flow of the `nodes` to `diag` (the Jacobi
preconditioner of the implicit thermal step): `(K s)ᵀ Λ (K s) + z (W - (K s)·s)` of the own
flow with `s = Σ_j d_j V_j ξ_j`, `W = Σ_j d_j V_j`, and the part of each bond in the
flow of its neighbor.
"""
function heat_flow_diagonal!(diag::AbstractVector{Float64}, nodes::AbstractVector{Int64},
                             p::ThermalFlowParams, thermal, block::Int64, time::Float64)
    nlist = Data_Manager.get_nlist()
    bond_damage = Data_Manager.get_bond_damage("NP1")
    if p.type == BondBased
        weight = Data_Manager.get_field("Thermal Bond Weight")
        active = Data_Manager.get_field("Active")::Vector{Bool}
        for iID in nodes
            active[iID] || continue
            diag[iID] += sum(weight[iID] .* bond_damage[iID]; init = 0.0)
        end
        return nothing
    end
    dof = Data_Manager.get_dof()
    rotation_tensor = Data_Manager.get_element_rotation() ?
                      Data_Manager.get_field("Rotation Tensor")::Array{Float64,3} : nothing
    correspondence_diagonal!(diag, nodes, nlist,
                             SMatrix{dof,dof,Float64}(conductivity_matrix(thermal.base.thermal_conductivity,
                                                                          dof)),
                             rotation_tensor, bond_damage,
                             Data_Manager.get_field("Bond Geometry"),
                             Data_Manager.get_field("Inverse Shape Tensor"),
                             Data_Manager.get_field("Shape Tensor"),
                             Data_Manager.get_field("Volume"),
                             p.zero_energy_control == "Global",
                             Data_Manager.get_field("Horizon"),
                             SVector{dof}(mesh_scaling(dof)))
    return nothing
end

function correspondence_diagonal!(diag, nodes, nlist, conductivity::SMatrix{D,D,Float64},
                                  rotation_tensor, bond_damage,
                                  undeformed_bond::BondVectorState{Float64,D}, Kinv,
                                  shape_tensor, volume, zero_energy::Bool, horizon,
                                  scaling) where {D}
    @inbounds for iID in nodes
        neighbors = nlist[iID]
        bonds = undeformed_bond[iID]
        damage = bond_damage[iID]
        s = zero(SVector{D,Float64})
        W = 0.0
        for jID in eachindex(neighbors)
            w = damage[jID] * volume[neighbors[jID]]
            s += w * bonds[jID]
            W += w
        end
        K = gradient_operator(Kinv, shape_tensor, iID, Val(D))
        Λ = rotated_conductivity(conductivity, rotation_tensor, iID)
        z = zero_energy ? zero_energy_stiffness(Λ, K, horizon[iID], scaling) : 0.0
        g = K * s
        diag[iID] += dot(g, Λ * g) + z * (W - dot(g, s))
        for jID in eachindex(neighbors)
            neighborID = neighbors[jID]
            d = damage[jID]
            gj = K * bonds[jID]
            # ∂(flow of bond j)/∂T_neighbor, the flow enters heat_flow[neighbor] with V_i
            dflow = d * (d * volume[neighborID] * dot(gj, Λ * gj) +
                     z * (1 - d * volume[neighborID] * dot(gj, bonds[jID])))
            diag[neighborID] += dflow * volume[iID]
        end
    end
end

"""
    gradient_operator(Kinv, shape_tensor, iID, Val(D))

K⁻¹ of node `iID`, or the pseudo-inverse K⁺ where K⁻¹ is zero although bonds are intact:
the intact bonds of a flat neighbourhood (a single printed layer) or a line span only a
plane or a direction, and K⁺ gives the temperature gradient within it. Unlike the
correspondence forces (see `Helpers.invert`) the heat flow stays stable with it.
"""
function gradient_operator(Kinv, shape_tensor, iID::Int64, ::Val{D}) where {D}
    Ki = node_tensor(Kinv, iID, Val(D))
    iszero(Ki) || return Ki
    K = node_tensor(shape_tensor, iID, Val(D))
    iszero(K) && return Ki
    return pinv(K; rtol = SHAPE_TENSOR_RTOL)
end

"""
    zero_energy_stiffness(Λ, K, δ, scaling)

`z = Λ : K⁻¹` of the thermal zero energy control, capped at the value of the full
neighborhood: near-singular shape tensors (thin parts, freshly printed nodes) would make
it arbitrarily stiff and break the critical time step.
"""
function zero_energy_stiffness(Λ, K, δ, scaling::SVector{D,Float64}) where {D}
    # Λ : K⁻¹ of the full neighborhood; its K⁻¹ is diagonal (see full_inverse_shape_tensor)
    k = D == 3 ? 15 / (4 * pi * δ^5) : 4 / (pi * δ^4)
    full = k * prod(scaling) * sum(Λ[d, d] * scaling[d]^2 for d in 1:D)
    return min(sum(Λ .* K), full)
end

"""
    full_inverse_shape_tensor(δ, s)

K⁻¹ of a full neighborhood, K = ∫ ξ⊗ξ dV. With the Horizon Mesh Scaling `s` it is the
ellipsoid (ellipse) of semi-axes δ / s_i: K⁻¹ = k(δ) ∏s diag(s²), with k(δ) = 15 / (4π δ⁵)
of the sphere (4 / (π δ⁴) of the circle).
"""
function full_inverse_shape_tensor(δ, s::SVector{D,Float64}) where {D}
    k = D == 3 ? 15 / (4 * pi * δ^5) : 4 / (pi * δ^4)
    return SMatrix{D,D,Float64}(Diagonal(k * prod(s) .* s .^ 2))
end

"""
    critical_time_step(nodes, p, thermal, block)

Stable time step of the explicit correspondence heat flow, a Gershgorin-type bound per node:
`dt < 2 ρ c_v / (2 g² + 2 z Σ_j V_j)` with `g = Σ_j V_j |K⁻¹ ξ_j|_Λ` and the zero energy
stiffness `z`; it uses the scaled neighborhood and the actual shape tensors (K⁺ of flat
neighbourhoods, see `gradient_operator`). A node without intact bonds (e.g. not printed yet
at the start of a print) is estimated with its full neighbourhood. `nothing` for
the bond-based flow (estimated by `Model_Factory.compute_thermodynamic_critical_time_step`).
"""
function critical_time_step(nodes::AbstractVector{Int64}, p::ThermalFlowParams, thermal,
                            block::Int64)
    p.type == Correspondence || return nothing
    dof = Data_Manager.get_dof()
    rotation_tensor = Data_Manager.get_element_rotation() ?
                      Data_Manager.get_field("Rotation Tensor") : nothing
    return correspondence_time_step(nodes, Data_Manager.get_nlist(),
                                    conductivity_matrix(thermal.base.thermal_conductivity,
                                                        dof), rotation_tensor,
                                    Data_Manager.get_bond_damage("NP1"),
                                    Data_Manager.get_field("Bond Geometry"),
                                    Data_Manager.get_field("Inverse Shape Tensor"),
                                    Data_Manager.get_field("Shape Tensor"),
                                    Data_Manager.get_field("Volume"),
                                    Data_Manager.get_field("Density"),
                                    Data_Manager.get_field("Specific Heat Capacity"),
                                    p.zero_energy_control == "Global",
                                    Data_Manager.get_field("Horizon"),
                                    SVector{dof}(mesh_scaling(dof)))
end

function correspondence_time_step(nodes, nlist, conductivity::SMatrix{D,D,Float64},
                                  rotation_tensor, bond_damage,
                                  undeformed_bond::BondVectorState{Float64,D}, Kinv,
                                  shape_tensor, volume, density, heat_capacity,
                                  zero_energy::Bool,
                                  horizon, scaling) where {D}
    dt = Inf
    for iID in nodes
        K = gradient_operator(Kinv, shape_tensor, iID, Val(D))
        # no intact bonds: the full neighbourhood it gets once printed
        full = iszero(K)
        full && (K = full_inverse_shape_tensor(horizon[iID], scaling))
        Λ = rotated_conductivity(conductivity, rotation_tensor, iID)
        g = 0.0
        vsum = 0.0
        for (jID, neighborID) in enumerate(nlist[iID])
            w = (full ? 1.0 : bond_damage[iID][jID]) * volume[neighborID]
            v = K * undeformed_bond[iID][jID]
            g += w * sqrt(max(dot(v, Λ * v), 0.0))
            vsum += w
        end
        z = zero_energy ? zero_energy_stiffness(Λ, K, horizon[iID], scaling) : 0.0
        bound = 2 * g^2 + 2 * z * vsum
        bound > 0 && (dt = min(dt, 2 * density[iID] * heat_capacity[iID] / bound))
    end
    return dt
end

# the conductivity in the global frame: R Λ Rᵀ (as rotate_second_order_tensor2x2/3x3)
rotated_conductivity(conductivity, ::Nothing, iID::Int64) = conductivity
function rotated_conductivity(conductivity::SMatrix{D,D,Float64},
                              rotation_tensor::Array{Float64,3}, iID::Int64) where {D}
    R = node_tensor(rotation_tensor, iID, Val(D))
    return R * conductivity * R'
end

"""
    compute_heat_flow_state_bond_based!(nodes, nlist, weight, bond_damage, active, temperature, heat_flow)

Bond-based heat flow [OterkusS2014b](@cite): `heat_flow_i -= sum_j weight_ij d_ij (T_j - T_i)`
with the bond damage `d_ij` and the constant bond weight of `init_bond_weights!`.
"""
function compute_heat_flow_state_bond_based!(nodes::AbstractVector{Int64},
                                             nlist::BondScalarState{Int64},
                                             weight::BondScalarState{Float64},
                                             bond_damage::BondScalarState{Float64},
                                             active::AbstractVector{Bool},
                                             temperature::AbstractVector{Float64},
                                             heat_flow::AbstractVector{Float64})
    @batch minbatch=MINBATCH for iID in nodes
        active[iID] || continue
        Ti = temperature[iID]
        flow = 0.0
        w = weight[iID]
        d = bond_damage[iID]
        @inbounds for (jID, neighborID) in enumerate(nlist[iID])
            flow += w[jID] * d[jID] * (temperature[neighborID] - Ti)
        end
        heat_flow[iID] -= flow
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
