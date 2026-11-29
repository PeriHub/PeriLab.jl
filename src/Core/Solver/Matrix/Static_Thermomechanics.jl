# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

"""
Residual stresses of additive prints with the linear static matrix solver: every node
carries an eigenstrain `Stress-Free Strain` ε* (on top of the thermal strain ε_th), the
stress is σ = C(T) (ε(u) - ε_th - ε*). Above the `Solidification Temperature` the melt
relaxes its stress (Maxwell, WLF viscosity) if a `Melt Viscosity` is given.
"""
module Static_Thermomechanics
using StaticArrays
using LinearAlgebra
using ...Helpers: get_mapping
using ...Data_Manager
using ...PeriLabExceptions: @abort
using ...ParameterSpec: model_parts
using ..Model_Factory.Thermal.Thermal_Expansion: ThermalExpansionParams,
                                                 thermal_expansion_matrix
using ..Model_Factory.Material: refresh_youngs_modulus!
using ..Material_Basis: hooke_matrix
using ..Zero_Energy_Control

export STRESS_FREE_STRAIN, update_mechanical_state!, prepare_mechanical_step!,
       refresh_moduli!, wlf_viscosity, wlf_c2, maxwell_step

"Node tensor field of the eigenstrain ε* (the name is repeated in thermal_expansion.jl)."
const STRESS_FREE_STRAIN = "Stress-Free Strain"
"Node field: the temperature of the last mechanical state (repeated in thermal_expansion.jl)."
const MECHANICAL_TEMPERATURE = "Mechanical Temperature"
"Bond field: the reference r* of the zero energy control force (repeated in thermal_expansion.jl and Global_Zero_Energy_Control.jl)."
const ZERO_ENERGY_REFERENCE = "Zero Energy Reference"

"""
    wlf_viscosity(T, T_s, eta_s, C1, C2, eta_melt)

Viscosity of an amorphous polymer: ∞ (solid) up to `T_s` (Tg), above it the WLF equation
log₁₀(η/η_s) = -C1 (T - T_s) / (C2 + T - T_s), not below the melt viscosity `eta_melt`.
"""
function wlf_viscosity(T::Float64, T_s::Float64, eta_s::Float64, C1::Float64, C2::Float64,
                       eta_melt::Float64)
    T <= T_s && return T < T_s ? Inf : eta_s
    return max(eta_s * exp10(-C1 * (T - T_s) / (C2 + T - T_s)), eta_melt)
end

"""
    wlf_c2(T_s, eta_s, C1, T_melt, eta_melt)

WLF constant C2 for which the curve through (T_s, eta_s) passes through the melt point
(T_melt, eta_melt): C2 = (T_melt - T_s) (C1 / log₁₀(eta_s/eta_melt) - 1).
"""
function wlf_c2(T_s, eta_s, C1, T_melt, eta_melt)
    (T_melt - T_s) * (C1 / log10(eta_s / eta_melt) - 1)
end

"""
    maxwell_step(tau, dt) -> (a, g)

Exact step of a Maxwell element with the relaxation time `tau` at a constant strain rate:
σ_{n+1} = a σ_n + g G Δε with a = exp(-dt/τ), g = (1 - a) τ/dt (τ = ∞ or dt = 0:
elastic, 1, 1).
"""
function maxwell_step(tau::Float64, dt::Float64)
    (isinf(tau) || dt == 0) && return (1.0, 1.0)
    x = dt / tau
    return (exp(-x), -expm1(-x) / x)
end

"Inverse shape tensor of node `i` with the bonds weighted by `bond_damage`."
function bond_inverse_shape_tensor(i, nlist, bond_geometry, omega, bond_damage, volume,
                                   ::Val{D}) where {D}
    K = zero(SMatrix{D,D,Float64})
    for (k, j) in enumerate(nlist[i])
        K += (omega[i][k] * bond_damage[i][k] * volume[j]) * bond_geometry[i][k] *
             bond_geometry[i][k]'
    end
    return abs(det(K)) > 0 ? inv(K) : zero(K)
end

"Displacement gradient H of node `i` from the displacements `u` (node i at `ui`), inverse shape tensor `Ki`."
function displacement_gradient(i, ui::SVector{D}, u, nlist, bond_geometry, omega,
                               bond_damage, volume, Ki::SMatrix{D,D}) where {D}
    H = zero(SMatrix{D,D,Float64})
    for (k, j) in enumerate(nlist[i])
        du = SVector{D}(ntuple(d -> u[j, d], D)) - ui
        H += (omega[i][k] * bond_damage[i][k] * volume[j]) * du *
             (Ki * bond_geometry[i][k])'
    end
    return H
end

"Voigt vector of the symmetric tensor `t` (stress, no factor 2)."
function voigt_stress(t::SMatrix{D,D}, mapping, ::Val{N}) where {D,N}
    return SVector{N}(ntuple(m -> t[mapping[m, 1], mapping[m, 2]], N))
end

"Strain tensor of the Voigt vector `e` (engineering shear γ = 2ε)."
function strain_tensor(e::SVector{N}, mapping, ::Val{D}) where {N,D}
    t = zero(MMatrix{D,D,Float64})
    for m in 1:N
        a, b = mapping[m, 1], mapping[m, 2]
        t[a, b] = t[b, a] = a == b ? e[m] : e[m] / 2
    end
    return SMatrix(t)
end

"""
    update_mechanical_state!(eps_star, ref, nodes, u, nlist, bond_geometry, omega, bond_damage, bond_damage_N, volume, Kinv, stress_N, hooke, Z_old, Z_new, relax, temperature, temperature_mech, alpha_mat, T_ref, T_remelt)

Sets ε* and the zero energy reference r* (`ref`, `nothing` without zero energy control)
of `nodes` at the start of a static step and stores the temperature in
`temperature_mech`. The state of the last step: displacement `u` (ε(u) from the current
bonds), stress `stress_N`, temperature `temperature_mech` (NaN: no state yet), zero energy
stiffness `Z_old`, bonds `bond_damage_N` (the zero energy force of the last state is
evaluated with them: bonds printed since do not change it). The new step has the Hooke
matrices `hooke` (Voigt), the zero energy stiffness `Z_new` and the relaxation factors
`relax` (a, 1 = elastic). The stress and the zero energy force of the new step at the
displacement `u` then are

- just printed (NaN): zero, in the shape it was deposited in (its own displacement and
  the current one of its neighbours);
- `T_remelt` given and a solid node melts again (T ≥ T_remelt > T_mech): zero;
- else carried and relaxed: σ = a σ_n - C Δε_th, zero energy force a f_n.
"""
function update_mechanical_state!(eps_star::AbstractArray{Float64,3}, ref,
                                  nodes::AbstractVector{Int64},
                                  u::AbstractMatrix{Float64}, nlist, bond_geometry, omega,
                                  bond_damage, bond_damage_N,
                                  volume::AbstractVector{Float64},
                                  Kinv::AbstractArray{Float64,3},
                                  stress_N::AbstractArray{Float64,3},
                                  hooke::AbstractArray{Float64,3}, Z_old, Z_new,
                                  relax::AbstractVector{Float64},
                                  temperature::AbstractVector{Float64},
                                  temperature_mech::AbstractVector{Float64},
                                  alpha_mat::SMatrix{D,D,Float64}, T_ref::Float64,
                                  T_remelt::Union{Nothing,Float64}) where {D}
    mapping = get_mapping(D)
    nv = size(mapping, 1)
    uvec(j) = SVector{D}(ntuple(d -> u[j, d], D))
    for i in nodes
        T, T_mech = temperature[i], temperature_mech[i]
        temperature_mech[i] = T
        fresh = isnan(T_mech)
        ui = uvec(i)
        # a just printed node stays where the nozzle put it (its own displacement, zero
        # before its first solve) and is stress-free in that deposited shape, the gap or
        # overlap to the displaced neighbours included (extrapolating the neighbours'
        # deformation into the new layer feeds back layer by layer: unstable)
        H = displacement_gradient(i, ui, u, nlist, bond_geometry, omega, bond_damage,
                                  volume, SMatrix{D,D}(view(Kinv, i, 1:D, 1:D)))
        eps_u = (H + H') / 2
        reset = fresh || (T_remelt !== nothing && T >= T_remelt && T_mech < T_remelt)
        if reset
            eps_star[i, 1:D, 1:D] = eps_u - alpha_mat * (T - T_ref)
        else
            a = relax[i]
            s_N = SMatrix{D,D}(view(stress_N, i, 1:D, 1:D))
            sigma = a * s_N
            C = SMatrix{nv,nv}(view(hooke, i, 1:nv, 1:nv))
            e_el = strain_tensor(C \ voigt_stress(sigma, mapping, Val(nv)), mapping, Val(D))
            eps_star[i, 1:D, 1:D] = eps_u - alpha_mat * (T_mech - T_ref) - e_el
        end
        ref === nothing && continue
        # zero energy force -ω Z (r - r*), r = H ξ - (u_j - u_i): the force of the last
        # state a Z_old (r_old - r*_old), r_old with the bonds of the last state, is kept
        # (Z scales with the relaxed moduli like the stress); printed bonds start free
        if reset
            for (k, j) in enumerate(nlist[i])
                ref[i][k] = H * bond_geometry[i][k] - (uvec(j) - ui)
            end
            continue
        end
        Zn = SMatrix{D,D}(view(Z_new, i, 1:D, 1:D))
        # Z = 0 (singular shape tensor, e.g. a planar family: K⁻¹ = 0): no force to carry
        A = iszero(Zn) ? zero(SMatrix{D,D,Float64}) :
            a * (Zn \ SMatrix{D,D}(view(Z_old, i, 1:D, 1:D)))
        H_old = displacement_gradient(i, ui, u, nlist, bond_geometry, omega, bond_damage_N,
                                      volume,
                                      bond_inverse_shape_tensor(i, nlist, bond_geometry,
                                                                omega, bond_damage_N,
                                                                volume, Val(D)))
        for (k, j) in enumerate(nlist[i])
            du = uvec(j) - ui
            r = H * bond_geometry[i][k] - du
            ref[i][k] = bond_damage_N[i][k] > 0 ?
                        r - A * (H_old * bond_geometry[i][k] - du - ref[i][k]) : r
        end
    end
    return nothing
end

"""
    sync_rotated_hooke!(nodes)

Material rotation: the zero energy control evaluates its stiffness from a rotated copy of
the Hooke matrices ("Zero Energy Material Gradient"); it has to follow the Hooke matrices
of `nodes` when they change (moduli tables, viscous melt), or the forces and the
stiffness matrix disagree.
"""
function sync_rotated_hooke!(nodes::AbstractVector{Int64})
    Data_Manager.has_key("Zero Energy Material Gradient") || return nothing
    Zero_Energy_Control.Global_Zero_Energy_Control.rotate_voigt!(nodes,
                                                                 Data_Manager.get_dof(),
                                                                 Data_Manager.get_field("Material Gradient"),
                                                                 Data_Manager.get_field("Angles"),
                                                                 Data_Manager.get_field("Zero Energy Material Gradient"))
    return nothing
end

"The Hooke matrices the zero energy control uses: the rotated copy with material rotation."
function zero_energy_hooke()
    Data_Manager.has_key("Zero Energy Material Gradient") ?
    Data_Manager.get_field("Zero Energy Material Gradient") :
    Data_Manager.get_field("Material Gradient")
end

"The `Thermal Expansion` part of the thermal model of `block` (`nothing` if none)."
function expansion_part(block::Int64)
    thermal = Data_Manager.get_block_models(block).thermal
    thermal === nothing && return nothing
    for part in model_parts(thermal.model)
        part isa ThermalExpansionParams && return part
    end
    return nothing
end

"Viscosity of `p` (WLF through Tg and the melt point) at the temperature `T`."
function melt_viscosity(p, T::Float64)
    C2 = wlf_c2(p.solidification_temperature, p.viscosity_at_solidification, p.wlf_c1,
                p.melt_temperature, p.melt_viscosity)
    return wlf_viscosity(T, p.solidification_temperature, p.viscosity_at_solidification,
                         p.wlf_c1, C2, p.melt_viscosity)
end

"""
    viscous_moduli!(hooke, relax, material, nodes, temperature, p, dt, dof)

Viscous melt (Maxwell, the whole stress relaxes with τ = η/G): Hooke matrices g C of the
step and the relaxation factors `relax` of `nodes` from the WLF viscosity at the
`temperature` at the end of the mechanical step `dt` (it converges with the step; a time
average over the thermal sub-steps is exact for a prescribed strain rate only, not for
load driven flow such as sag). G is the last (shear) Voigt entry of C.
"""
function viscous_moduli!(hooke, relax, material, nodes, temperature, p, dt, dof)
    nv = dof == 2 ? 3 : 6
    for i in nodes
        C = SMatrix{nv,nv}(hooke_matrix(material, dof, i))
        a, g = maxwell_step(melt_viscosity(p, temperature[i]) / C[nv, nv], dt)
        hooke[i, :, :] = g * C
        relax[i] = a
    end
end

"""
    prepare_mechanical_step!(block_nodes, dt) -> Bool

Before the material evaluation of a thermal static step (mechanical step `dt`): for the
blocks with a `Solidification Temperature`, the viscous Hooke matrices (with a `Melt
Viscosity`), the zero energy stiffness of the new moduli and the update of ε* and the
zero energy reference; then the "N" strain and stress of the active nodes are set to
zero, so that the elastic update σ_N + C Δε of both evaluations of the step is the total
σ = C ε. Returns `true` if Hooke matrices changed (the stiffness matrix follows).
"""
function prepare_mechanical_step!(block_nodes::Dict{Int64,Vector{Int64}}, dt::Float64)
    Data_Manager.has_key("Cauchy StressNP1") || return false # state fields: name * "NP1"
    active = Data_Manager.get_field("Active")
    strain_N = Data_Manager.get_field("Strain", "N")
    stress_N = Data_Manager.get_field("Cauchy Stress", "N")
    dof = Data_Manager.get_dof()
    changed = false
    for (block, nodes) in pairs(block_nodes)
        act = filter(i -> active[i], nodes)
        p = expansion_part(block)
        if p !== nothing && p.solidification_temperature !== nothing
            T_NP1 = Data_Manager.get_field("Temperature", "NP1")
            hooke = Data_Manager.get_field("Material Gradient")
            relax = ones(Data_Manager.get_nnodes())
            if p.melt_viscosity !== nothing
                viscous_moduli!(hooke, relax, Data_Manager.get_block_models(block).material,
                                act, T_NP1, p, dt, dof)
                sync_rotated_hooke!(act)
                changed = true
            end
            Kinv = Data_Manager.get_field("Inverse Shape Tensor")
            ref, Z_old, Z_new = nothing, nothing, nothing
            if Data_Manager.has_key(ZERO_ENERGY_REFERENCE) &&
               Data_Manager.has_key("Zero Energy Stiffness")
                # Z of the last state is still in the field; Z of the new moduli
                Z_new = Data_Manager.get_field("Zero Energy Stiffness")
                Z_old = copy(Z_new)
                # the Hooke matrices the force evaluation of the control uses
                Zero_Energy_Control.create_zero_energy_mode_stiffness!(act, dof,
                                                                       zero_energy_hooke(),
                                                                       Kinv, Z_new)
                ref = Data_Manager.get_field(ZERO_ENERGY_REFERENCE)
            end
            update_mechanical_state!(Data_Manager.get_field(STRESS_FREE_STRAIN), ref, act,
                                     Data_Manager.get_field("Displacements", "N"),
                                     Data_Manager.get_nlist(),
                                     Data_Manager.get_field("Bond Geometry"),
                                     Data_Manager.get_field("Influence Function"),
                                     Data_Manager.get_bond_damage("NP1"),
                                     Data_Manager.get_bond_damage("N"),
                                     Data_Manager.get_field("Volume"), Kinv, stress_N,
                                     hooke, Z_old, Z_new, relax, T_NP1,
                                     Data_Manager.get_field(MECHANICAL_TEMPERATURE),
                                     thermal_expansion_matrix(p.thermal_expansion_coefficient,
                                                              Val(dof)),
                                     something(p.reference_temperature, 0.0),
                                     p.melt_viscosity === nothing ?
                                     p.solidification_temperature : nothing)
        end
        strain_N[act, :, :] .= 0
        stress_N[act, :, :] .= 0
    end
    return changed
end

"""
    refresh_moduli!(block_nodes)

Re-evaluates Young's modulus tables (e.g. over `Temperature`) for the active nodes of
every block and refills their Hooke matrices. Returns `true` if any block has such a
table: the stiffness matrix has to be assembled again.
"""
function refresh_moduli!(block_nodes::Dict{Int64,Vector{Int64}})
    Data_Manager.has_key("Material Gradient") || return false
    active = Data_Manager.get_field("Active")
    hooke = Data_Manager.get_field("Material Gradient")
    dof = Data_Manager.get_dof()
    refreshed = false
    for (block, nodes) in pairs(block_nodes)
        material = Data_Manager.get_block_models(block).material
        material === nothing && continue
        act = filter(i -> active[i], nodes)
        if refresh_youngs_modulus!(material, act, hooke, dof)
            sync_rotated_hooke!(act)
            refreshed = true
        end
    end
    return refreshed
end

end
