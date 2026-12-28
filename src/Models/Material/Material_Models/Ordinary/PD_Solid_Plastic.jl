# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

module PD_Solid_Plastic

using TimerOutputs: @timeit

using ......Data_Manager
using ......ParameterSpec: @params, Dependent, register_material
using ......PeriLabExceptions: @abort
using ......Helpers: add_in_place!
using ......ParameterSpec: value
using ..Ordinary: calculate_symmetry_params, get_bond_forces!

export fe_support
export init_model
export compute_model
export fields_for_local_synchronization

@params "Elastic-plastic ordinary state-based material with von Mises yield criterion, see [J2 plasticity](@docs theory/theory_plastic/)" struct PDSolidPlasticParams
    "Von Mises stress at which the material yields ([yield stress](https://en.wikipedia.org/wiki/Yield_(engineering))); a number or a table over a node field"
    yield_stress::Dependent = req("Yield Stress"; min = 0, quantity = :stress)
end
__init__() = register_material("PD Solid Plastic", PDSolidPlasticParams)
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
  init_model(nodes::AbstractVector{Int64}, p, material, block::Int64)

Initializes the material model.

# Arguments
  - `nodes::AbstractVector{Int64}`: List of block nodes.
  - `p`: Model parameters; `material::BlockMaterial`: typed block material (`material.base`, `material.moduli`, `material.symmetry`).
"""
function init_model(nodes::AbstractVector{Int64}, p::PDSolidPlasticParams, material,
                    block::Int64)
    Data_Manager.create_constant_node_scalar_field("Yield Value", Float64)
    # zero without PD Solid Elastic: then there are no forces to limit
    Data_Manager.create_constant_node_scalar_field("Weighted Volume", Float64)
    # N and NP1: nodes with new damage and the iterations of the static solver evaluate a step more than once
    Data_Manager.create_bond_scalar_state("Deviatoric Plastic Extension State", Float64)
    Data_Manager.create_node_scalar_field("Lambda Plastic", Float64)
    # solver steps without material models must not lose the plastic state
    Data_Manager.set_np1_start("Deviatoric Plastic Extension State", :copy)
    Data_Manager.set_np1_start("Lambda Plastic", :copy)
    Data_Manager.create_constant_node_scalar_field("TD Norm", Float64)
    Data_Manager.create_constant_bond_scalar_state("Bond Forces Deviatoric", Float64)
    Data_Manager.create_constant_bond_scalar_state("Bond Forces Isotropic", Float64)
end

"""
    yield_value(yield_stress, weighted_volume, squared_influence, symmetry)

Half the squared norm of the deviatoric force state of a homogeneous shear at the von Mises stress
`yield_stress`. With t = alpha*omega*e/m (alpha = 15 G in 3D, 8 G in 2D) this is
5/2 (3D) or 4/3 (2D) * yield_stress^2 * sum(omega^2 xi^2 V)/m^2. For a full neighborhood with
omega = 1 it is 25/(8 pi delta^5) (3D, Mitchell 2011) and 8/(3 pi delta^4 t) (2D); written with the
weighted volume m it also holds for the thickness t, coarse neighborhoods, surfaces and damage.
"""
function yield_value(yield_stress::Float64, weighted_volume::Float64,
                     squared_influence::Float64, symmetry::String)
    factor = symmetry == "3D" ? 5 / 2 : 4 / 3
    return factor * yield_stress^2 * squared_influence / weighted_volume^2
end

"""
    fields_for_local_synchronization( model::String)

Returns a user developer defined local synchronization. This happens before each model.



# Arguments

"""
function fields_for_local_synchronization(model::String)
    #download_from_cores = false
    #upload_to_cores = true
    #Data_Manager.set_local_synch(model, "Bond Forces", download_from_cores, upload_to_cores)
end

"""
    compute_model(nodes, p, material, block, time, dt)

Calculates the force densities of the material. This template has to be copied, the file renamed and edited by the user to create a new material. Additional files can be called from here using include and `import .any_module` or `using .any_module`.

# Arguments
- `nodes::AbstractVector{Int64}`: List of block nodes.
- `p`: Model parameters; `material::BlockMaterial`: typed block material (`material.base`, `material.moduli`, `material.symmetry`).
- `time::Float64`: The current time.
- `dt::Float64`: The current time step.
Example:
```julia
```
"""
function compute_model(nodes::AbstractVector{Int64},
                       p::PDSolidPlasticParams,
                       material,
                       block::Int64,
                       time::Float64,
                       dt::Float64)
    volume = Data_Manager.get_field("Volume")::NodeScalarField{Float64}
    nlist = Data_Manager.get_nlist()::BondScalarState{Int64}
    symmetry::String = material.symmetry
    deformed_bond = Data_Manager.get_field("Deformed Bond Geometry", "NP1")
    deformed_bond_length = Data_Manager.get_field("Deformed Bond Length", "NP1")
    bond_length = Data_Manager.get_field("Bond Length")::BondScalarState{Float64}
    omega = Data_Manager.get_field("Influence Function")::BondScalarState{Float64}
    bond_damage = Data_Manager.get_bond_damage("NP1")::BondScalarState{Float64}
    bond_force = Data_Manager.get_field("Bond Forces")
    temp = Data_Manager.get_field("Temporary Bond Field")
    deviatoric = Data_Manager.get_field("Bond Forces Deviatoric")::BondScalarState{Float64}
    isotropic = Data_Manager.get_field("Bond Forces Isotropic")::BondScalarState{Float64}
    plasticN = Data_Manager.get_field("Deviatoric Plastic Extension State",
                                      "N")::BondScalarState{Float64}
    plasticNP1 = Data_Manager.get_field("Deviatoric Plastic Extension State",
                                        "NP1")::BondScalarState{Float64}
    yield = Data_Manager.get_field("Yield Value")::NodeScalarField{Float64}
    td_norm = Data_Manager.get_field("TD Norm")::NodeScalarField{Float64}
    lambdaN = Data_Manager.get_field("Lambda Plastic", "N")::NodeScalarField{Float64}
    lambdaNP1 = Data_Manager.get_field("Lambda Plastic", "NP1")::NodeScalarField{Float64}
    weighted_volume = Data_Manager.get_field("Weighted Volume")::NodeScalarField{Float64}

    @timeit "plastic" for iID in nodes
        lambdaNP1[iID] = lambdaN[iID]
        plasticNP1[iID] .= plasticN[iID]
        m = weighted_volume[iID]
        m == 0 && continue
        alpha = first(calculate_symmetry_params(symmetry,
                                                node_value(material.moduli.shear_modulus,
                                                           iID),
                                                node_value(material.moduli.bulk_modulus,
                                                           iID))) / m
        squared_influence = 0.0
        @inbounds for jID in eachindex(nlist[iID])
            squared_influence += (omega[iID][jID] * bond_damage[iID][jID] *
                                  bond_length[iID][jID])^2 * volume[nlist[iID][jID]]
        end
        yield[iID] = yield_value(value(p.yield_stress, iID), m, squared_influence, symmetry)
        td_norm[iID],
        delta_lambda = plastic!(deviatoric[iID], plasticNP1[iID], omega[iID],
                                bond_damage[iID], volume, nlist[iID], alpha, yield[iID])
        lambdaNP1[iID] += delta_lambda
    end
    add_in_place!(temp, deviatoric, isotropic, nodes)
    @timeit "get_bond_forces" get_bond_forces!(nodes,
                                               temp,
                                               deformed_bond,
                                               deformed_bond_length,
                                               bond_force,
                                               temp)
end
@inline node_value(x::Float64, ::Int64) = x
@inline node_value(x::AbstractVector{Float64}, iID::Int64) = x[iID]

"""
    plastic!(force, plastic, omega, damage, volume, neighbors, alpha, yield)

Return mapping of one node. `force` holds the deviatoric force state of the total deviatoric
extension; the part of the plastic extension `plastic` (step N) is removed from it (also below
the yield value, i.e. during unloading) and the rest is scaled back to the yield value.

# Arguments
- `force`: deviatoric bond forces, updated
- `plastic`: deviatoric plastic extension, updated
- `omega`, `damage`: influence function and bond damage of the bonds
- `volume`, `neighbors`: volumes of all nodes, neighbors of the node
- `alpha::Float64`: stiffness of the deviatoric force state, including 1/weighted volume
- `yield::Float64`: yield value
# Returns
- norm of the trial force state and increment of the plastic multiplier
"""
function plastic!(force, plastic, omega, damage, volume, neighbors, alpha::Float64,
                  yield::Float64)
    norm2 = 0.0
    @inbounds for jID in eachindex(neighbors)
        force[jID] -= alpha * omega[jID] * damage[jID] * plastic[jID]
        norm2 += force[jID]^2 * volume[neighbors[jID]]
    end
    norm2 / 2 <= yield && return sqrt(norm2), 0.0
    scale = sqrt(2 * yield / norm2)
    delta_lambda = (1 / scale - 1) / alpha
    @inbounds for jID in eachindex(neighbors)
        force[jID] *= scale
        plastic[jID] += force[jID] * delta_lambda
    end
    return sqrt(norm2), delta_lambda
end

end
