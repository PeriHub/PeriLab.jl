# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

module Material_template

using ......Data_Manager
using ......ParameterSpec: @params, register_material
# Declare your parameters with @params (see MaterialTemplateParams) and register them in __init__ (see below).
export fe_support
export init_model
export compute_model
export init_model
export fields_for_local_synchronization

"""
    MaterialTemplateParams

Declare the YAML keys your material needs beyond the shared material keys
(Symmetry, Young's Modulus, … are already available). Example:

    "What the value controls, shown as tooltip and in the input reference"
    my_parameter::Float64 = req("My Parameter"; min = 0)

Describe the model itself with a string after `@params`:
`@params "Physics the model represents" struct ...`.
"""
@params "Template of a material model; copy it to add a new material model" struct MaterialTemplateParams
end
# Register under the name the input deck uses by uncommenting:
# __init__() = register_material("Material Template", MaterialTemplateParams)
# The template itself stays unregistered so that a copy never collides with it.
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

# Orthotropic or anisotropic constants (stiffness matrix) are rejected for models other than
# correspondence unless the module evaluates them itself and says so by
# uses_stiffness_matrix() = true

"""
  init_model(nodes::AbstractVector{Int64}, p, material, block::Int64)

Initializes the material model.

# Arguments
  - `nodes::AbstractVector{Int64}`: List of block nodes.
  - `p`: Model parameters; `material::BlockMaterial`: typed block material (`material.base`, `material.moduli`, `material.symmetry`).
  - `block::Int64`: The block.
"""
function init_model(nodes::AbstractVector{Int64},
                    p::MaterialTemplateParams,
                    material,
                    block::Int64)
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
                       p::MaterialTemplateParams,
                       material,
                       block::Int64,
                       time::Float64,
                       dt::Float64)
    @info "Register your model name with register_material in __init__()."
    @info "You can call your routine within the yaml file."
    @info "Fill the compute_model() and init_model() function."
    @info "The Data_Manager, p and material hold all you need to solve your problem on material level."
    @info "Add own files and refer to them. If a module does not exist. Add it to the project or contact the developer."
end

end
