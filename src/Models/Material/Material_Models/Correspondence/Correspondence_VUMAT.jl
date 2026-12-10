# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

module Correspondence_VUMAT
using StaticArrays

using ......Data_Manager
using .......ParameterSpec: @params, register_material
import .......ParameterSpec: key_patterns
using ......PeriLabExceptions: @abort
import ..Correspondence_Law: law_fields, point_stress, has_point_law, threaded_law,
                             has_law_tangent
using ..Abaqus_Support
using ......Helpers: node_tensor
using ......Helpers: voigt_to_matrix, matrix_to_voigt, matrix_to_engineering_voigt,
                     matrix_to_vector, vector_to_matrix
export fe_support
export init_model
export fields_for_local_synchronization

@params "Correspondence material defined by an Abaqus VUMAT subroutine; its properties are given as Property_1 … Property_N" struct CorrespondenceVUMATParams
    "VUMAT library, relative to the input deck"
    file::String = req("File")
    "Number of Property_N values passed to the VUMAT"
    number_of_properties::Int64 = req("Number of Properties"; min = 1)
    "Size of the state variable field passed to the VUMAT"
    number_of_state_variables::Union{Nothing,Int64} = opt("Number of State Variables";
                                                          default = nothing, min = 0)
    "Material name passed to the VUMAT (at most 80 characters)"
    vumat_material_name::Union{Nothing,String} = opt("VUMAT Material Name";
                                                     default = nothing)
end
key_patterns(::Type{CorrespondenceVUMATParams}) = [r"^Property_\d+$" => Float64]
__init__() = register_material("Correspondence VUMAT", CorrespondenceVUMATParams)

global vumat_file_path = ""

# export compute_model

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

# fields of a VUMAT material (shared by the dict and the typed init)
function _init_vumat_fields!()
    dof = Data_Manager.get_dof()
    ndi = dof
    nshr = 2 * dof - 3
    ntens = ndi + nshr
    Data_Manager.create_node_scalar_field("Internal energy", Float64)
    Data_Manager.create_node_scalar_field("Dissipated inelastic energy", Float64)
    Data_Manager.create_node_vector_field("Stretch", Float64, ntens)
    Data_Manager.create_node_vector_field("defGrad", Float64, ndi + 2 * nshr)
    Data_Manager.create_node_scalar_field("Temperature", Float64)
end

"""
    init_model(nodes, p, material, block)

Initializes the model fields of `nodes`.

# Arguments
- `nodes::AbstractVector{Int64}`: The block nodes.
- `p`: The model parameters (the model's `@params` struct).
- `material::BlockMaterial`: The typed block material (base, moduli, symmetry).
"""
function init_model(nodes::AbstractVector{Int64}, p::CorrespondenceVUMATParams, material,
                    block::Int64)
    num_state_vars::Int64 = something(p.number_of_state_variables, 1)
    file = joinpath(pwd(), Data_Manager.get_directory(), p.file)
    global vumat_file_path = file
    if !isfile(file)
        @abort "File $file does not exist, please check name and directory."
        return
    end
    if num_state_vars == 1
        Data_Manager.create_constant_node_scalar_field("State Variables", Float64)
    else
        Data_Manager.create_constant_node_vector_field("State Variables", Float64,
                                                       num_state_vars)
    end
    properties = Data_Manager.create_constant_free_size_field("Properties", Float64,
                                                              (p.number_of_properties, 1))
    for iID in 1:p.number_of_properties
        if !haskey(material.extras, "Property_$iID")
            @warn "Property_$iID is missing. Make sure that all properties are defined."
            properties[iID] = 0.0
        else
            properties[iID] = material.extras["Property_$iID"]
        end
    end
    if p.vumat_material_name === nothing
        @warn "No VUMAT Material Name is defined. Please check if you use it as method to check different material in your VUMAT."
    elseif length(p.vumat_material_name) > 80
        @abort "Due to old Fortran standards only a name length of 80 is supported"
    end
    _init_vumat_fields!()
    register_subroutine!(p.file, file, :vumat_)
    register_material_name!(something(p.vumat_material_name, ""))
    ensure_buffers!(Data_Manager.get_dof(), num_state_vars)
end

############################################################################################
# law per point (block of one point, nblock = 1)

has_point_law(::Type{<:CorrespondenceVUMATParams}) = true
# a user subroutine need not be thread safe
threaded_law(::Type{<:CorrespondenceVUMATParams}) = false
# explicit subroutine: no tangent
has_law_tangent(::Type{<:CorrespondenceVUMATParams}) = false

"Buffers of one VUMAT call for one point (Abaqus names in the comments)."
struct VUMATBuffers
    coordinates::Vector{Float64}             # coordMp(nblock, *), zero
    character_length::Vector{Float64}        # charLength(nblock), zero
    strain_increment::Vector{Float64}        # strainInc(nblock, ndir+nshr)
    relative_spin_increment::Vector{Float64} # relSpinInc(nblock, nshr), zero
    stretch_old::Vector{Float64}             # stretchOld(nblock, ndir+nshr)
    stretch_new::Vector{Float64}             # stretchNew(nblock, ndir+nshr)
    deformation_gradient_old::Vector{Float64} # defgradOld(nblock, ndir+2 nshr)
    deformation_gradient_new::Vector{Float64} # defgradNew(nblock, ndir+2 nshr)
    field_old::Vector{Float64}               # fieldOld(nblock, nfieldv), zero
    field_new::Vector{Float64}               # fieldNew(nblock, nfieldv), zero
    stress_old::Vector{Float64}              # stressOld(nblock, ndir+nshr)
    stress_new::Vector{Float64}              # stressNew(nblock, ndir+nshr)
    state_old::Vector{Float64}               # stateOld(nblock, nstatev)
    state_new::Vector{Float64}               # stateNew(nblock, nstatev)
end

function VUMATBuffers(dof::Int64, state_variables::Int64)
    ntens = 3 * dof - 3
    nshr = 2 * dof - 3
    return VUMATBuffers(zeros(dof), zeros(1), zeros(ntens), zeros(nshr), zeros(ntens),
                        zeros(ntens), zeros(dof + 2 * nshr), zeros(dof + 2 * nshr),
                        zeros(1), zeros(1), zeros(ntens), zeros(ntens),
                        zeros(state_variables), zeros(state_variables))
end

# one set for all VUMAT blocks: the points are computed serially
const BUFFERS = Ref(VUMATBuffers(2, 1))

"Buffers large enough for `state_variables` values (all VUMAT blocks)."
function ensure_buffers!(dof::Int64, state_variables::Int64)
    BUFFERS[] = VUMATBuffers(dof, max(state_variables, length(BUFFERS[].state_old)))
    return nothing
end

"""
    law_fields(p::CorrespondenceVUMATParams, material, time, dt)

Subroutine, material name, properties, state and energy fields and the buffers of the
VUMAT calls.
"""
function law_fields(p::CorrespondenceVUMATParams, material, time::Float64, dt::Float64)
    return (subroutine = subroutine(p.file, :vumat_),
            material_name = material_name(something(p.vumat_material_name, "")),
            number_of_state_variables = something(p.number_of_state_variables, 1),
            number_of_properties = p.number_of_properties,
            time = time,
            dt = dt,
            first_iteration = Data_Manager.get_iteration() == 1,
            properties = Data_Manager.get_field("Properties")::Matrix{Float64},
            density = Data_Manager.get_field("Density")::Vector{Float64},
            state_variables = NodeValues(Data_Manager.get_field("State Variables")),
            temperature_old = Data_Manager.get_field("Temperature", "N")::Vector{Float64},
            temperature_new = Data_Manager.get_field("Temperature", "NP1")::Vector{Float64},
            stretch_old = Data_Manager.get_field("Stretch", "N")::Matrix{Float64},
            stretch_new = Data_Manager.get_field("Stretch", "NP1")::Matrix{Float64},
            deformation_gradient_old = Data_Manager.get_field("defGrad",
                                                              "N")::Matrix{Float64},
            deformation_gradient_new = Data_Manager.get_field("defGrad",
                                                              "NP1")::Matrix{Float64},
            deformation_gradient = Data_Manager.get_field("Deformation Gradient")::Array{Float64,
                                                                                         3},
            internal_energy_old = Data_Manager.get_field("Internal energy",
                                                         "N")::Vector{Float64},
            internal_energy_new = Data_Manager.get_field("Internal energy",
                                                         "NP1")::Vector{Float64},
            inelastic_energy_old = Data_Manager.get_field("Dissipated inelastic energy",
                                                          "N")::Vector{Float64},
            inelastic_energy_new = Data_Manager.get_field("Dissipated inelastic energy",
                                                          "NP1")::Vector{Float64},
            buffers = BUFFERS[])
end

"""
    point_stress(p::CorrespondenceVUMATParams, fields, i, strain_increment, stress_N, stress)

Stress of step N+1 of point `i` from the VUMAT (one point per call). Stores the
deformation gradient ("defGrad", N+1), the stretch, the state variables and the energies
of step N+1. In the first iteration the old deformation gradient is the new one.
"""
function point_stress(p::CorrespondenceVUMATParams, fields, i::Int64,
                      strain_increment::SMatrix{D,D,Float64},
                      stress_N::SMatrix{D,D,Float64}, stress) where {D}
    buffers = fields.buffers
    fill_buffers!(buffers, fields, i, strain_increment, stress_N, Val(D))
    call_vumat!(buffers, fields, i, Val(D))
    store_values!(fields.stretch_new, buffers.stretch_new, i)
    store_node_values!(fields.state_variables, buffers.state_new, i)
    return voigt_tensor(buffers.stress_new, Val(D))
end

function fill_buffers!(buffers::VUMATBuffers, fields, i::Int64,
                       strain_increment::SMatrix{D,D,Float64},
                       stress_N::SMatrix{D,D,Float64}, ::Val{D}) where {D}
    copy_voigt!(buffers.strain_increment, strain_increment, 2.0)
    copy_voigt!(buffers.stress_old, stress_N, 1.0)
    fill!(buffers.stress_new, 0.0)
    store_deformation_gradient!(fields.deformation_gradient_new,
                                node_tensor(fields.deformation_gradient, i, Val(D)), i)
    copy_values!(buffers.deformation_gradient_new, fields.deformation_gradient_new, i)
    copy_values!(buffers.deformation_gradient_old,
                 fields.first_iteration ? fields.deformation_gradient_new :
                 fields.deformation_gradient_old, i)
    copy_values!(buffers.stretch_old, fields.stretch_old, i)
    copy_values!(buffers.stretch_new, fields.stretch_new, i)
    copy_node_values!(buffers.state_old, fields.state_variables, i)
    copy_node_values!(buffers.state_new, fields.state_variables, i)
    return nothing
end

"Deformation gradient as VUMAT vector: 2D (11, 22, 33, 12, 21), 3D (11, 22, 33, 12, 23, 31, 21, 32, 13)."
function store_deformation_gradient!(field::Matrix{Float64}, F::SMatrix{2,2}, i::Int64)
    field[i, 1] = F[1, 1]
    field[i, 2] = F[2, 2]
    field[i, 3] = 0.0
    field[i, 4] = F[1, 2]
    field[i, 5] = F[2, 1]
    return nothing
end
function store_deformation_gradient!(field::Matrix{Float64}, F::SMatrix{3,3}, i::Int64)
    field[i, 1] = F[1, 1]
    field[i, 2] = F[2, 2]
    field[i, 3] = F[3, 3]
    field[i, 4] = F[1, 2]
    field[i, 5] = F[2, 3]
    field[i, 6] = F[3, 1]
    field[i, 7] = F[2, 1]
    field[i, 8] = F[3, 2]
    field[i, 9] = F[1, 3]
    return nothing
end

function call_vumat!(buffers::VUMATBuffers, fields, i::Int64, ::Val{D}) where {D}
    GC.@preserve fields begin
        call_vumat(fields.subroutine, 1, D, 2 * D - 3, fields.number_of_state_variables,
                   1, fields.number_of_properties, 1, 0.0, fields.time, fields.dt,
                   fields.material_name, buffers.coordinates, buffers.character_length,
                   fields.properties, pointer(fields.density, i), buffers.strain_increment,
                   buffers.relative_spin_increment, pointer(fields.temperature_old, i),
                   buffers.stretch_old, buffers.deformation_gradient_old, buffers.field_old,
                   buffers.stress_old, buffers.state_old,
                   pointer(fields.internal_energy_old, i),
                   pointer(fields.inelastic_energy_old, i),
                   pointer(fields.temperature_new, i), buffers.stretch_new,
                   buffers.deformation_gradient_new, buffers.field_new, buffers.stress_new,
                   buffers.state_new, pointer(fields.internal_energy_new, i),
                   pointer(fields.inelastic_energy_new, i))
    end
    return nothing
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
function compute_stresses_ba(nodes, nlist, dof::Int64, p::CorrespondenceVUMATParams,
                             material,
                             time::Float64, dt::Float64, strain_increment, stress_N,
                             stress_NP1)
    @abort "Correspondence VUMAT not yet implemented for bond associated."
end

"""
    call_vumat(vumat, nblock, ndir, nshr, nstatev, nfieldv, nprops, lanneal, stepTime, totalTime, dt, cmname, coordMp, ...)

Calls the VUMAT at the address `vumat` (Abaqus argument order): integers and times by
value, arrays as pointers.
"""
function call_vumat(vumat::Ptr{Cvoid}, nblock, ndir, nshr, nstatev, nfieldv, nprops,
                    lanneal, stepTime, totalTime, dt, cmname, coordMp, charLength, props,
                    density, strainInc, relSpinInc, tempOld, stretchOld, defgradOld,
                    fieldOld, stressOld, stateOld, enerInternOld, enerInelasOld, tempNew,
                    stretchNew, defgradNew, fieldNew, stressNew, stateNew, enerInternNew,
                    enerInelasNew)
    ccall(vumat,
          Cvoid,
          (Ref{Int64}, Ref{Int64}, Ref{Int64}, Ref{Int64}, Ref{Int64}, Ref{Int64},
           Ref{Int64}, Ref{Float64}, Ref{Float64}, Ref{Float64}, Cstring, Ptr{Float64},
           Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Ptr{Float64},
           Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Ptr{Float64},
           Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Ptr{Float64},
           Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Ptr{Float64}, Ptr{Float64},
           Ptr{Float64}),
          nblock, ndir, nshr, nstatev, nfieldv, nprops, lanneal, stepTime, totalTime, dt,
          cmname, coordMp, charLength, props, density, strainInc, relSpinInc, tempOld,
          stretchOld, defgradOld, fieldOld, stressOld, stateOld, enerInternOld,
          enerInelasOld, tempNew, stretchNew, defgradNew, fieldNew, stressNew, stateNew,
          enerInternNew, enerInelasNew)
    return nothing
end

"""

  function is taken from here
    https://discourse.julialang.org/t/how-to-create-a-cstring-from-a-string/98566
"""
function malloc_cstring(s::String)
    n = sizeof(s) + 1 # size in bytes + NUL terminator
    return GC.@preserve s @ccall memcpy(Libc.malloc(n)::Cstring,
                                        s::Cstring,
                                        n::Csize_t)::Cstring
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
