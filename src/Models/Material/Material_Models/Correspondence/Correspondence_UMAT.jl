# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

module Correspondence_UMAT
using StaticArrays

using ......Data_Manager
using .......ParameterSpec: @params, register_material
import .......ParameterSpec: key_patterns
using ......PeriLabExceptions: @abort
using ......Helpers: voigt_to_matrix, matrix_to_voigt, matrix_to_engineering_voigt
using .....Material_Basis: hooke_matrix
using ......Helpers: node_tensor
import ..Correspondence_Law: law_fields, point_stress, point_stress_tangent, has_point_law,
                             threaded_law
using ..Fourth_Order_Tensors: voigt_to_tensor4, node_voigt_matrix
using ..Abaqus_Support
using Base.Libc.Libdl: dlopen, dlsym
export fe_support
export init_model
export fields_for_local_synchronization

@params "Correspondence material defined by an Abaqus UMAT subroutine; its properties are given as Property_1 … Property_N" struct CorrespondenceUMATParams
    "UMAT library, relative to the input deck"
    file::String = req("File")
    "Number of Property_N values passed to the UMAT"
    number_of_properties::Int64 = req("Number of Properties"; min = 1)
    "Size of the state variable field passed to the UMAT"
    number_of_state_variables::Union{Nothing,Int64} = opt("Number of State Variables";
                                                          default = nothing, min = 0)
    "Node fields passed to the UMAT as predefined fields, separated by spaces"
    predefined_field_names::Union{Nothing,String} = opt("Predefined Field Names";
                                                        default = nothing)
    "Material name passed to the UMAT (at most 80 characters)"
    umat_material_name::Union{Nothing,String} = opt("UMAT Material Name"; default = nothing)
end
key_patterns(::Type{CorrespondenceUMATParams}) = [r"^Property_\d+$" => Float64]
__init__() = register_material("Correspondence UMAT", CorrespondenceUMATParams)

global umat_file_path = ""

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

# fields of a UMAT material (shared by the dict and the typed init)
function _init_umat_fields!(nodes::AbstractVector{Int64},
                            predefined_field_names::Union{Nothing,String})
    dof = Data_Manager.get_dof()
    sse = Data_Manager.create_constant_node_scalar_field("Specific Elastic Strain Energy",
                                                         Float64)
    spd = Data_Manager.create_constant_node_scalar_field("Specific Plastic Dissipation",
                                                         Float64)
    scd = Data_Manager.create_constant_node_scalar_field("Specific Creep Dissipation Energy",
                                                         Float64)
    rpl = Data_Manager.create_constant_node_scalar_field("Volumetric heat generation per unit time",
                                                         Float64)
    DDSDDT = Data_Manager.create_constant_node_vector_field("Variation of the stress increments with respect to the temperature",
                                                            Float64,
                                                            3 * dof - 3)
    DRPLDE = Data_Manager.create_constant_node_vector_field("Variation of RPL with respect to the strain increment",
                                                            Float64,
                                                            3 * dof - 3)
    DRPLDT = Data_Manager.create_constant_node_scalar_field("Variation of RPL with respect to the temperature",
                                                            Float64)
    DFGRD0 = Data_Manager.create_constant_node_tensor_field("DFGRD0", Float64, dof)

    DDSDDE::NodeTensorField{Float64} = Data_Manager.create_constant_node_tensor_field("Material Gradient",
                                                                                      Float64,
                                                                                      Int64((dof *
                                                                                             (dof +
                                                                                              1)) /
                                                                                            2))

    # is already initialized if thermal problems are adressed
    Data_Manager.create_node_scalar_field("Temperature", Float64)
    deltaT = Data_Manager.create_constant_node_scalar_field("Delta Temperature", Float64)
    if predefined_field_names !== nothing
        field_names = split(predefined_field_names, " ")
        n_fields = length(field_names)
        if n_fields == 1
            fields = Data_Manager.create_constant_node_scalar_field("Predefined Fields",
                                                                    Float64)
        else
            fields = Data_Manager.create_constant_node_vector_field("Predefined Fields",
                                                                    Float64,
                                                                    n_fields)
        end
        for (id, field_name) in enumerate(field_names)
            if !Data_Manager.has_key(String(field_name))
                @abort "Predefined field ''$field_name'' is not defined in the mesh file."
                return
            end
            # view or copy and than deleting the old one
            # TODO check if an existing field is a bool.
            fields[:, id] = Data_Manager.get_field(String(field_name))
        end
        if n_fields == 1
            fields = Data_Manager.create_constant_node_scalar_field("Predefined Fields Increment",
                                                                    Float64)
        else
            fields = Data_Manager.create_constant_node_vector_field("Predefined Fields Increment",
                                                                    Float64,
                                                                    n_fields)
        end
    end

    zStiff = Data_Manager.create_constant_node_tensor_field("Zero Energy Stiffness",
                                                            Float64,
                                                            dof)
end

"""
    init_model(nodes, p, material, block)

Initializes the model fields of `nodes`.

# Arguments
- `nodes::AbstractVector{Int64}`: The block nodes.
- `p`: The model parameters (the model's `@params` struct).
- `material::BlockMaterial`: The typed block material (base, moduli, symmetry).
"""
function init_model(nodes::AbstractVector{Int64}, p::CorrespondenceUMATParams, material,
                    block::Int64)
    num_state_vars::Int64 = something(p.number_of_state_variables, 1)
    file = joinpath(pwd(), Data_Manager.get_directory(), p.file)
    global umat_file_path = file
    if !isfile(file)
        @abort "File $file does not exist, please check name and directory."
        return 1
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
    if p.umat_material_name === nothing
        @warn "No UMAT Material Name is defined. Please check if you use it as method to check different material in your UMAT."
    elseif length(p.umat_material_name) > 80
        @abort "Due to old Fortran standards only a name length of 80 is supported"
    end
    _init_umat_fields!(nodes, p.predefined_field_names)
    register_subroutine!(p.file, file, :umat_)
    register_material_name!(something(p.umat_material_name, ""))
    ensure_buffers!(Data_Manager.get_dof(), num_state_vars,
                    predefined_field_count(p.predefined_field_names))
    scaled = _state_scaled(material)
    DDSDDE = Data_Manager.get_field("Material Gradient")
    dof = Data_Manager.get_dof()
    for iID in nodes
        @views DDSDDE[iID, :, :] = hooke_matrix(scaled, dof, iID)
    end
end

# moduli scaled by the state variable named by State Factor ID; scales the unscaled
# moduli of the node fields (elastic_moduli keeps them unscaled), so the factor is applied
# once, whether or not the State Variables existed when the block material was built
function _state_scaled(material)
    id = material.base.state_factor_id
    (id === nothing || material.moduli === nothing) && return material
    factor = Data_Manager.get_field("State Variables")[:, id]
    moduli = (bulk_modulus = Data_Manager.get_field("Bulk_Modulus") .* factor,
              youngs_modulus = Data_Manager.get_field("Young's_Modulus") .* factor,
              shear_modulus = Data_Manager.get_field("Shear_Modulus") .* factor,
              poissons_ratio = Data_Manager.get_field("Poisson's_Ratio"))
    return (base = material.base, moduli = moduli, hooke_symmetry = material.hooke_symmetry)
end

############################################################################################
# law per point

has_point_law(::Type{<:CorrespondenceUMATParams}) = true
# a user subroutine need not be thread safe
threaded_law(::Type{<:CorrespondenceUMATParams}) = false

"Buffers of one UMAT call (Abaqus names in the comments); filled per point."
struct UMATBuffers
    stress::Vector{Float64}                       # STRESS(NTENS)
    state_variables::Vector{Float64}              # STATEV(NSTATV)
    tangent::Matrix{Float64}                      # DDSDDE(NTENS, NTENS)
    stress_temperature_variation::Vector{Float64} # DDSDDT(NTENS)
    heat_strain_variation::Vector{Float64}        # DRPLDE(NTENS)
    strain::Vector{Float64}                       # STRAN(NTENS)
    strain_increment::Vector{Float64}             # DSTRAN(NTENS)
    time::Vector{Float64}                         # TIME(2)
    predefined::Vector{Float64}                   # PREDEF
    predefined_increment::Vector{Float64}         # DPRED
    coordinates::Vector{Float64}                  # COORDS(3)
    rotation::Matrix{Float64}                     # DROT(3, 3)
    initial_deformation_gradient::Matrix{Float64} # DFGRD0(3, 3)
    deformation_gradient::Matrix{Float64}         # DFGRD1(3, 3)
    step::Vector{Int64}                           # JSTEP(4)
end

function UMATBuffers(dof::Int64, state_variables::Int64, predefined::Int64)
    ntens = 3 * dof - 3
    return UMATBuffers(zeros(ntens), zeros(state_variables), zeros(ntens, ntens),
                       zeros(ntens), zeros(ntens), zeros(ntens), zeros(ntens), zeros(2),
                       zeros(predefined), zeros(predefined), zeros(3), zeros(3, 3),
                       zeros(3, 3), zeros(3, 3), zeros(Int64, 4))
end

# one set for all UMAT blocks: the points are computed serially
const BUFFERS = Ref(UMATBuffers(2, 1, 1))

"Buffers large enough for `state_variables` and `predefined` values (all UMAT blocks)."
function ensure_buffers!(dof::Int64, state_variables::Int64, predefined::Int64)
    current = BUFFERS[]
    BUFFERS[] = UMATBuffers(dof, max(state_variables, length(current.state_variables)),
                            max(predefined, length(current.predefined)))
    return nothing
end

predefined_field_count(::Nothing) = 1
predefined_field_count(names::String) = length(split(names, " "))

"""
    law_fields(p::CorrespondenceUMATParams, material, time, dt)

Subroutine, material name, properties, state and energy fields and the buffers of the
UMAT calls.
"""
function law_fields(p::CorrespondenceUMATParams, material, time::Float64, dt::Float64)
    return (subroutine = subroutine(p.file, :umat_),
            material_name = material_name(something(p.umat_material_name, "")),
            number_of_state_variables = something(p.number_of_state_variables, 1),
            number_of_properties = p.number_of_properties,
            time = time,
            dt = dt,
            iteration = Data_Manager.get_iteration(),
            properties = Data_Manager.get_field("Properties")::Matrix{Float64},
            state_variables = NodeValues(Data_Manager.get_field("State Variables")),
            tangent = Data_Manager.get_field("Material Gradient")::Array{Float64,3},
            elastic_energy = Data_Manager.get_field("Specific Elastic Strain Energy")::Vector{Float64},
            plastic_dissipation = Data_Manager.get_field("Specific Plastic Dissipation")::Vector{Float64},
            creep_dissipation = Data_Manager.get_field("Specific Creep Dissipation Energy")::Vector{Float64},
            heat_generation = Data_Manager.get_field("Volumetric heat generation per unit time")::Vector{Float64},
            stress_temperature_variation = Data_Manager.get_field("Variation of the stress increments with respect to the temperature")::Matrix{Float64},
            heat_strain_variation = Data_Manager.get_field("Variation of RPL with respect to the strain increment")::Matrix{Float64},
            heat_temperature_variation = Data_Manager.get_field("Variation of RPL with respect to the temperature")::Vector{Float64},
            strain_N = Data_Manager.get_field("Strain", "N")::Array{Float64,3},
            temperature = Data_Manager.get_field("Temperature", "N")::Vector{Float64},
            temperature_increment = Data_Manager.get_field("Delta Temperature")::Vector{Float64},
            predefined = NodeValues(Data_Manager.get_field_if_exists("Predefined Fields")),
            predefined_increment = NodeValues(Data_Manager.get_field_if_exists("Predefined Fields Increment")),
            coordinates = Data_Manager.get_field("Coordinates")::Matrix{Float64},
            rotation = NodeTensors(Data_Manager.get_field_if_exists("Rotation Tensor")),
            initial_deformation_gradient = Data_Manager.get_field("DFGRD0")::Array{Float64,
                                                                                   3},
            deformation_gradient = Data_Manager.get_field("Deformation Gradient")::Array{Float64,
                                                                                         3},
            buffers = BUFFERS[])
end

"""
    point_stress(p::CorrespondenceUMATParams, fields, i, strain_increment, stress_N, stress)

Stress of step N+1 of point `i` from the UMAT: STRESS starts at the stress of step N, the
state variables, energies and DDSDDE of the node are updated. STRAN is the strain of
step N in global axes.
"""
function point_stress(p::CorrespondenceUMATParams, fields, i::Int64,
                      strain_increment::SMatrix{D,D,Float64},
                      stress_N::SMatrix{D,D,Float64}, stress) where {D}
    buffers = fields.buffers
    fill_buffers!(buffers, fields, i, strain_increment, stress_N, Val(D))
    call_umat!(buffers, fields, i, Val(D))
    store_buffers!(fields, buffers, i)
    return voigt_tensor(buffers.stress, Val(D))
end

function fill_buffers!(buffers::UMATBuffers, fields, i::Int64,
                       strain_increment::SMatrix{D,D,Float64},
                       stress_N::SMatrix{D,D,Float64}, ::Val{D}) where {D}
    copy_voigt!(buffers.stress, stress_N, 1.0)
    copy_voigt!(buffers.strain, node_tensor(fields.strain_N, i, Val(D)), 2.0)
    copy_voigt!(buffers.strain_increment, strain_increment, 2.0)
    copy_node_values!(buffers.state_variables, fields.state_variables, i)
    @inbounds for n in axes(buffers.tangent, 2), m in axes(buffers.tangent, 1)
        buffers.tangent[m, n] = fields.tangent[i, m, n]
    end
    copy_values!(buffers.stress_temperature_variation,
                 fields.stress_temperature_variation, i)
    copy_values!(buffers.heat_strain_variation, fields.heat_strain_variation, i)
    buffers.time[1] = fields.time
    buffers.time[2] = fields.time + fields.dt
    copy_node_values!(buffers.predefined, fields.predefined, i)
    copy_node_values!(buffers.predefined_increment, fields.predefined_increment, i)
    copy_vector3!(buffers.coordinates, fields.coordinates, i)
    copy_tensor3!(buffers.rotation, fields.rotation, i, Val(D), 1.0)
    copy_tensor3!(buffers.initial_deformation_gradient,
                  fields.initial_deformation_gradient, i, Val(D), 1.0)
    copy_tensor3!(buffers.deformation_gradient, fields.deformation_gradient, i, Val(D),
                  1.0)
    buffers.step[1] = fields.iteration
    return nothing
end

function store_buffers!(fields, buffers::UMATBuffers, i::Int64)
    store_node_values!(fields.state_variables, buffers.state_variables, i)
    @inbounds for n in axes(buffers.tangent, 2), m in axes(buffers.tangent, 1)
        fields.tangent[i, m, n] = buffers.tangent[m, n]
    end
    store_values!(fields.stress_temperature_variation,
                  buffers.stress_temperature_variation, i)
    store_values!(fields.heat_strain_variation, buffers.heat_strain_variation, i)
    return nothing
end

function call_umat!(buffers::UMATBuffers, fields, i::Int64, ::Val{D}) where {D}
    GC.@preserve fields begin
        call_umat(fields.subroutine, buffers.stress, buffers.state_variables,
                  buffers.tangent, pointer(fields.elastic_energy, i),
                  pointer(fields.plastic_dissipation, i),
                  pointer(fields.creep_dissipation, i),
                  pointer(fields.heat_generation, i),
                  buffers.stress_temperature_variation, buffers.heat_strain_variation,
                  pointer(fields.heat_temperature_variation, i), buffers.strain,
                  buffers.strain_increment, buffers.time, fields.dt,
                  fields.temperature[i], fields.temperature_increment[i],
                  buffers.predefined, buffers.predefined_increment,
                  fields.material_name, D, 2 * D - 3, 3 * D - 3,
                  fields.number_of_state_variables, fields.properties,
                  fields.number_of_properties, buffers.coordinates, buffers.rotation, 0.0,
                  0.0, buffers.initial_deformation_gradient, buffers.deformation_gradient,
                  i, 0, 0, 0, buffers.step, 1)
    end
    return nothing
end

"Tangent `∂σ/∂Δε` of point `i`: DDSDDE of its last UMAT call."
function point_stress_tangent(p::CorrespondenceUMATParams, fields, i::Int64,
                              strain_increment::SMatrix{D,D,Float64}, stress_N, stress,
                              tangent) where {D}
    return voigt_to_tensor4(node_voigt_matrix(fields.tangent, i, Val(D)), Val(D))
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
function compute_stresses_ba(nodes, nlist, dof::Int64, p::CorrespondenceUMATParams,
                             material,
                             time::Float64, dt::Float64, strain_increment, stress_N,
                             stress_NP1)
    @abort "Correspondence UMAT not yet implemented for bond associated."
end

"""
    UMAT_interface(filename::String, STRESS::Vector{Float64}, STATEV::Vector{Float64}, DDSDDE::Matrix{Float64}, SSE::Float64, SPD::Float64, SCD::Float64, RPL::Float64, DDSDDT::Vector{Float64}, DRPLDE::Vector{Float64}, DRPLDT::Float64, STRAN::Vector{Float64}, DSTRAN::Vector{Float64}, TIME::Vector{Float64}, DTIME::Float64, TEMP::Float64, DTEMP::Float64, PREDEF::Vector{Float64}, DPRED::Vector{Float64}, CMNAME::Cstring, NDI::Int64, NSHR::Int64, NTENS::Int64, NSTATEV::Int64, PROPS::Vector{Float64}, NPROPS::Int64, COORDS::Vector{Float64}, DROT::Matrix{Float64}, PNEWDT::Float64, CELENT::Float64, DFGRD0::Matrix{Float64}, DFGRD1::Matrix{Float64}, NOEL::Int64, NPT::Int64, LAYER::Int64, KSPT::Int64, JSTEP::Int64, KINC::Int64)

UMAT interface

# Arguments
- `filename::String`: Filename
- `STRESS::Vector{Float64}`: Stress
- `STATEV::Vector{Float64}`: State variables
- `DDSDDE::Matrix{Float64}`: DDSDDE
- `SSE::Float64`: SSE
- `SPD::Float64`: SPD
- `SCD::Float64`: SCD
- `RPL::Float64`: RPL
- `DDSDDT::Vector{Float64}`: DDSDDT
- `DRPLDE::Vector{Float64}`: DRPLDE
- `DRPLDT::Float64`: DRPLDT
- `STRAN::Vector{Float64}`: Strain
- `DSTRAN::Vector{Float64}`: Strain increment
- `TIME::Vector{Float64}`: Time
- `DTIME::Float64`: Time increment
- `TEMP::Float64`: Temperature
- `DTEMP::Float64`: Temperature increment
- `PREDEF::Vector{Float64}`: Predefined
- `DPRED::Vector{Float64}`: Predefined increment
- `CMNAME::Cstring`: Material name
- `NDI::Int64`: Number of normal stress components
- `NSHR::Int64`: Number of engineering shear stress components
- `NTENS::Int64`: Size of the stress or strain component array
- `NSTATEV::Int64`: Number of state variables
- `PROPS::Vector{Float64}`: Properties
- `NPROPS::Int64`: Number of properties
- `COORDS::Vector{Float64}`: Coordinates
- `DROT::Matrix{Float64}`: Rotation
- `PNEWDT::Float64`: New time step
- `CELENT::Float64`: Thickness
- `DFGRD0::Matrix{Float64}`: Deformation gradient
- `DFGRD1::Matrix{Float64}`: Deformation gradient
- `NOEL::Int64`: Element number
- `NPT::Int64`: Point number
- `LAYER::Int64`: Layer
- `KSPT::Int64`: Partition
- `JSTEP::Int64`: Step
- `KINC::Int64`: Increment
"""
function UMAT_interface(STRESS, STATEV, DDSDDE, SSE, SPD, SCD, RPL, DDSDDT, DRPLDE, DRPLDT,
                        STRAN, DSTRAN, TIME, DTIME, TEMP, DTEMP, PREDEF, DPRED, CMNAME, NDI,
                        NSHR, NTENS, NSTATEV, PROPS, NPROPS, COORDS, DROT, PNEWDT, CELENT,
                        DFGRD0, DFGRD1, NOEL, NPT, LAYER, KSPT, JSTEP, KINC)
    umat = dlsym(dlopen(umat_file_path), :umat_)
    call_umat(umat, STRESS, STATEV, DDSDDE, Ref(SSE), Ref(SPD), Ref(SCD), Ref(RPL), DDSDDT,
              DRPLDE, Ref(DRPLDT), STRAN, DSTRAN, TIME, DTIME, TEMP, DTEMP,
              PREDEF, DPRED, CMNAME, NDI, NSHR, NTENS, NSTATEV, PROPS, NPROPS, COORDS, DROT,
              PNEWDT, CELENT, DFGRD0, DFGRD1, NOEL, NPT, LAYER, KSPT, Ref(JSTEP), KINC)
end

"""
    call_umat(umat, STRESS, STATEV, DDSDDE, SSE, ..., KINC)

Calls the UMAT at the address `umat` (Abaqus argument order). Arrays and the scalar
outputs (SSE, SPD, SCD, RPL, DRPLDT) are passed as pointers, the scalar inputs by value.
"""
function call_umat(umat::Ptr{Cvoid}, STRESS, STATEV, DDSDDE, SSE, SPD, SCD, RPL, DDSDDT,
                   DRPLDE, DRPLDT, STRAN, DSTRAN, TIME, DTIME, TEMP, DTEMP, PREDEF, DPRED,
                   CMNAME, NDI, NSHR, NTENS, NSTATEV, PROPS, NPROPS, COORDS, DROT, PNEWDT,
                   CELENT, DFGRD0, DFGRD1, NOEL, NPT, LAYER, KSPT, JSTEP, KINC)
    ccall(umat,
          Cvoid,
          (Ptr{Float64},   # STRESS
           Ptr{Float64},   # STATEV
           Ptr{Float64},   # DDSDDE
           Ptr{Float64},   # SSE
           Ptr{Float64},   # SPD
           Ptr{Float64},   # SCD
           Ptr{Float64},   # RPL
           Ptr{Float64},   # DDSDDT
           Ptr{Float64},   # DRPLDE
           Ptr{Float64},   # DRPLDT
           Ptr{Float64},   # STRAN
           Ptr{Float64},   # DSTRAN
           Ptr{Float64},   # TIME
           Ref{Float64},   # DTIME
           Ref{Float64},   # TEMP
           Ref{Float64},   # DTEMP
           Ptr{Float64},   # PREDEF
           Ptr{Float64},   # DPRED
           Cstring,        # CMNAME
           Ref{Int64},     # NDI
           Ref{Int64},     # NSHR
           Ref{Int64},     # NTENS
           Ref{Int64},     # NSTATEV
           Ptr{Float64},   # PROPS
           Ref{Int64},     # NPROPS
           Ptr{Float64},   # COORDS
           Ptr{Float64},   # DROT
           Ref{Float64},   # PNEWDT
           Ref{Float64},   # CELENT
           Ptr{Float64},   # DFGRD0
           Ptr{Float64},   # DFGRD1
           Ref{Int64},     # NOEL
           Ref{Int64},     # NPT
           Ref{Int64},     # LAYER
           Ref{Int64},     # KSPT
           Ptr{Int64},     # JSTEP
           Ref{Int64}),    # KINC
          STRESS, STATEV, DDSDDE, SSE, SPD, SCD, RPL, DDSDDT, DRPLDE, DRPLDT, STRAN, DSTRAN,
          TIME, DTIME, TEMP, DTEMP, PREDEF, DPRED, CMNAME, NDI, NSHR, NTENS, NSTATEV, PROPS,
          NPROPS, COORDS, DROT, PNEWDT, CELENT, DFGRD0, DFGRD1, NOEL, NPT, LAYER, KSPT,
          JSTEP, KINC)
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
