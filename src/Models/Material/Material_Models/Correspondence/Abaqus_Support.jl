# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

"""
    Abaqus_Support

Shared parts of the correspondence laws that call an Abaqus subroutine (UMAT, VUMAT) for
one point: the subroutine and the material name are resolved once at the initialization,
node values are copied into fixed buffers, so a call per point does not allocate.
"""
module Abaqus_Support

using StaticArrays: SMatrix, MMatrix
using Base.Libc.Libdl: dlopen, dlsym

export NodeValues, NodeTensors, copy_values!, store_values!, register_subroutine!,
       subroutine, register_material_name!,
       material_name, copy_node_values!, store_node_values!, copy_voigt!, voigt_tensor,
       copy_tensor3!, copy_vector3!

const LIBRARIES = Dict{String,String}()
const SUBROUTINES = Dict{Tuple{String,Symbol},Ptr{Cvoid}}()
const MATERIAL_NAMES = Dict{String,Cstring}()

"""
    register_subroutine!(key, file, symbol)

Stores the library `file` of the subroutine `symbol` (e.g. `:umat_`) for
`subroutine(key, symbol)`; `key` is the file name of the input deck. The library is
loaded at the first call of `subroutine`, not at the initialization.
"""
function register_subroutine!(key::String, file::String, symbol::Symbol)
    LIBRARIES[key] = file
    delete!(SUBROUTINES, (key, symbol))
    return nothing
end

"Address of the subroutine `symbol` of the library registered under `key`."
function subroutine(key::String, symbol::Symbol)
    return get!(SUBROUTINES, (key, symbol)) do
        dlsym(dlopen(LIBRARIES[key]), symbol)
    end
end

"""
    register_material_name!(name)

Stores the material name as a C string (allocated once; Fortran supports 80 characters)
for `material_name(name)`.
"""
function register_material_name!(name::String)
    haskey(MATERIAL_NAMES, name) && return nothing
    n = sizeof(name) + 1
    MATERIAL_NAMES[name] = GC.@preserve name @ccall memcpy(Libc.malloc(n)::Cstring,
                                                           name::Cstring,
                                                           n::Csize_t)::Cstring
    return nothing
end

material_name(name::String) = MATERIAL_NAMES[name]

"""
    NodeValues(field)

Node field with one value (scalar field) or several values (vector field) per node, or
`nothing`. The wrapper is a concrete type, so a bundle of fields containing it is not
allocated; `copy_node_values!` and `store_node_values!` split the cases.
"""
struct NodeValues
    field::Union{Nothing,Vector{Float64},Matrix{Float64}}
end

"""
    NodeTensors(field)

Node tensor field or `nothing` (e.g. the optional rotation tensor) as a concrete type.
"""
struct NodeTensors
    field::Union{Nothing,Array{Float64,3}}
end

"Copies the values of node `i` into `buffer` (zeros without a field)."
function copy_node_values!(buffer::Vector{Float64}, values::NodeValues, i::Int64)
    copy_values!(buffer,
                 values.field,
                 i)
end
copy_values!(buffer::Vector{Float64}, ::Nothing, i::Int64) = fill!(buffer, 0.0)
function copy_values!(buffer::Vector{Float64}, field::Vector{Float64}, i::Int64)
    buffer[1] = field[i]
    return buffer
end
function copy_values!(buffer::Vector{Float64}, field::Matrix{Float64}, i::Int64)
    @inbounds for k in axes(field, 2)
        buffer[k] = field[i, k]
    end
    return buffer
end

"Stores `buffer` as the values of node `i`."
function store_node_values!(values::NodeValues, buffer::Vector{Float64}, i::Int64)
    store_values!(values.field,
                  buffer,
                  i)
end
store_values!(::Nothing, buffer::Vector{Float64}, i::Int64) = nothing
function store_values!(field::Vector{Float64}, buffer::Vector{Float64}, i::Int64)
    field[i] = buffer[1]
    return nothing
end
function store_values!(field::Matrix{Float64}, buffer::Vector{Float64}, i::Int64)
    @inbounds for k in axes(field, 2)
        field[i, k] = buffer[k]
    end
    return nothing
end

"""
    copy_voigt!(buffer, tensor, shear_factor)

Voigt vector of a symmetric tensor, 2D (11, 22, 12), 3D (11, 22, 33, 23, 13, 12); the
shear components are scaled by `shear_factor` (2 for the engineering strain).
"""
function copy_voigt!(buffer::Vector{Float64}, tensor::SMatrix{2,2},
                     shear_factor::Float64)
    buffer[1] = tensor[1, 1]
    buffer[2] = tensor[2, 2]
    buffer[3] = shear_factor * 0.5 * (tensor[1, 2] + tensor[2, 1])
    return buffer
end
function copy_voigt!(buffer::Vector{Float64}, tensor::SMatrix{3,3},
                     shear_factor::Float64)
    buffer[1] = tensor[1, 1]
    buffer[2] = tensor[2, 2]
    buffer[3] = tensor[3, 3]
    buffer[4] = shear_factor * 0.5 * (tensor[2, 3] + tensor[3, 2])
    buffer[5] = shear_factor * 0.5 * (tensor[1, 3] + tensor[3, 1])
    buffer[6] = shear_factor * 0.5 * (tensor[1, 2] + tensor[2, 1])
    return buffer
end

"Symmetric tensor of a Voigt vector (order of `copy_voigt!`)."
function voigt_tensor(voigt::Vector{Float64}, ::Val{2})
    return SMatrix{2,2,Float64}(voigt[1], voigt[3], voigt[3], voigt[2])
end
function voigt_tensor(voigt::Vector{Float64}, ::Val{3})
    return SMatrix{3,3,Float64}(voigt[1], voigt[6], voigt[5],
                                voigt[6], voigt[2], voigt[4],
                                voigt[5], voigt[4], voigt[3])
end

"""
    copy_tensor3!(buffer, field, i, Val(D), diagonal)

`3 × 3` tensor of node `i` (the Abaqus subroutines declare 3 × 3); in 2D the entry 33 is
`diagonal`. Without a field (`nothing`) the identity.
"""
function copy_tensor3!(buffer::Matrix{Float64}, field::Array{Float64,3}, i::Int64,
                       ::Val{D}, diagonal::Float64) where {D}
    fill!(buffer, 0.0)
    @inbounds for n in 1:D, m in 1:D
        buffer[m, n] = field[i, m, n]
    end
    D == 2 && (buffer[3, 3] = diagonal)
    return buffer
end
function copy_tensor3!(buffer::Matrix{Float64}, ::Nothing, i::Int64, ::Val{D},
                       diagonal::Float64) where {D}
    fill!(buffer, 0.0)
    buffer[1, 1] = buffer[2, 2] = buffer[3, 3] = 1.0
    return buffer
end

function copy_tensor3!(buffer::Matrix{Float64}, tensors::NodeTensors, i::Int64,
                       dimension::Val, diagonal::Float64)
    return copy_tensor3!(buffer, tensors.field, i, dimension, diagonal)
end

"Vector of node `i` with three components (zero padded in 2D)."
function copy_vector3!(buffer::Vector{Float64}, field::Matrix{Float64}, i::Int64)
    fill!(buffer, 0.0)
    @inbounds for k in axes(field, 2)
        buffer[k] = field[i, k]
    end
    return buffer
end

end
