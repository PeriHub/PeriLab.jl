# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

module Global_Zero_Energy_Control

using StaticArrays: MMatrix, MVector, SMatrix, SVector
using ....Data_Manager
using ....Helpers: get_fourth_order, node_tensor, with_dof
using ...Material_Basis: hooke_matrix
using ....Geometry: rotation_tensor
using .....ParameterSpec: model_parts

export init_model
export control_name
export compute_control
export global_zero_energy_mode_stiffness

"""
	control_name()

Returns the name of the zero energy control
"""
function control_name()
    return "Global"
end

# the legacy dict marked UMAT materials by the key "UMAT Material Name"
function is_umat(material)
    any(part -> nameof(typeof(part)) === :CorrespondenceUMATParams,
        model_parts(material.model))
end

"""
    init_model(nodes, material)

Initializes the global zero energy control fields.

# Arguments
- `nodes::AbstractVector{Int64}`: The block nodes.
- `material::BlockMaterial`: The typed block material (base, moduli, symmetry).
"""
function init_model(nodes::AbstractVector{Int64}, material)
    dof::Int64 = Data_Manager.get_dof()
    Data_Manager.create_constant_node_tensor_field("Zero Energy Stiffness", Float64, dof)
    nvoigt = Int64((dof * (dof + 1)) / 2)
    if !("Material Gradient" in Data_Manager.get_all_field_keys())
        hooke::NodeTensorField{Float64} = Data_Manager.create_constant_node_tensor_field("Material Gradient",
                                                                                         Float64,
                                                                                         nvoigt)
        for iID in nodes
            @views hooke[iID, :, :] = hooke_matrix(material, dof, iID)
        end
    end
    (Data_Manager.get_rotation() && !is_umat(material)) || return
    # C and the angles are constant for non-UMAT materials: rotate C once here instead of in
    # every step. "Material Gradient" stays in material coordinates (the correspondence
    # material rotates around the stress computation and reads it).
    C = Data_Manager.get_field("Material Gradient")::NodeTensorField{Float64}
    # a 2D mesh with an Angles column has one angle per node (a vector), 3D three
    angles = Data_Manager.get_field("Angles")::AbstractArray{Float64}
    C_rot = Data_Manager.create_constant_node_tensor_field("Zero Energy Material Gradient",
                                                           Float64, nvoigt)
    rotate_voigt!(nodes, dof, C, angles, C_rot)
end

"""
    rotate_voigt!(nodes, dof, CVoigt, angles, C_rot)

Rotates the Voigt matrices `CVoigt` of `nodes` by `angles` (like `rotate_fourth_order_tensor`
with `back = false`) and stores them as full symmetric Voigt matrices in `C_rot`.
"""
function rotate_voigt!(nodes::AbstractVector{Int64}, dof::Int64,
                       CVoigt::AbstractArray{Float64,3}, angles::AbstractArray{Float64},
                       C_rot::AbstractArray{Float64,3})
    C4 = zeros(dof, dof, dof, dof)
    tmp = similar(C4)
    ij = dof == 2 ? ((1, 1), (2, 2), (1, 2)) :
         ((1, 1), (2, 2), (3, 3), (2, 3), (1, 3), (1, 2))
    for iID in nodes
        @views R = rotation_tensor(angles[iID, :], dof)[1:dof, 1:dof]
        @views fourth_order_rotation!(C4, tmp, R, get_fourth_order(CVoigt[iID, :, :], dof))
        for (b, (k, l)) in enumerate(ij), (a, (i, j)) in enumerate(ij)
            C_rot[iID, a, b] = C4[i, j, k, l]
        end
    end
end

"""
	compute_control(nodes::AbstractVector{Int64}, material, time::Float64, dt::Float64)

Computes the zero energy control

# Arguments
- `nodes::AbstractVector{Int64}`: The nodes
- `material::BlockMaterial`: The typed block material
- `time::Float64`: The current time
- `dt::Float64`: The current time step


Global - J. Wan et al., "Improved method for zero-energy mode suppression in peridynamic correspondence model in Acta Mechanica Sinica https://doi.org/10.1007/s10409-019-00873-y

"""

function _compute_control!(nodes::AbstractVector{Int64},
                           apply_zero_energy::Bool,
                           time::Float64,
                           dt::Float64)
    # function barrier on the dof: the fields below get concrete types
    with_dof(D -> _compute_control!(nodes, apply_zero_energy, D))
end

function _compute_control!(nodes::AbstractVector{Int64}, apply_zero_energy::Bool,
                           ::Val{D}) where {D}
    deformation_gradient = Data_Manager.get_field("Deformation Gradient")::NodeTensorField{Float64}
    bond_force = Data_Manager.get_field("Bond Forces")::BondVectorState{Float64,D}
    undeformed_bond = Data_Manager.get_field("Bond Geometry")::BondVectorState{Float64,D}
    deformed_bond = Data_Manager.get_field("Deformed Bond Geometry",
                                           "NP1")::BondVectorState{Float64,D}
    omega = Data_Manager.get_field("Influence Function")::BondScalarState{Float64}
    Kinv = Data_Manager.get_field("Inverse Shape Tensor")::NodeTensorField{Float64}
    zStiff = Data_Manager.get_field("Zero Energy Stiffness")::NodeTensorField{Float64}

    # TODO performance: Z = C Kinv is rebuilt for all nodes every step, but only changes with
    # Kinv (bond damage). Build it in init and then only for the nodes flagged "Update",
    # like the shape tensor; UMATs need the full update.
    if apply_zero_energy
        # rotated materials: C rotated once in `init_model`
        C = Data_Manager.get_field(Data_Manager.get_rotation() ?
                                   "Zero Energy Material Gradient" :
                                   "Material Gradient")::NodeTensorField{Float64}
        zero_energy_mode_stiffness!(nodes, C, Kinv, zStiff, Val(D))
    end
    zero_energy_mode_forces!(nodes, zStiff, deformation_gradient, undeformed_bond,
                             deformed_bond, omega, bond_force)
    if Data_Manager.has_key("Zero Energy Reference")
        # stateful control of the static thermo-mechanics: f = -ω Z (F X - x - r*)
        add_reference_forces!(nodes, zStiff, omega,
                              Data_Manager.get_field("Zero Energy Reference")::BondVectorState{Float64,
                                                                                               D},
                              bond_force)
    end
end

"Adds `ω Z r*` of the reference `r*` (see Static_Thermomechanics) to the bond forces."
function add_reference_forces!(nodes::AbstractVector{Int64},
                               zStiff::NodeTensorField{Float64},
                               omega::BondScalarState{Float64},
                               reference::BondVectorState{Float64,D},
                               bond_force::BondVectorState{Float64,D}) where {D}
    @inbounds for iID in nodes
        Z = node_tensor(zStiff, iID, Val(D))
        r = reference[iID]
        f = bond_force[iID]
        w = omega[iID]
        for jID in eachindex(r)
            f[jID] += w[jID] * (Z * r[jID])
        end
    end
end

function compute_control(nodes::AbstractVector{Int64}, material, time::Float64, dt::Float64)
    _compute_control!(nodes,
                      !is_umat(material),
                      time,
                      dt)
end

"""
    zero_energy_mode_forces!(nodes, zStiff, deformation_gradient, undeformed_bond, deformed_bond, omega, bond_force)

Adds the zero energy mode forces `-ω Z (F X - x)` to the bond forces.

# Arguments
- `nodes::AbstractVector{Int64}`: The nodes
- `zStiff::NodeTensorField{Float64}`: The zero energy stiffness
- `deformation_gradient::NodeTensorField{Float64}`: The deformation gradient
- `undeformed_bond::BondVectorState{Float64,D}`: The bond geometry
- `deformed_bond::BondVectorState{Float64,D}`: The bond geometry at the next time step
- `omega::BondScalarState{Float64}`: The influence function
- `bond_force::BondVectorState{Float64,D}`: The bond force
"""
function zero_energy_mode_forces!(nodes::AbstractVector{Int64},
                                  zStiff::NodeTensorField{Float64},
                                  deformation_gradient::NodeTensorField{Float64},
                                  undeformed_bond::BondVectorState{Float64,D},
                                  deformed_bond::BondVectorState{Float64,D},
                                  omega::BondScalarState{Float64},
                                  bond_force::BondVectorState{Float64,D}) where {D}
    @inbounds for iID in nodes
        F = node_tensor(deformation_gradient, iID, Val(D))
        Z = node_tensor(zStiff, iID, Val(D))
        X = undeformed_bond[iID]
        x = deformed_bond[iID]
        w = omega[iID]
        f = bond_force[iID]
        @fastmath for jID in eachindex(X)
            f[jID] -= w[jID] * (Z * (F * X[jID] - x[jID]))
        end
    end
end

"""
	create_zero_energy_mode_stiffness!(nodes::AbstractVector{Int64}, dof::Int64, CVoigt, Kinv, zStiff)

Creates the zero energy mode stiffness

# Arguments
- `nodes::AbstractVector{Int64}`: The nodes
- `dof::Int64`: The degree of freedom
- `CVoigt::Union{MMatrix, Matrix{Float64}}`: The Voigt matrix
- `Kinv::Array{Float64, 3}`: The inverse shape tensor
- `zStiff::Array{Float64, 3}`: The zero energy stiffness
# Returns
- `zStiff::SubArray`: The zero energy stiffness
"""

function create_zero_energy_mode_stiffness!(nodes::AbstractVector{Int64},
                                            dof::Int64,
                                            CVoigt::AbstractArray{Float64,3},
                                            Kinv::Array{Float64,3},
                                            zStiff::Array{Float64,3})
    if dof == 2
        zero_energy_mode_stiffness!(nodes, CVoigt, Kinv, zStiff, Val(2))
    else
        zero_energy_mode_stiffness!(nodes, CVoigt, Kinv, zStiff, Val(3))
    end
end

# Z_ij = C_ijkl Kinv_kl, read directly from the Voigt matrix (no fourth order tensor);
# like `get_fourth_order`, 3D uses the upper triangle of the Voigt matrix
function zero_energy_mode_stiffness!(nodes::AbstractVector{Int64},
                                     CVoigt::AbstractArray{Float64,3},
                                     Kinv::AbstractArray{Float64,3},
                                     zStiff::AbstractArray{Float64,3}, ::Val{D}) where {D}
    @inbounds for iID in nodes, j in 1:D, i in 1:D
        a = voigt_index(i, j, Val(D))
        zij = 0.0
        for l in 1:D, k in 1:D
            zij += voigt_entry(CVoigt, iID, a, voigt_index(k, l, Val(D)), Val(D)) *
                   Kinv[iID, k, l]
        end
        zStiff[iID, i, j] = zij
    end
end
@inline voigt_index(i, j, ::Val{2}) = i == j ? i : 3
@inline voigt_index(i, j, ::Val{3}) = i == j ? i : 9 - i - j   # 23 → 4, 13 → 5, 12 → 6
@inline voigt_entry(C, n, a, b, ::Val{2}) = @inbounds C[n, a, b]
@inline voigt_entry(C, n, a, b, ::Val{3}) = @inbounds C[n, min(a, b), max(a, b)]

"""
global_zero_energy_mode_stiffness(id::Int64, C, Kinv, zstiff)

Creates the zero energy mode stiffness, based on the UMAT interface

# Arguments
- `ID::Int64` : ID of the node
- `C::Union{MMatrix, Matrix{Float64}}`: The fourth order elasticity tensor
- `Kinv::Array{Float64, 3}`: The inverse shape tensor
- `zStiff::Array{Float64, 3}`: The zero energy stiffness
# Returns
- `zStiff::SubArray`: The zero energy stiffness
"""

function global_zero_energy_mode_stiffness(ID::Int64,
                                           C::Array{Float64,4},
                                           Kinv::NodeTensorField{Float64},
                                           zStiff::NodeTensorField{Float64})

    # Perform matrix multiplication for each i, j
    @views @inbounds @fastmath for i in axes(zStiff, 2), j in axes(zStiff, 3)
        zij = zero(eltype(zStiff))
        @views @inbounds @fastmath for k in axes(Kinv, 2), l in axes(Kinv, 3)
            @views zij += C[i, j, k, l] * Kinv[ID, k, l]
        end
        zStiff[ID, i, j] = zij
    end
end

"""
	rotate_fourth_order_tensor(angles::Union{Vector{Float64},Vector{Int64}}, C::Array{Float64,4}, dof::Int64, back::Bool)

Rotates the fourth order tensor

# Arguments
- `angles::Union{Vector{Float64},Vector{Int64}}`: The angles
- `C::Array{Float64,4}`: The fourth order tensor
- `dof::Int64`: The degree of freedom
- `back::Bool`: The back
# Returns
- `C::Array{Float64,4}`: The rotated fourth order tensor (a new array; `C` is not changed,
  it may be the shared buffer of `get_fourth_order`)
"""
function rotate_fourth_order_tensor(angles::AbstractVector{T},
                                    C::Array{Float64,4},
                                    dof::Int64,
                                    back::Bool) where {T<:Union{Int64,Float64}}
    rot = rotation_tensor(angles, dof)
    @views R = rot[1:dof, 1:dof]
    return back ? fourth_order_rotation(R', C) : fourth_order_rotation(R, C)
end

function fourth_order_rotation(R, C::Array{Float64,4})
    C_rot = similar(C)
    return fourth_order_rotation!(C_rot, similar(C), R, C)
end

# C_rot_mnop = R_mi R_nj R_ok R_pl C_ijkl, one index at a time (4 D^5 instead of D^8 loops);
# `tmp` is a buffer of the size of C
function fourth_order_rotation!(C_rot::AbstractArray{Float64,4},
                                tmp::AbstractArray{Float64,4},
                                R, C::AbstractArray{Float64,4})
    rotate_index!(tmp, R, C, 1)
    rotate_index!(C_rot, R, tmp, 2)
    rotate_index!(tmp, R, C_rot, 3)
    rotate_index!(C_rot, R, tmp, 4)
    return C_rot
end

function rotate_index!(out, R, A, dim::Int)
    n = size(A, 1)
    @inbounds for I in CartesianIndices(out)
        s = 0.0
        for q in 1:n
            s += R[I[dim], q] * A[Base.setindex(Tuple(I), q, dim)...]
        end
        out[I] = s
    end
    return out
end

end
