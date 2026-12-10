# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

"""
    Fourth_Order_Tensors

Fourth order tensors `𝔸[i, j, k, l]` as static arrays for the stress tangents of the
correspondence material laws, and the conversion from Voigt matrices.
"""
module Fourth_Order_Tensors

using StaticArrays: SArray, SMatrix, MArray

export node_voigt_matrix, FourthOrder, tensor4, zero_tensor4, voigt_to_tensor4, contract,
       outer,
       volumetric_projector, deviatoric_projector, voigt_index

"Fourth order tensor in `D` dimensions."
const FourthOrder{D,L} = SArray{Tuple{D,D,D,D},Float64,4,L}

@inline δ(i, j) = i == j ? 1.0 : 0.0

"Index of the tensor entry `(i, j)` in Voigt notation: 2D (11, 22, 12), 3D (11, 22, 33, 23, 13, 12)."
@inline voigt_index(i, j, ::Val{2}) = i == j ? i : 3
@inline voigt_index(i, j, ::Val{3}) = i == j ? i : 9 - i - j

"Fourth order tensor with the entries `f(i, j, k, l)`."
@inline function tensor4(f::F, ::Val{D}) where {F,D}
    entries = MArray{Tuple{D,D,D,D},Float64}(undef)
    @inbounds for l in 1:D, k in 1:D, j in 1:D, i in 1:D
        entries[i, j, k, l] = f(i, j, k, l)
    end
    return SArray(entries)
end

zero_tensor4(::Val{D}) where {D} = zero(SArray{Tuple{D,D,D,D},Float64})

"""
    voigt_to_tensor4(voigt, Val(D))

`C_ijkl = C[voigt(i, j), voigt(k, l)]` of a Voigt matrix with engineering shear strain
(`σ = C : ε` for the tensor strain).
"""
function voigt_to_tensor4(voigt::SMatrix, ::Val{D}) where {D}
    return tensor4((i, j, k, l) -> voigt[voigt_index(i, j, Val(D)),
                                         voigt_index(k, l, Val(D))], Val(D))
end

"Voigt matrix of node `i` of a node field (`3 × 3` in 2D, `6 × 6` in 3D)."
node_voigt_matrix(field, i::Int64, ::Val{2}) = SMatrix{3,3,Float64}(view(field, i, :, :))
node_voigt_matrix(field, i::Int64, ::Val{3}) = SMatrix{6,6,Float64}(view(field, i, :, :))

"Double contraction `(A : B)_ijkl = A_ijmn B_mnkl`."
function contract(A::SArray{Tuple{D,D,D,D}}, B::SArray{Tuple{D,D,D,D}}) where {D}
    return tensor4(Val(D)) do i, j, k, l
        value = 0.0
        for n in 1:D, m in 1:D
            value += A[i, j, m, n] * B[m, n, k, l]
        end
        value
    end
end

"`(a ⊗ b)_ijkl = a_ij b_kl`."
function outer(a::SMatrix{D,D}, b::SMatrix{D,D}) where {D}
    tensor4((i, j, k, l) -> a[i, j] *
                            b[k, l], Val(D))
end

"Volumetric projector `ℙᵥ = 1/D I ⊗ I` (`ℙᵥ : σ = tr(σ)/D I`)."
function volumetric_projector(::Val{D}) where {D}
    return tensor4((i, j, k, l) -> δ(i, j) * δ(k, l) / D, Val(D))
end

"Deviatoric projector `ℙ_dev = 𝕀ₛ - ℙᵥ` with the symmetric identity `𝕀ₛ`."
function deviatoric_projector(::Val{D}) where {D}
    return tensor4((i, j, k, l) -> (δ(i, k) * δ(j, l) + δ(i, l) * δ(j, k)) / 2 -
                                   δ(i, j) * δ(k, l) / D, Val(D))
end

end
