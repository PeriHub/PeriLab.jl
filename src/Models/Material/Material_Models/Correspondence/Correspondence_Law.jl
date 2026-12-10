# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

"""
    Correspondence_Law

Interface of a material law of the correspondence formulation at one point. The
formulation computes the strain increment, rotates it into the material axes, calls the
laws of all material parts in order and rotates the stress back; a law only sees tensors
in material axes.

A law (the parameter type `P` of a correspondence material part) implements

- `law_fields(p::P, material, time, dt) -> NamedTuple`: moduli, history fields and buffers,
  loaded once per call; with concrete types, so the bundle of all fields is not allocated
- `point_stress(p::P, fields, i, strain_increment, stress_N, stress) -> SMatrix`: stress of
  step N+1 of point `i` from the strain increment, the stress of step N and the stress of
  the preceding parts (`stress_N` for the first part); history variables are written to
  step N+1 only
- `point_stress_tangent(p::P, fields, i, strain_increment, stress_N, stress, tangent)
  -> FourthOrder`: algorithmic tangent `∂σ_{N+1}/∂Δε` of the part from the stress of the
  preceding parts and its tangent `tangent` (zero for the first part), consistent with
  `point_stress` of the same arguments; writes nothing
- `has_point_law(::Type{<:P}) = true`

and optionally

- `threaded_law(::Type{<:P}) = false`: the points are computed serially (laws calling
  subroutines that need not be thread safe, e.g. UMAT)
- `has_law_tangent(::Type{<:P}) = false`: no `point_stress_tangent` (e.g. VUMAT)
"""
module Correspondence_Law

export law_fields, point_stress, point_stress_tangent, has_point_law, threaded_law,
       has_law_tangent

function law_fields end
function point_stress end
function point_stress_tangent end

"Whether the correspondence material part with parameters of type `T` is a law per point."
has_point_law(::Type) = false

"Whether the points of a law of type `T` may be computed in parallel threads."
threaded_law(::Type) = true

"Whether a law of type `T` provides `point_stress_tangent`."
has_law_tangent(::Type) = true

end
