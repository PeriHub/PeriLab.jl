# Material interface: forces and tangent

This page specifies how a material model provides its internal forces (point based
solvers) and its tangent (matrix based solvers) from one source. It is the reference for
writing a new model and for the solvers that consume forces and tangents.

!!! note "Status"
    Implemented for the bond elements Bond-based Elastic and PD Solid Elastic
    (`src/Models/Material/Element_Tangent.jl`) and for the correspondence formulation with
    the material law interface per point (`Correspondence_Formulation.jl`,
    `Correspondence_Law.jl`) and Correspondence Elastic as first law. Plastic, UMAT and
    VUMAT still use the node array path; the other formulations, the matrix assembly of the
    tangent and the split between PeriLab and the licensed matrix modules are design (see
    [Order of implementation](#Order-of-implementation)).

## Motivation

PeriLab has a point based path (bond forces → force densities, explicit Verlet) and a
matrix based path (stiffness matrix, static, Newmark, model reduction). Up to now a model
had to be written twice, once as force kernel and once as matrix element, and nothing
checked that both agree.

Goals:

- A model writes its **residual and its tangent next to each other**, with the same
  kinematics, and a test checks one against the other.
- New material laws are cheap: a law written once works in every formulation that uses
  a continuum point law (correspondence, bond-associated, IGA-PD, shell).
- `compute_model` stays the only entry point of the point based path.
- Code is readable: clear names, small functions (see [Readability rules](#Readability-rules)).

### Why not `f = K u` only

Formulating only the element stiffness `K_e` and computing the forces as `f = K_e u` was
considered and rejected:

- It only holds for a linear law with linearized kinematics. Otherwise the internal force
  is a function of the state (`σ(ε)`, return mapping, history variables) and
  `f_int(u) ≠ K_T(u) u`. Newton needs the force for the residual and `K_T = ∂f/∂u` for
  the increment.
- A dense `K_e` of a neighborhood has `(n_bonds · dof)²` entries (90 000 for 100 bonds in
  3D); the point based path needs `O(n_bonds)` per point.
- The geometric stiffness of large deformations is lost.

The linear case is covered by a trait instead (see [Linear models](#Linear-models)).

## Two kinds of elements

All models are elements in the FEM sense: an integration unit with a set of degrees of
freedom, an internal force and a tangent. They differ in what the material law sees.

| Kind | Formulations | The law sees | Degrees of freedom | Implementation |
|---|---|---|---|---|
| **bond element** | bond-based, ordinary state-based (PD Solid, PD Solid Plastic, …) | bond quantities: stretch `s_q`; dilatation `θ_i` and deviatoric extension `e^d_q` | point `i` and its neighbors `j_q` | per model ([Bond elements](#Bond-elements)) |
| **integration point element** | correspondence, bond-associated correspondence, IGA-PD, IGA-PD shell | a strain measure at an integration point (`ε`, `F`, or `(ε, κ)` of the shell) | all degrees of freedom that the strain at the point depends on (neighbors; control points of IGA) | formulation × law ([Integration point elements](#Integration-point-elements)) |

Bond element laws are specific to their formulation and rarely shared, so a split into
formulation and law would add abstraction without reuse. Integration point elements all
use continuum laws `σ(ε)`, `C_T`; there the split pays off with every new law.

Both kinds deliver the same to the solvers: forces through `compute_model`, and a tangent
in the factored form below. The solvers do not know which kind a block uses.

## The tangent in factored form

A dense element matrix is never formed. Every element considered here has the form

```math
K_e = \operatorname{diag}_q(B_q) + \sum_g L_g\, P_g\, G_g
```

| Symbol | Field | Meaning |
|---|---|---|
| `B_q` | `bond_stiffness[q]`, `D × D` | part of a bond on its own (bond-based: all of it; correspondence: zero energy control) |
| `g` | integration point | the point itself (ordinary, correspondence), each bond-associated point, each outer quadrature point (IGA-PD) |
| `G_g` | `strain_operator`, `R × n_dofs` | derivative of the point quantity at `g` with respect to the element degrees of freedom |
| `P_g` | `point_tangent`, `R × R` | tangent of the material law at `g` (algorithmic) |
| `L_g` | `force_operator`, `n_dofs × R` | how the element forces react to the point stress at `g` |

For Galerkin (energy consistent) formulations such as IGA-PD, `L_g = w_g G_gᵀ` with the
integration weight `w_g`, and `K_e` is symmetric. The point based force state forms
(ordinary, correspondence) have their own `L_g`; `K_e` is then in general not symmetric,
so the solvers must not assume symmetry.

`R` is the size of the point quantity:

| Formulation | Point quantity | `R` |
|---|---|---|
| bond-based | none | 0 |
| ordinary state-based | dilatation `θ_i` | 1 |
| correspondence, bond-associated, IGA-PD | strain (Voigt) | 3 (2D), 6 (3D) |
| IGA-PD Kirchhoff-Love shell | membrane strain and curvature `(ε, κ)` | 6; `P` is the laminate ABD matrix |

The cost of `K_e u_e` is `O(n_dofs · R)` per integration point, the consumer can expand
the coupling block by block.

### `ElementTangent` (implemented)

The bond elements have one integration point, the point `i` itself. Their degrees of
freedom are the bond displacements `η_q = u_(j_q) − u_i`, and `L` and `G` split into one
block per bond:

```math
\frac{\partial t_q}{\partial \eta_p} = \delta_{qp} B_q + L_q\, P\, G_p
```

```julia
mutable struct ElementTangent{D,R,DD,DR,RR}
    const neighbors::Vector{Int64}                          # j_q
    const bond_stiffness::Vector{SMatrix{D,D,Float64,DD}}   # B_q
    const force_operator::Vector{SMatrix{D,R,Float64,DR}}   # L_q
    const strain_operator::Vector{SMatrix{R,D,Float64,DR}}  # G_p
    point_tangent::SMatrix{R,R,Float64,RR}                  # P
end

tangent = ElementTangent(Val(D), Val(R))     # once per task
resize_tangent!(tangent, nlist[i])           # per point
compute_tangent!(tangent, p, fields, i)      # model fills all entries
```

`has_tangent(::Type{MyParams})` (default `false`) and `coupling_size(::Type{MyParams})`
(`R`, default `0`) tell a consumer whether and with which `R` to create the buffer.
The integration point elements extend this to several `g` with blocks over the element
degrees of freedom when they are implemented.

## Bond elements

A bond element model implements:

```julia
model_fields(p::MyParams, material)                              -> NamedTuple
compute_model(nodes, p::MyParams, material, block, time, dt)     # entry, writes "Bond Forces"
bond_forces!(bond_force_i, p::MyParams, fields, i)
compute_tangent!(tangent::ElementTangent, p::MyParams, fields, i)
has_tangent(::Type{MyParams}) = true
coupling_size(::Type{MyParams}) = R                               # if R > 0
```

`model_fields` also carries the moduli of the block material, so the kernels do not need
`material`. `compute_model` calls a function barrier with the fields (their concrete types
are known inside) that loops `bond_forces!` with `@batch`.

| Function | Does | Does not |
|---|---|---|
| `model_fields` | fetches the fields from `Data_Manager`, typed, once per call | compute |
| `compute_model` | loops over `nodes` (`@batch`), calls `bond_forces!` | distribute, assemble |
| `bond_forces!` | bond forces `t_q` of point `i` | touch other points |
| `compute_tangent!` | tangent of point `i` with respect to the bond displacements `η_q = u_(j_q) − u_i` | apply volumes or bond damage |

The bond forces are distributed as today (`distribute_force_densities`: weight `d_q V_(j_q)`
for `i`, `−d_q V_i` for `j_q`). The matrix consumer maps `η` to the degrees of freedom of
`i` and `j_q` and uses **the same weights**, so the model never sees them.

Example, Bond-based Elastic (`Bondbased_Elastic.jl`):

```julia
function bond_forces!(bond_force_i::AbstractVector, p::BondbasedElasticParams, fields,
                      i::Int64)
    stiffness = bond_stiffness_constant(fields, i)          # c_i E_i / 2
    deformed_bond = fields.deformed_bond[i]
    deformed_length = fields.deformed_bond_length[i]
    bond_length = fields.bond_length[i]
    damage = fields.bond_damage[i]
    @inbounds @fastmath for q in eachindex(bond_force_i)
        bond_force_i[q] = stiffness * damage[q] * (deformed_length[q] - bond_length[q]) /
                          bond_length[q] * deformed_bond[q] / deformed_length[q]
    end
    return nothing
end

function compute_tangent!(tangent::ElementTangent{D}, p::BondbasedElasticParams, fields,
                          i::Int64) where {D}
    ...
    @inbounds for q in eachindex(tangent.bond_stiffness)
        direction = deformed_bond[q] / deformed_length[q]
        axial = direction * direction'
        stretch = (deformed_length[q] - bond_length[q]) / bond_length[q]
        tangent.bond_stiffness[q] = stiffness * damage[q] *
                                    (axial / bond_length[q] +
                                     stretch / deformed_length[q] * (identity_matrix - axial))
    end
    return tangent
end
```

The tangent is the exact derivative of the implemented, geometrically nonlinear bond
force: the axial part `n nᵀ / L` and the transverse part `(stretch / l)(I − n nᵀ)`.

PD Solid Elastic (`PD_Solid_Elastic.jl`) has `R = 1`, the bonds are coupled through the
dilatation. With `s_q = d_q ω_q / m_i [α (l_q − L_q) + (κ − αγ/3) θ_i L_q]` and
`t_q = s_q n_q`:

| Part | Value |
|---|---|
| `B_q` | `d_q ω_q α / m_i · n_q n_qᵀ + s_q / l_q · (I − n_q n_qᵀ)` |
| `L_q` | `d_q ω_q L_q / m_i · n_q` |
| `P` | `κ − αγ/3` |
| `G_p` | `3 / m_i · ω_p d_p L_p V_(j_p) · n_pᵀ` (`= ∂θ_i/∂η_p`) |

`bond_forces!` computes `m_i` and `θ_i` per point and stores them in `"Weighted Volume"`
and `"Dilatation"`; `compute_tangent!` reads them, so it is called after `bond_forces!`
for the same state. A point without intact bonds (`m_i = 0`) has zero forces and a zero
tangent. Small named helpers (`compute_weighted_volume`, `compute_dilatation`,
`scalar_bond_force`, `bond_weight`) are shared by forces and tangent.

The consumer maps `η_q` to the degrees of freedom of `u_i` and `u_(j_q)` (`neighbors`).

## Integration point elements

Here the model is split into a **formulation** (few, rarely changed) and a **material
law** (many, this is where new models are added).

### Material law

```julia
stress(law, strain, history)          -> σ           # also updates history in NP1
stress_tangent(law, strain, history)  -> C_T         # algorithmic tangent
history_fields(law)                   -> Vector{String}
```

The point tangents in `Material_Tangents.jl` (`radial_return`, `neo_hooke`,
`saint_venant_kirchhoff`, `numerical_tangent`) are building blocks of this layer. A UMAT
is a law as well.

### Formulation

```julia
integration_points(formulation, fields, i)          # g of element i
element_dofs(formulation, fields, i)                # degrees of freedom of element i
point_strain(formulation, fields, g)                # strain measure at g
strain_operator!(G, formulation, fields, g)         # ∂ strain / ∂ element dofs
internal_forces!(formulation, fields, g, σ)         # L_g σ, in the form of the formulation
```

`internal_forces!` must be consistent with `L_g` (`f = L_g σ`) and writes in the form the rest of PeriLab expects:

- point based correspondence and bond-associated write **`"Bond Forces"`** (`T = ω σ K⁻¹ ξ`),
  so damage models and surface correction that read bond forces keep working, and the
  distribution stays `distribute_force_densities`;
- IGA-PD writes forces of the control points (no bonds).

`compute_model` and `compute_tangent!` of an integration point element are generic,
written once for all formulations:

```julia
for g in integration_points(formulation, fields, i)
    strain = point_strain(formulation, fields, g)
    σ = stress(law, strain, history(g))
    internal_forces!(formulation, fields, g, σ)
end
```

```julia
for g in integration_points(formulation, fields, i)
    strain_operator!(tangent.strain_operator[g], formulation, fields, g)
    tangent.point_tangent[g] = stress_tangent(law, point_strain(formulation, fields, g), history(g))
end
```

The zero energy control of correspondence enters as `bond_stiffness` (and its forces as
an additional bond force), not through the law.

### Correspondence formulation (implemented)

#### Material law per point

`Correspondence_Law.jl` declares the interface; a correspondence material part implements

```julia
has_point_law(::Type{<:MyParams}) = true
law_fields(p::MyParams, material, time, dt)                                -> NamedTuple
point_stress(p::MyParams, fields, point, strain_increment, stress_N, stress) -> SMatrix
point_stress_tangent(p::MyParams, fields, point, strain_increment, stress_N, stress,
                     tangent)                                              -> FourthOrder
```

and optionally `bond_law_fields` (fields for bond points, see below),
`threaded_law(::Type{<:MyParams}) = false` (points computed serially, e.g. a Fortran
subroutine that need not be thread safe) and `has_law_tangent(::Type{<:MyParams}) = false`
(no tangent, e.g. VUMAT). `Material_template/correspondence_template.jl` is the starting
point for a new law.

- The law works in material axes only; strain increment and stress of step N come
  rotated, the formulation rotates the result back.
- `stress` is the stress of the preceding parts of a composite (`stress_N` for the first);
  `apply_laws` calls the parts in order, `chain_tangents` chains their tangents.
- `point` is a node index or a `BondPoint(node, bond)`. Node values are read at
  `node_of(point)`, history values with `history(field, point)` and
  `store_history!(field, point, value)` (step N+1 only).
- The tangent is the algorithmic `∂σ_{N+1}/∂Δε` as fourth order tensor.

| Law | Stress | Tangent |
|---|---|---|
| Elastic | `σ_N + C : Δε` (Hooke matrix "Material Gradient", engineering shear) | `C` |
| Plastic | J2 radial return of the trial stress of the preceding parts | `(ℙᵥ + β (ℙ_dev − n ⊗ n)) : C_trial`, `β = √(2/3) σ_y/|s|` |
| UMAT | `UMAT` per point (serial), `STRESS` starts from `σ_N` | `DDSDDE` |
| VUMAT | `VUMAT` per point, `nblock = 1` (serial) | none |

The Abaqus subroutines are resolved once (`Abaqus_Support.subroutine`, the library is
loaded at the first call), their buffers are allocated at the initialization.

#### Computation

`Correspondence.compute_model`:

1. `Zero_Energy_Control.compute_zero_energy_control`: updates the stiffness `Z = C : K⁻¹`
   (threaded); the control forces are part of the bond forces
2. if all parts have a law per point: `compute_points!`, one pass (threaded unless a part
   is not `threaded_law`), per point `compute_point!`: strain (Green-Lagrange or
   `Linear Strain`) from the deformation gradient of the pre-calculation, increment,
   rotation into the material axes, laws of all parts (`apply_laws`), rotation back,
   `bond_forces!`
3. otherwise (a part without a law per point, e.g. an array based licensed law):
   `compute_strain_increment!`, `compute_stresses!` (parts with a law per point run it
   point by point), `compute_bond_forces!`

The bond forces of a point are

```math
t_q = d_q \omega_q P K^{-1} \xi_q - \omega_q Z (F \xi_q - y_q) \;(+\, \omega_q Z r^*_q)
```

with `P = F S` (`P = σ` with `Linear Strain`).

The point quantity of the tangent is the deformation gradient. With
`a_q = K⁻¹ ξ_q`, `b_p = ω_p d_p V_(j_p) K⁻¹ ξ_p` (`∂F/∂η_p = (·) b_pᵀ`) and the first
elasticity tensor `𝔸 = ∂vec(P)/∂vec(F)`:

| Part | Value |
|---|---|
| `B_q` | `ω_q Z` |
| `L_q` (`D × 2D²`) | `[d_q ω_q (a_qᵀ ⊗ I)   −ω_q (ξ_qᵀ ⊗ Z)]` |
| `P` (`2D² × 2D²`) | `diag(𝔸, I)` |
| `G_p` (`2D² × D`) | `[b_p ⊗ I; b_p ⊗ I]` |

The deformation gradient appears twice (`R = 2D²`) because the damage `d_q` scales only
the stress part, not the control part. `𝔸` of the elastic update `S = S_N + C : ΔE`:

- `Linear Strain`: `𝔸_(ij)(kl) = C_ijkl`
- otherwise: `𝔸_(ij)(kl) = δ_ik S_lj + Σ_(a,m) F_ia C_ajml F_km` (geometric and material part)

`C` comes from `point_stress_tangent` of the law, rotated into the global axes,
`C_ijkl = R_ai R_bj R_ck R_dl C'_abcd` (`R` rotates into the material axes).
`tangent_buffer(Val(D))`, `tangent_fields(material)` and
`compute_tangent!(tangent, fields, i)` provide the tangent; `tangent_available(material)`
is true for a single material part with a law per point, with or without orientation.

### Bond-associated correspondence (implemented)

Every bond `q` of a node is a point (`BondPoint(i, q)`); the laws are the same, with
`bond_law_fields` (Plastic stores its history in bond fields). `Bond_Associated_Correspondence.compute_model`
does one threaded pass per node, `compute_node!`:

1. `bond_stresses!`: per bond the deformation gradient
   `F_q = F̄ + (y_q − F̄ ξ_q) ξ_qᵀ/L_q²` (`F̄`: mean of the weighted deformation gradients
   of both nodes), Green-Lagrange strain, laws, and the stress integral
   `S = Σ_q V_j ω_q d_q (1/(2m_i) + 1/(2m_j)) F_q σ_q (I − ξ_q ξ_qᵀ/L_q²)`
2. `bond_forces!`: `t_q = S w_q + d_q ω_q/(m_i L_q²) F_q σ_q ξ_q` (`w_q`: Lagrangian
   gradient weights); zero for broken bonds

A tangent is not implemented yet. UMAT and VUMAT abort for bond-associated materials (as
before).

!!! note "Shear strain of bond-associated Elastic"
    Before, bond-associated Correspondence Elastic multiplied the Hooke matrix (engineering
    shear) with the tensor shear strain, i.e. with half the shear stiffness. It now uses
    the law of the point based formulation, `2 ε_12`.

## Linear models

A tangent is constant only if **all** of these hold:

1. the law is linear (`C_T = C`),
2. the kinematics is linearized (bond direction and strain from the reference
   configuration),
3. the bonds do not change (damage changes values, not the pattern; then only elements
   with `Update[i] = true` are recomputed).

PeriLab's elastic models are geometrically nonlinear by default (deformed bond direction
and length), so a linear material alone does not give a constant tangent.

- Linearized kinematics is a property of the formulation and applies to **both** paths;
  forces and tangent always belong to the same kinematics.
- `constant_tangent(model)` (not implemented yet) is true for a linear law with linearized
  kinematics. Solvers use it: static and Newmark assemble and factorize once, model
  reduction requires it.
- No separate model code for linear elasticity: a linear law simply returns `C`.
- The explicit path does not gain from it: `K u` of the assembled matrix is more
  expensive than the point sum (the rows of `K` reach two neighborhoods).

## Rules for nonlinear models

- Forces and tangent are evaluated in **the same state** (same `NP1` fields, same trial
  values of the history variables).
- The tangent is the **algorithmic** tangent of the update used for the forces, otherwise
  Newton loses quadratic convergence.
- History variables are written to `NP1` only; they become `N` after a converged step.
  A failed step is reset by `Data_Manager.reset_NP1()`.
- Bond damage is frozen within a step: `d_q` enters the tangent with its current value,
  in the distribution weights and wherever the model itself reads it (dilatation, weighted
  volume, shape tensor). The derivative `∂d_q/∂u` of the damage evolution is not part of
  the tangent. A broken bond keeps its entries in the sparsity pattern with value zero, so
  damage changes values, never the pattern.

## Readability rules

- Names are spelled out: `bond_stiffness`, not `Kb`; `deformed_bond_length`, not `dbl`.
  Mathematical symbols only inside short kernels whose docstring names them.
- A function does one thing and fits on one screen (guideline: ≤ 40 lines). A function
  that loads fields does not compute; a function that computes does not load fields.
- No flag arguments or type flags that switch between two behaviors; write two functions.
- Every exported function has a docstring with the formula it implements.
- Field access goes through `model_fields`; kernels get arrays, not `Data_Manager`.

## Testing

| Test | Checks |
|---|---|
| tangent vs. finite differences | `compute_tangent!` against central differences of `bond_forces!`, random bond displacements, 2D (plane stress, plane strain) and 3D, one broken bond; for integration point elements once per formulation, run for every law |
| point path unchanged | existing unit and fullscale tests pass without new reference files |
| assembled matrix | `K u` equals the force densities of `compute_model` + distribution for a model with `constant_tangent` |
| threads | same results with `julia -t 1` and `-t 4` |

A model without the finite difference test is not finished.

Helpers in `test/unit_tests/Models/Material/tangent_test_helpers.jl`:

- `bond_element_setup(dof, number_of_neighbors)`: one point with random bonds in
  `Data_Manager`, the first bond broken
- `set_bond_displacements!(undeformed_bond, η)`: deformed bonds `ξ + η`
- `numerical_bond_tangent(forces, η)`: central differences of `forces(η)`
- `tangent_matrix(tangent)`: dense `K_qp` of an `ElementTangent`

Example (`ut_PD_Solid_Elastic.jl`):

```julia
function forces(η)
    set_bond_displacements!(undeformed_bond, η)
    fields = PDE.model_fields(material.model, material)
    PDE.bond_forces!(fields.bond_force[1], material.model, fields, 1)
    return copy(fields.bond_force[1])
end
forces(η)
PDE.compute_tangent!(tangent, material.model, fields, 1)
@test isapprox(tangent_matrix(tangent), numerical_bond_tangent(forces, η); rtol = 1e-6)
```

## Performance

`benchmark/bond_element_forces.jl` times `compute_model` on a 3D lattice (40³ points,
horizon 3.015 Δx, 7.15 million bonds), minimum of 20 runs, against `main` before this
change:

| Model | Threads | before | now |
|---|---|---|---|
| Bond-based Elastic | 1 | 33.1 ms | 24.1 ms |
| PD Solid Elastic | 1 | 67.4 ms | 56.4 ms |
| Bond-based Elastic | 4 | 31.8 ms | 18.2 ms |
| PD Solid Elastic | 4 | 39.4 ms | 16.8 ms |
| Correspondence Elastic, global control | 1 | 54.2 ms | 41.9 ms |
| Correspondence Elastic, global control | 4 | 53.6 ms | 19.9 ms |

The correspondence times do not contain the deformation gradient of the pre-calculation
(about 20 ms with one thread, serial); compare correspondence with the other models only
with it.

The gain comes from one pass per point (weighted volume, dilatation and bond forces of a
point are computed together, no intermediate bond fields) and from threading the
bond-based loop, which was serial before (including the separate pass that multiplied
by Young's modulus). Correspondence computes strain, stress and bond forces (with the
control forces) of a point in one threaded pass instead of serial passes over all nodes
and two over all bonds.

Smaller lattice (20³ points, 0.82 million bonds), `compute_model` incl. allocations per
call, against `main`:

| Model | Threads | `main` | now | `main` bytes | now bytes |
|---|---|---|---|---|---|
| Bond-based Elastic | 1 | 2.73 ms | 2.27 ms | 0 | 0 |
| PD Solid Elastic | 1 | 7.01 ms | 5.41 ms | 0 | 0 |
| Correspondence Elastic | 1 | 5.21 ms | 4.23 ms | 0 | 0 |
| Correspondence Elastic + Plastic | 1 | 6.32 ms | 4.61 ms | 640000 | 0 |
| Bond-associated Elastic | 1 | 55.7 ms | 51.7 ms | 512256 | 0 |
| Bond-associated Elastic | 4 | 56.5 ms | 18.4 ms | 512256 | 448 |

UMAT and VUMAT compute without allocations as well. With more than one thread, every
`@batch` loop allocates a few hundred bytes per call, independent of the number of nodes
(Polyester boxes captured objects that are not strided arrays).

### Allocation-free field bundles

- Load fields with concrete type assertions (`::Vector{Float64}`, `::Array{Float64,3}`,
  `::BondVectorState{Float64,D}`) behind a function barrier on `Val(D)` (`with_dof`).
- Fields that exist only with some options are wrapped in a concrete type
  (`Optional{T}`), not stored as `Union{Nothing,T}` in a `NamedTuple`.
- Small `SMatrix` helpers called per bond are `@inline`: otherwise their arguments and
  results go through memory (the bond deformation gradient took twice as long).

!!! warning "`Val(D)` in `@batch` loops"
    `@batch` passes the static parameter `D` of the enclosing function as a value; a
    `Val(D)` inside the loop body then dispatches in every iteration (the zero energy
    stiffness took 126 ms instead of 1.3 ms with 4 threads). Create `dimension = Val(D)`
    before the loop and pass `dimension`.

## Approaches considered

| Approach | Trade-off | Decision |
|---|---|---|
| Two functions per model (`bond_forces!`, `compute_tangent!`) | each function does one thing; kinematics written per model | **bond elements** |
| Formulation × law | new laws are two small functions; more types, dispatch on two | **integration point elements** |
| One kernel with optional tangent (response struct, `Val` flag) | one pass; large functions with branches and type parameters | rejected (previous `element_structure`) |
| `K_e` only, `f = K_e u` | see [Why not `f = K u` only](#Why-not-f-K-u-only) | rejected |

## Order of implementation

1. ✓ Start the branch again from `main`.
2. ✓ `ElementTangent`, dense test matrix, finite difference helper.
3. ✓ Bond-based Elastic, then PD Solid Elastic (bond elements).
4. Matrix consumer: assembly of `ElementTangent` into the CSR values with the
   distribution weights; static solver against the point path.
5. ✓ Correspondence formulation (forces and control per point, tangent with `F`).
   ✓ Material law interface per point with Correspondence Elastic, orientations.
   ✓ Plastic, UMAT, VUMAT as laws per point.
   ✓ Bond-associated correspondence on the same laws (tangent open).
6. IGA-PD formulation (control points as degrees of freedom), from the `IGA_PD` prototypes.
7. Split into PeriLab and licensed modules.
8. ✓ Add this page to `docs/make.jl` under *Development*.

## Open points

- **GPU**: whether `compute_tangent!` must run inside a GPU kernel (then `ElementTangent`
  needs fixed size `isbits` storage). The design above is host only.
- **Geometric stiffness** of large deformations for integration point elements (an extra
  term `∂G/∂u : σ`, needed by the shell); interface to be added with the first nonlinear
  formulation.
- **IGA-PD degrees of freedom and mass**: control point forces and the mass matrix of the
  control points in the explicit path.
- **Matrix-free `K u`** for `Matrix_Verlet` without an assembled matrix.
- **Licensing split** (step 7).
- **Bond-associated tangent**: per bond point; the integral couples all bonds of a node.
- **Dependent elastic moduli**: Correspondence Elastic reads the Hooke matrix of the
  initialization; tables over node fields do not update it (point and bond-associated).
