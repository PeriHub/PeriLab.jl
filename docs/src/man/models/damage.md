# Damage Models

Every damage model entry accepts these shared keys:

```@eval
using PeriLab, Markdown
Markdown.parse(PeriLab.parameter_table("Damage Models"))
```

## Damage index
The damage index $\phi$ of a material point is computed as [BobaruF2016](@cite)
$$\phi = \frac{\int_{\mathcal{H}}(1-\chi\langle\boldsymbol{\xi}\rangle)dV_{\xi}}{\int_{\mathcal{H}}dV_{\xi}}=\frac{\sum^n_{i=1}(1-\chi_i) dV_i}{\sum^n_{i=1} dV_i}$$
with $\chi$ is the bond damage between 0 (broken) and 1 (unbroken), $V$ is the volume and $n$ is the number of neighbors.

## Critical Stretch
The critical value corresponds to the critical stretch for this model, defined in the [theory manual](../../theory/theory_damage.md#Critical-stretch).

```@eval
using PeriLab, Markdown
Markdown.parse(PeriLab.parameter_table("Critical Stretch"))
```

## Critical Energy
The critical value is the critical energy release rate; a bond breaks once its energy exceeds the critical bond energy derived from it, see the [theory manual](../../theory/theory_damage.md#Critical-energy).

```@eval
using PeriLab, Markdown
Markdown.parse(PeriLab.parameter_table("Critical Energy"))
```

## Critical Energy Anisotropic
Like Critical Energy, but with different critical values along the material axes, given in the `Anisotropic Damage` section. The material axes follow the node orientations (`Angles` in the mesh file).

```@eval
using PeriLab, Markdown
Markdown.parse(PeriLab.parameter_table("Critical Energy Anisotropic"))
```

`Anisotropic Damage`:

```@eval
using PeriLab, Markdown
Markdown.parse(PeriLab.parameter_table("Damage Models → Anisotropic Damage"))
```

### Energy Shares

`Bond Criterion: Energy Shares` separates the failure modes of a fibre reinforced ply. The other energy criteria compare the whole bond energy with a critical value that depends on the direction of the bond. Under a load along the fibres every inclined bond then carries fibre energy but is compared with a value close to the small one of the matrix, and the ply splits far below its strength. Here the bond energy $w$ itself is split by the normal stresses $P_{kk}$ in the material axes ($x$ along the fibre)

$$w_k = \tfrac{1}{2}\,\omega\, P_{kk}\,(\mathbf{K}^{-1}\boldsymbol\xi)_k\,\eta_k, \qquad w_s = w - \sum_k w_k,$$

averaged over both points of the bond ($w_s$ is the work of the shear stresses; the work of the zero energy control goes to the axes with the squared direction cosines of the bond). The bond fails completely if

$$\frac{w_x}{w_{xc}} + \frac{w_y}{w_{yc}} + \frac{w_z}{w_{zc}} + \frac{w_s}{w_{sc}} \ge 1.$$

The critical energies grow with the squares of the bond extent, $w_{xc} \propto G_x\,\xi_x^2/\delta^2$ and $w_{yc} \propto G_y\,|\boldsymbol\xi|^2/\delta^2$ (also $z$, shear), scaled such that a crack dissipates $G$. All bonds of a uniformly stressed point along the fibres then fail together, at the strain (2D)

$$\varepsilon_x^2 = \frac{15\pi}{16}\frac{G_x}{E_x\delta}, \qquad \varepsilon_y^2 = \frac{5\pi}{8}\frac{G_y}{E_y\delta}.$$

Shortening normal to the fibres releases only shear energy (closed crack). Shortening along the fibres counts with `Critical Value X Compression` for `Compression: full` and is ignored for `none` and `shear`. The criterion needs a correspondence material with one deformation gradient per point (not `Bond Associated`, no `Horizon Partitions`).

```yaml
Damage Models:
  Ply:
    Damage Model: Critical Energy Anisotropic
    Critical Value: 1.0            # required key, not used by the anisotropic criteria
    Compression: full
    Anisotropic Damage:
      Bond Criterion: Energy Shares
      Critical Value X: 81.5
      Critical Value X Compression: 21.5
      Critical Value Y: 0.277
      Critical Value Shear: 0.788
```

## Interblock Damage

Interlaminar behaviour between different material blocks can be defined using the `Interblock Critical Value` parameter.
If a Bond is crossing a block interface, a user defined critical damage value is applied to the bonds.

As bonds are bidirectional, the critical damage value can be defined for both orientations, for example:

- **Interblock Damage**:
    - Interblock Critical Value 1_2: 0.1
    - Interblock Critical Value 2_1: 0.1

Bonds that aren't crossing a block interface are not affected by the interblock damage model.

![InterBlockDamage](../../assets/InterBlockDamage.svg)


## Local Damping

Silling proposed a local damping to reduce waves induced by cracked bonds in [BobaruF2016](@cite) in (EQ 2.34). This proposed algorithm is introduced in [Material_Basis.jl](https://github.com/PeriHub/PeriLab.jl/blob/main/src/Models/Material/Material_Basis.jl).

The bond force due to damping is computed as

$$\mathbf{t}_{damp}\langle\boldsymbol{\xi}\rangle = \overline{\phi}d c\frac{|\eta_{i}|-|\eta_{i-1}|}{dt v_0}\frac{\eta_i}{|\eta_i|}$$
with the numerical local damping coefficient $d$, the bond stiffness $c$, the rate of bond extension
$$\dot{e}=\frac{|\eta_{i}|-|\eta_{i-1}|}{dt},$$
where $|\eta_{i}|$ and $|\eta_{i-1}|$ the length of the deformed bond vector at iteration step $i$ and $i-1$ and $dt$ is the time increment.

The average damage index between point $i$ and it's neighbor $j$ can be computed as
$$\overline{\phi}=\frac{\phi_i+\phi_j}{2}$$
and using the Young's modulus $E$ and the mass density $\rho$ the dilatation wave speed [PartmannK2024](@cite) as

$$v_0=\sqrt{\frac{E}{\rho}}$$

The damping coefficient $d$ is dimensionless. The damping force of a bond is about $d$ times the bond-based force $c\,\overline{\phi}$ at a strain equal to the ratio of bond extension rate to wave speed, $\dot{e}/v_0$. The stable range depends on the time step (below); $d=0$ switches the damping off. Only bonds with a damaged end are damped.

The damping is explicit: the extension rate comes from the deformed bond lengths of the last two steps (both start at the undeformed length, so the first step sees no motion). It is stable for

$$\frac{d\, c\, \sum_j V_j\, \Delta t}{v_0\, \rho} < 1$$

with the bond-based stiffness $c = E\,k$, the volumes $V_j$ of the neighbors and the time step $\Delta t$ (all bonds fully damaged; with average damage $\overline{\phi}$ the limit is $1/\overline{\phi}$ times larger). PeriLab checks this in the first step and warns with the largest stable coefficient. The limit scales with $1/\Delta t$: halving the time step doubles the stable $d$. Example: 2D plane stress, $E$ = 183700 MPa, $\rho$ = 1.6e-9 t/mm³, $\delta$ = 0.208 mm, $\Delta t$ = 1e-8 s gives $d \lesssim 0.2$.

It is switched on with a `Local Damping` section in the damage model entry:

```@eval
using PeriLab, Markdown
Markdown.parse(PeriLab.parameter_table("Damage Models → Local Damping"))
```
