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

### Bond Deformation
The bond energy is the work of the bond forces along the deformation of the bond, the change of the bond vector. A bond is a line: it can change its length and its direction. A single bond cannot tell whether a change of its direction is a rigid rotation (its whole neighborhood turns with it, no strain) or shear (it turns relative to its neighbors). `Bond Deformation` selects what counts (Critical Energy and Critical Energy Anisotropic):

| Value | Bond deformation | Use |
|---|---|---|
| `full` (default) | deformed minus undeformed bond | small rotations; models without a deformation gradient |
| `no rotation` | the rigid rotation of the node's neighborhood removed: deformed bond minus the rotated undeformed bond | large rotations of loaded parts, e.g. bending arms of DCB or ENF specimens |

With `full`, a loaded part that rotates gains bond energy without any further strain, because its bond forces rotate with it and the rotation counts as bond deformation. Bonds of bending structures then break too early. `no rotation` takes the rotation from the polar decomposition of the node's deformation gradient, the rotation that all its bonds share; changes of direction relative to the neighbors (shear, e.g. the sliding of a mode II crack) still count.

`no rotation` needs a deformation gradient, i.e. a correspondence material in the block; the run stops otherwise. Keep `full` for small rotations (the result is nearly the same and the rotation costs time, in 3D a singular value decomposition per node and step) and for critical values that were calibrated with it. Near a crack tip, where many bonds of a node are broken, its deformation gradient and so the removed rotation are less accurate; a singular deformation gradient removes no rotation.

```yaml
Damage Models:
  Interface:
    Damage Model: Critical Energy
    Critical Value: 100.0
    Bond Deformation: no rotation
```

### Bond Energy
`Bond Energy` selects how the energy of a bond is computed:

| Value | Bond energy | Use |
|---|---|---|
| `end point` (default) | half the product of the current force and deformation | elastic materials; exact for proportional loading only |
| `path` | work of the bond force along the deformation path, integrated from step to step | inelastic materials, unloading |

After yielding, the force no longer grows with the deformation, and `end point` misses part of the work; after unloading, it forgets the dissipated work. `path` counts it. The work is integrated in the frame that rotates with the node if `Bond Deformation: no rotation` is set. Compressed bonds do no work with `Compression: none`; with `Compression: shear` only the part normal to the bond counts.

`path` also changes elastic results: when neighboring bonds break, the force jumps to the remaining bonds, which is not proportional loading. In a correspondence strip with a straight crack, the energy release rate at separation rose from 1.06 to 1.19 (mode I) and from 1.61 to 1.73 (mode II) times the entered value. Keep `end point` for elastic materials and for critical values that were calibrated with it. `path` stores additional bond fields.

### Only Interblock Bonds
With `Only Interblock Bonds: true`, Critical Energy evaluates only the bonds between different blocks, with their `Interblock Critical Value` (see [Interblock Damage](#Interblock-Damage), which it needs). Bonds within a block are skipped and never break, and nodes without a bond to another block are skipped entirely. For a delamination along a block interface, this saves most of the damage cost. A high `Critical Value` within the blocks does the same only as long as no bond reaches it; check that before switching, the results differ once such a bond would break.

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
