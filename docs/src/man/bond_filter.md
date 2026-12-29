# Bond-Filters

## Rectangular Plane

A rectangle in a plane given by its normal; bonds crossing it are cut.

![Discretization_BondFilters_RectangularPlane](../assets/Discretization_BondFilters_RectangularPlane.png)

The yaml definition looks like this

```yaml
Bond Filters:
  bf_1:
    Bottom Length: 2.0
    Bottom Unit Vector X: 1.0
    Bottom Unit Vector Y: 0.0
    Bottom Unit Vector Z: 0.0
    Lower Left Corner X: -0.5
    Lower Left Corner Y: 0.0
    Lower Left Corner Z: -1.0
    Normal X: 0.0
    Normal Y: 1.0
    Normal Z: 0.0
    Side Length: 2.0
    Type: Rectangular_Plane
```

## Disk

A disk given by its center, normal and radius; bonds crossing it are cut.

## Contact

With `Allow Contact: true` the bonds crossing the filter are not removed. They are broken for the
material and count as damaged, but push their nodes apart along the filter normal while the two sides
approach each other. The stiffness is the one of a bond-based material of the block, scaled by the
`Contact Stiffness Factor`.

The normal ``\mathbf{n}`` follows the deformed crack face: each end of a bond uses the deformation
gradient ``\mathbf{F}`` of the intact bonds of its node,

```math
\mathbf{m} = \frac{\mathbf{F}^{-T}\mathbf{n}}{|\mathbf{F}^{-T}\mathbf{n}|}
```

so that neither a rigid rotation nor a shear along the crack gives a contact force. The overlap of the
faces is measured at the bond ``p`` to the nearest node on the other side. All contact bonds of the node
push if

```math
(\boldsymbol{\xi}_p + \boldsymbol{\eta}_p) \cdot \mathbf{m} - \boldsymbol{\xi}_p \cdot \mathbf{n} < 0
```

The deformation gradient is computed for all material models; `Shape Tensor` and
`Deformation Gradient` are switched on automatically. An end whose node has too few intact bonds for a
deformation gradient is skipped, the other end then pushes with its half of the stiffness. PeriLab
warns if there are such nodes at the start, e.g. in a 3D mesh with one layer of nodes, which has no
contact at all.

Limitations:

- The bond pairs are fixed at the start. Sliding by much more than one node spacing is only valid for
  nearly flat faces.
- There is no friction.
- Cracks that form during the simulation get no contact. Use a [contact model](models/contact.md) for them.

## Keys

Both filters are entries of `Bond Filters` in the `Discretization` section:

```@eval
using PeriLab, Markdown
Markdown.parse(PeriLab.parameter_table("Discretization → Bond Filters"))
```
