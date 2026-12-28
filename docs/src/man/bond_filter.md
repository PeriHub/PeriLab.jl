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

The normal ``\mathbf{n}`` rotates with the material: each end of a bond uses the rotation
``\mathbf{R}`` of its node (polar decomposition ``\mathbf{F} = \mathbf{R}\mathbf{U}`` of the deformation gradient
of its intact bonds), so that a rigid rotation gives no contact force. The bond pushes if

```math
(\boldsymbol{\xi} + \boldsymbol{\eta}) \cdot \mathbf{R}\mathbf{n} - \boldsymbol{\xi} \cdot \mathbf{n} < 0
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
