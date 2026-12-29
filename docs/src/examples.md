# Examples

All examples are in the [repository](https://github.com/PeriHub/PeriLab.jl/tree/main/examples). `PeriLab -e` lists them and copies the
one you choose to `./examples`; meshes that a script generates are written at the same time.

```sh
PeriLab -e
PeriLab --dry_run examples/DCB/DCBmodel.yaml   # check the deck, estimate runtime and file size
PeriLab examples/DCB/DCBmodel.yaml
```

The pictures link to [PeriLab-Results](https://perilab-results.nimbus-extern.dlr.de), where the results can be rotated and played in the browser.
To run a simulation without installing anything, use [PeriHub](https://perihub.nimbus-extern.dlr.de).

## Crack branching

A pre-cracked glass plate under sudden tension (Ha & Bobaru 2010). The crack splits in two, without any crack tracking or branching criterion.

[![Crack branching](assets/examples/Crack_branching.webp)](https://perilab-results.nimbus-extern.dlr.de/models/CrackBranching)

```sh
PeriLab examples/Crack_branching/Crack_branching.yaml
```

[Files](https://github.com/PeriHub/PeriLab.jl/tree/main/examples/Crack_branching) | [Result in 3D](https://perilab-results.nimbus-extern.dlr.de/models/CrackBranching)

## Crack branching with FEM/PD coupling

Particles around the crack, finite elements for the rest, coupled with the Arlequin method. The picture shows a larger plate than the example.

[![Crack branching with FEM/PD coupling](assets/examples/Crack_branching_coupled.webp)](https://perilab-results.nimbus-extern.dlr.de/models/FemPd)

```sh
PeriLab examples/Crack_branching_coupled/Crack_branching_coupled.yaml
```

[Files](https://github.com/PeriHub/PeriLab.jl/tree/main/examples/Crack_branching_coupled) | [Result in 3D](https://perilab-results.nimbus-extern.dlr.de/models/FemPd)

## Thermal shock

A hot ceramic plate is quenched. Heat flow, thermal expansion and damage are computed together.

[![Thermal shock](assets/examples/Thermal_shock.webp)](https://perilab-results.nimbus-extern.dlr.de/models/ThermalShock)

```sh
PeriLab examples/Thermal_shock/Thermal_shock.yaml
```

[Files](https://github.com/PeriHub/PeriLab.jl/tree/main/examples/Thermal_shock) | [Result in 3D](https://perilab-results.nimbus-extern.dlr.de/models/ThermalShock)

## Dogbone

Tensile specimen, with further decks for plastic material and the static solver. The result shown is from an older run and can differ from the current example.

[![Dogbone](assets/examples/Dogbone.webp)](https://perilab-results.nimbus-extern.dlr.de/models/Dogbone)

```sh
PeriLab examples/Dogbone/Dogbone.yaml
```

[Files](https://github.com/PeriHub/PeriLab.jl/tree/main/examples/Dogbone) | [Result in 3D](https://perilab-results.nimbus-extern.dlr.de/models/Dogbone)

## Fragmenting cylinder

An expanding cylinder breaks into pieces. The result shown is from an older run and can differ from the current example.

[![Fragmenting cylinder](assets/examples/Fragmenting_cylinder.webp)](https://perilab-results.nimbus-extern.dlr.de/models/FragmentingCylinder)

```sh
PeriLab examples/Fragmenting_cylinder/Fragmenting_cylinder.yaml
```

[Files](https://github.com/PeriHub/PeriLab.jl/tree/main/examples/Fragmenting_cylinder) | [Result in 3D](https://perilab-results.nimbus-extern.dlr.de/models/FragmentingCylinder)

## Fiber composite (RVE)

Representative volume element with the mesh imported from Abaqus. The result shown is from an older run and can differ from the current example.

[![Fiber composite (RVE)](assets/examples/RVE.webp)](https://perilab-results.nimbus-extern.dlr.de/models/RVE)

```sh
PeriLab examples/RVE/RVE_abaqus.yaml
```

[Files](https://github.com/PeriHub/PeriLab.jl/tree/main/examples/RVE) | [Result in 3D](https://perilab-results.nimbus-extern.dlr.de/models/RVE)

## Additive manufacturing

A tensile bar is printed from G-code, thermal process only. Needs the licensed additive manufacturing module. The picture shows a similar bar that is printed and then pulled until it breaks, as a [multistep simulation](man/solver/solver.md#Multistep-Solver).

[![Printed and broken tensile bar](assets/examples/Print_pull.webp)](https://perilab-results.nimbus-extern.dlr.de/models/PrintPull)

```sh
PeriLab examples/Additive/Zugstab.yaml
```

[Files](https://github.com/PeriHub/PeriLab.jl/tree/main/examples/Additive) | [Print and pull in 3D](https://perilab-results.nimbus-extern.dlr.de/models/PrintPull) | [Printed 3DBenchy in 3D](https://perilab-results.nimbus-extern.dlr.de/models/Benchy)

## More examples

| Example | Deck | Shows |
|:--------|:-----|:------|
| [Compact_Tension](https://github.com/PeriHub/PeriLab.jl/tree/main/examples/Compact_Tension) | `CompactTension.yaml` | Crack growth in a compact tension specimen |
| [DCB](https://github.com/PeriHub/PeriLab.jl/tree/main/examples/DCB) | `DCBmodel.yaml` | Double cantilever beam fracture |
| [ENFmodel](https://github.com/PeriHub/PeriLab.jl/tree/main/examples/ENFmodel) | `ENFmodel.yaml` | End-notched flexure test, mode II delamination |
| [Impact_branching](https://github.com/PeriHub/PeriLab.jl/tree/main/examples/Impact_branching) | `Impact_branching.yaml` | Edge-on impact of a steel projectile on a glass plate |
| [Disk_impact](https://github.com/PeriHub/PeriLab.jl/tree/main/examples/Disk_impact) | `Disk_impact.yaml` | Steel sphere perforating a brittle disk (3D, contact) |
| [Contact](https://github.com/PeriHub/PeriLab.jl/tree/main/examples/Contact) | `Contact.yaml` | Penalty contact between two bodies |
| [unified_bond_based](https://github.com/PeriHub/PeriLab.jl/tree/main/examples/unified_bond_based) | `Double_notch.yaml` | Mixed-mode fracture of a double edge notched plate, unified bond-based model |
| [Undulations](https://github.com/PeriHub/PeriLab.jl/tree/main/examples/Undulations) | `Smetana.yaml` | Composite laminate with fiber undulations |
| [Correspondence_Elastic_Plastic](https://github.com/PeriHub/PeriLab.jl/tree/main/examples/Correspondence_Elastic_Plastic) | `correspondence_elastic_plastic.yaml` | Correspondence elastoplastic material |
| [Umat](https://github.com/PeriHub/PeriLab.jl/tree/main/examples/Umat) | `umat.yaml` | User-defined material via compiled Fortran UMAT/VUMAT |
| [Hetval](https://github.com/PeriHub/PeriLab.jl/tree/main/examples/Hetval) | `hetval.yaml` | Temperature-dependent heat flux via a compiled HETVAL library |
| [Abaqus](https://github.com/PeriHub/PeriLab.jl/tree/main/examples/Abaqus) | `Abaqus.yaml` | Abaqus INP mesh import |
| [Gmsh](https://github.com/PeriHub/PeriLab.jl/tree/main/examples/Gmsh) | `gmsh_2D.yaml` | Gmsh .msh import for 2D/3D elastic plates |
| [FEM_Bar](https://github.com/PeriHub/PeriLab.jl/tree/main/examples/FEM_Bar) | `FEM_p1_2d.yaml` | FEM bar, standalone and coupled with peridynamics |
| [FEM_plate](https://github.com/PeriHub/PeriLab.jl/tree/main/examples/FEM_plate) | `FEM_plate.yaml` | FEM plate |
| [Logo](https://github.com/PeriHub/PeriLab.jl/tree/main/examples/Logo) | `PeriLab.yaml` | PeriLab lettering, fracture |
| [Small](https://github.com/PeriHub/PeriLab.jl/tree/main/examples/Small) | `Input.yaml` | Minimal deck with a few nodes |

`PeriLab -e` also offers small cases from the test suite.
