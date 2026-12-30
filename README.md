<!--
SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>

SPDX-License-Identifier: BSD-3-Clause
-->

# `PeriLab` - Peridynamic Laboratory

[docs-dev-img]: https://img.shields.io/badge/docs-dev-blue.svg
[docs-dev-url]: https://perihub.github.io/PeriLab.jl/dev

[docs-stable-img]: https://img.shields.io/badge/docs-stable-blue.svg
[docs-stable-url]: https://perihub.github.io/PeriLab.jl/stable

[ci-img]: https://github.com/perihub/PeriLab.jl/actions/workflows/CI.yml/badge.svg
[ci-url]: https://github.com/perihub/PeriLab.jl/actions/workflows/CI.yml

[cov-img]: https://codecov.io/gh/perihub/PeriLab.jl/branch/main/graph/badge.svg
[cov-url]: https://codecov.io/gh/perihub/PeriLab.jl

[aqua-img]: https://raw.githubusercontent.com/JuliaTesting/Aqua.jl/master/badge.svg
[aqua-url]: https://github.com/JuliaTesting/Aqua.jl

[sciml-img]: https://img.shields.io/static/v1?label=code%20style&message=SciML&color=9558b2&labelColor=389826
[sciml-url]: https://github.com/SciML/SciMLStyle

[doi-img]: https://zenodo.org/badge/DOI/10.1016/j.softx.2024.101700.svg
[doi-url]: https://doi.org/10.1016/j.softx.2024.101700

[release-img]: https://img.shields.io/github/v/release/PeriHub/PeriLab.jl
[release-url]: https://github.com/PeriHub/PeriLab.jl/releases

[docker-img]: https://img.shields.io/docker/pulls/perihub/perilab
[docker-url]: https://hub.docker.com/r/perihub/perilab

[license-img]: https://img.shields.io/badge/License-BSD-blue.svg
[license-url]: https://github.com/PeriHub/PeriLab.jl/blob/main/LICENSE.md

[youtube-img]: https://img.shields.io/badge/YouTube-PeriHub-red?logo=youtube
[youtube-url]: https://www.youtube.com/@PeriHub

[hirse-img]: https://img.shields.io/badge/Promo-8db427?label=HiRSE&labelColor=005aa0
[hirse-url]: https://www.helmholtz-hirse.de/promo.html

| **Documentation** | **Build Status** |  **Quality** |
|:----:|:----:|:----:|
| [![][docs-stable-img]][docs-stable-url] [![][docs-dev-img]][docs-dev-url] | [![][ci-img]][ci-url] [![][cov-img]][cov-url] | [![][aqua-img]][aqua-url] [![][sciml-img]][sciml-url] |
| **Deployment** | **License** | **Socials** |
| [![][release-img]][release-url]  [![][docker-img]][docker-url] | [![][license-img]][license-url] [![][doi-img]][doi-url] | [![][youtube-img]][youtube-url] [![][hirse-img]][hirse-url] |

`PeriLab` is a Julia package for peridynamic simulations: fracture, contact, thermal and
multi-physics problems, and additive manufacturing processes, from a laptop to an MPI cluster.

> **Prefer a graphical interface?** [PeriHub](https://github.com/PeriHub/PeriHub) runs PeriLab from
> the browser: set up a model, start the simulation and analyse the results in 3D, without writing
> an input deck. **[Try it in your browser](https://perihub.nimbus-extern.dlr.de)**, no installation or account needed for small models. See [PeriHub](#perihub-perilab-in-the-browser). On Windows,
> [PeriHub Desktop](#perihub-desktop-for-windows) brings both as one app, without Docker or a
> server.

<!-- Gallery: GIFs uploaded to GitHub (github.com/user-attachments, not in the repository and the
package download), rendered with assets/render_gif.py (< 3 MB each); the command for each tile is
in the docstring of the script. Planned: model reduction, MPI scaling plot. -->
<table align="center">
  <tr>
    <td align="center" colspan="2">
      <img src="https://github.com/user-attachments/assets/69d1bc36-33d6-4ecd-9624-ade9a068c41a" width="640"><br>
      <b>Dynamic crack branching</b> in a pre-cracked glass plate (Ha &amp; Bobaru 2010): the crack
      branches without any crack tracking or branching criterion (<a href="examples/Crack_branching">example</a>)
    </td>
  </tr>
  <tr>
    <td align="center" width="50%">
      <img src="https://github.com/user-attachments/assets/d92dc262-fee0-4f08-bccc-b3ee58528ff6" width="100%"><br>
      <b>Impact and contact</b>: a steel projectile hits the edge of a glass plate, cracks branch from the impact zone
      (<a href="examples/Impact_branching">example</a>)
    </td>
    <td align="center" width="50%">
      <img src="https://github.com/user-attachments/assets/53e6a00d-b549-4f38-ba2d-5e235d87b43a" width="100%"><br>
      <b>FEM/PD coupling</b>: the load enters through finite elements (gray), the crack grows in the peridynamic region
      (<a href="examples/Crack_branching_coupled">example</a>)
    </td>
  </tr>
  <tr>
    <td align="center" width="50%">
      <img src="https://github.com/user-attachments/assets/7afc9073-d3d7-4a49-a009-2036ce0eab22" width="100%"><br>
      <b>Multiphysics</b>: thermal shock of a quenched ceramic plate, heat conduction, thermal expansion and damage coupled
      (<a href="examples/Thermal_shock">example</a>)
    </td>
    <td align="center" width="50%">
      <img src="https://github.com/user-attachments/assets/48aa3005-1606-4635-933c-a41c8e299eaa" width="100%"><br>
      <b>Additive manufacturing</b>: a Benchy printed from G-code, temperature during deposition
      (<a href="https://www.youtube.com/watch?v=J55n2xWJosA">video</a>)
    </td>
  </tr>
</table>

**Rotate and play these and other results in 3D:** [PeriLab-Results](https://perilab-results.nimbus-extern.dlr.de)

More videos on the [PeriHub YouTube channel](https://www.youtube.com/@PeriHub):
[damage](https://www.youtube.com/watch?v=ClV2ojQPrFM),
[contact](https://www.youtube.com/watch?v=qj7xGgmjEdE),
[multiphysics](https://www.youtube.com/watch?v=byhz-_RW0Lw).

## Overview
- [Features](#features)
- [PeriHub: PeriLab in the browser](#perihub-perilab-in-the-browser)
   - [PeriHub Desktop for Windows](#perihub-desktop-for-windows)
- [Installation](#installation)
   - [Getting started](#getting-started)
   - [A minimal input deck](#a-minimal-input-deck)
   - [Parallel processing (MPI and threads)](#parallel-processing-mpi-and-threads)
   - [Docker](#docker)
- [Related projects](#related-projects)
- [Documentation and examples](#documentation-and-examples)
- [Contributing](#contributing)
- [Questions](#questions)
- [Licensing](#licensing)
- [How to cite](#how-to-cite)
- [Acknowledgments](#acknowledgments)

## Features

**Formulations and models**
- 🔗 Bond-based, bond-associated, ordinary and non-ordinary (correspondence) state-based peridynamics
- 🧱 Material models: elastic, plastic and more; Abaqus UMAT, VUMAT and HETVAL subroutines usable as models
- 💥 Damage models: critical stretch, energy based criteria; crack propagation and delamination
- 🧩 Modular architecture: own material and damage models plug in through a template and register call

**Physics**
- 👊 Contact between bodies with several contact conditions
- 🔥 Thermal models: heat transfer, thermal expansion, HETVAL
- 🖨️ Additive manufacturing from G-code, KUKA robot or Sinumerik NC programs, including residual stresses and sag with a static thermo-mechanical solver
- 💧 Degradation: corrosion and thermal decomposition
- 🧲 Multiphysics: combine material, thermal, damage and degradation models in one simulation

**Solvers**
- 🧮 Explicit `Verlet`, `Static`, `Newmark` and matrix-based solvers; switch between them in multistep simulations
- 🛟 A `Fallback` solver takes over steps the main solver cannot compute
- 📉 Guyan and (multi-level) Craig-Bampton model reduction of linear regions
- 🤝 FEM/PD coupling (Arlequin)
- 📐 Surface correction, e.g. volume correction

**Performance**
- ⚡ MPI and multithreading, from a laptop to HPC clusters
- 🚀 NVIDIA GPUs (CUDA) for the matrix-based solvers, with the licensed matrix elements

**Input / output and tooling**
- 📁 Exodus II input and output, CSV export, Abaqus and Gmsh mesh import
- 🔪 Bond filters to cut bonds along planes or disks
- ✅ Validated input: every key is declared with type, default and range; all problems in a deck are reported at once before the run. `PeriLab --json_schema` writes a JSON Schema for editor completion
- 🌐 REST API to run and validate simulations, e.g. for the [PeriHub](https://github.com/PeriHub/PeriHub) web framework

## PeriHub: PeriLab in the browser

<a href="https://github.com/PeriHub/PeriHub"><img src="https://github.com/PeriHub/PeriHub/raw/main/docs/assets/images/PeriHub_demo.png" width="100%" alt="PeriHub: model setup on the left, simulation results on the right"></a>

[PeriHub](https://github.com/PeriHub/PeriHub) is the web application for PeriLab. It generates
the mesh and the input deck and runs the simulation on PeriLab:

- Start from a built-in model and adjust its parameters with a live geometry preview
- Define own models in YAML or Python
- Analyse results in a 3D viewer, as plots and with crack analysis
- Share models and materials in a team, with user accounts and OAuth2/OIDC login
- Use the bundled PeriLab container or an external PeriLab server

With Docker Compose installed:

```sh
git clone https://github.com/PeriHub/PeriHub.git
cd PeriHub
cp .env.example .env   # then fill in SESSION_SECRET
docker compose up -d   # open http://localhost:8080
```

More in the [PeriHub user guide](https://perihub.github.io/PeriHub/) and the
[video tutorials](https://www.youtube.com/@PeriHub).

### PeriHub Desktop for Windows

[PeriHub Desktop](https://github.com/PeriHub/desktop) packages PeriHub and the PeriLab solver as a
Windows app: no Docker, no server. Download the installer of the current beta from the
[release page](https://github.com/PeriHub/desktop/releases).

PeriHub and PeriHub Desktop are distributed under the Sustainable Use License, not under PeriLab's
BSD-3-Clause license.

## Installation

`PeriLab` requires Julia 1.12 or newer and is installed as an app:

```julia
using Pkg
Pkg.Apps.add("PeriLab")
```

>Note: Binaries for Windows and Linux with Julia included are on the [release page](https://github.com/PeriHub/PeriLab.jl/releases).

### Getting started

```sh
PeriLab -e                                   # pick an example and copy it to ./examples
PeriLab --dry_run examples/DCB/DCBmodel.yaml # check the deck, estimate runtime and file size
PeriLab examples/DCB/DCBmodel.yaml
```

Results are written as Exodus files and can be viewed with [ParaView](https://www.paraview.org).

### A minimal input deck

A steel plate, fixed on the left and pulled on the right until it breaks. `plate.txt` lists the
nodes with the header `x y block_id volume`:

```yaml
PeriLab:
  Discretization:
    Type: Text File
    Input Mesh File: plate.txt
    Node Sets:
      Left: x < 0.25
      Right: x > 9.65
  Models:
    Material Models:
      Steel:
        Material Model: PD Solid Elastic
        Symmetry: isotropic plane stress
        Young's Modulus: 210000.0
        Poisson's Ratio: 0.3
    Damage Models:
      Damage:
        Damage Model: Critical Stretch
        Critical Value: 0.01
  Blocks:
    Plate:
      Block ID: 1
      Material Model: Steel
      Damage Model: Damage
      Density: 7.85e-9
      Horizon: 0.301
  Boundary Conditions:
    Fix:
      Type: Dirichlet
      Variable: Displacements
      Node Set: Left
      Coordinate: x
      Value: 0.0
    Pull:
      Type: Dirichlet
      Variable: Displacements
      Node Set: Right
      Coordinate: x
      Value: 100.0*t
  Solver:
    Initial Time: 0.0
    Final Time: 1.0e-3
    Material Models: true
    Damage Models: true
    Verlet:
      Safety Factor: 0.9
  Outputs:
    Output1:
      Output Filename: plate
      Output File Type: Exodus
      Number of Output Steps: 50
      Output Variables:
        Displacements: true
        Damage: true
```

Every key is listed in the [input reference](https://perihub.github.io/PeriLab.jl/dev/generated/input_sections/).
In Julia, `PeriLab.describe("Solver")` prints the keys of a section or model, and
`PeriLab.describe("Solver"; template = true)` a YAML block to start from.

### Parallel processing (MPI and threads)

Install the MPI launcher once:

```sh
julia -e 'using MPI; MPI.install_mpiexecjl()'
```

Run with two ranks, each pinned to a core:

```sh
mpiexecjl -n 2 -bind-to core julia -e 'using PeriLab' examples/DCB/DCBmodel.yaml
```

For ranks with several threads reserve one core per thread, e.g. 4 ranks with 4 threads each:

```sh
mpiexecjl -n 4 -bind-to core:4 julia -t 4 -e 'using PeriLab' examples/DCB/DCBmodel.yaml
```

Pinning keeps caches and memory local and can shorten runs with many ranks considerably. With
OpenMPI the options are `--bind-to core` and `--map-by slot:PE=4`; with Slurm use
`srun --cpu-bind=cores`. On Windows use [WSL](https://learn.microsoft.com/en-us/windows/wsl/install).
For HPC systems see the [MPI.jl configuration](https://juliaparallel.org/MPI.jl/stable/configuration/#configure_jll_binarys).

### Docker

```sh
docker pull perihub/perilab
docker run -it --rm -v <local_simulation_dir>:/app/simulations perihub/perilab bash
```

## Related projects

- [PeriHub](https://github.com/PeriHub/PeriHub): web application to set up, run and analyse PeriLab simulations
- [PeriHub Desktop](https://github.com/PeriHub/desktop): PeriHub and PeriLab as one Windows app
- [perilab-runner](https://github.com/PeriHub/perilab-runner): run and evaluate simulations and parameter
  sweeps from scripts and AI coding agents, locally, on a PeriLab server or on Slurm clusters (pre-release)
- [Presentations](https://github.com/PeriHub/Presentations): slides of our conference talks

## Documentation and examples

- [Documentation](https://perihub.github.io/PeriLab.jl/), including the lecture
  [Non-local structural mechanics and peridynamics](https://perihub.github.io/PeriLab.jl/dev/lecture/lecture/)
- [Examples](https://github.com/PeriHub/PeriLab.jl/tree/main/examples) in this repository, listed in
  [`examples/examples.yaml`](examples/examples.yaml) and tested in CI; `PeriLab -e` copies one
- Results of many simulations on the [PeriLab-Results service](https://perilab-results.nimbus-extern.dlr.de)
- Planned work: [issues](https://github.com/PeriHub/PeriLab.jl/issues) and [milestones](https://github.com/PeriHub/PeriLab.jl/milestones)

## Contributing

We welcome bug reports, documentation improvements, feature suggestions and code. See the
[Contribution Guidelines](CONTRIBUTING.md). To work on the source:

```sh
git clone https://github.com/PeriHub/PeriLab.jl
cd PeriLab.jl
julia            # then press ] and run: app dev .
PeriLab examples/DCB/DCBmodel.yaml
```

## Questions

Open a [discussion](https://github.com/PeriHub/PeriLab.jl/discussions) or contact the authors.

## Licensing

PeriLab is licensed under the [BSD-3-Clause license](LICENSE.md): it can be used, modified and
redistributed, also commercially, as long as the copyright notice is kept.

Some models (e.g. for additive manufacturing) are distributed as licensed modules through the
PeriHub license server; they are not part of this repository and require a license key. For
commercial licenses and licensed modules contact jan-timo.hesse@dlr.de.

Images in the documentation and the logos are licensed under CC-BY-NC-ND-3.0-DE (see the
`.license` files); the DLR logo is a trademark of DLR. Third-party
dependencies and bundled binaries keep their own licenses (e.g. Gmsh under the GPL).

## How to cite

Please cite the [PeriLab paper](https://doi.org/10.1016/j.softx.2024.101700) (GitHub's
*Cite this repository* button gives the reference from [`CITATION.cff`](CITATION.cff)).
Updates exist for [v1.3.6](https://doi.org/10.1016/j.softx.2025.102168) and
[v2.0](https://doi.org/10.1016/j.softx.2026.102644).

## Acknowledgments

Funding information is in [ACKNOWLEDGEMENTS.md](ACKNOWLEDGEMENTS.md).

**Partners**

<p>
  <a href="http://www.dlr.de/sy"><img src="https://raw.githubusercontent.com/PeriHub/PeriLab.jl/main/assets/dlr.jpg" height="60" title="German Aerospace Center"></a>
  &nbsp;
  <a href="http://www.h2.de"><img src="https://upload.wikimedia.org/wikipedia/commons/thumb/5/5c/Logo_h2.svg/1280px-Logo_h2.svg.png" height="60" title="Magdeburg-Stendal University of Applied Sciences"></a>
  &nbsp;
  <a href="http://www.ovgu.de"><img src="https://www.cd.ovgu.de/cd_media/CD_OVGU/Downloads/Logo_jpg_png_svg_EPS_pdf/Logodownload/OVGU_Logo-download-1-p-1960.jpeg" height="60" title="Otto von Guericke University Magdeburg"></a>
  &nbsp;
  <a href="https://www.swms.de"><img src="https://cdn.chimpify.net/5b34fb88a8587269268b457d/2018/07/SWMS_logo.png" height="60" title="SWMS Systemtechnik Ingenieurgesellschaft mbH"></a>
</p>

**Authors**

- [Prof. Dr.-Ing. Christian Willberg](mailto:christian.willberg@h2.de) ([ORCID](https://orcid.org/0000-0003-2433-9183))
- [M.Sc. Jan-Timo Hesse](mailto:jan-timo.hesse@dlr.de) ([ORCID](https://orcid.org/0000-0002-3006-1520))
