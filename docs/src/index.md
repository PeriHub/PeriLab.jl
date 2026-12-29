# PeriLab

Welcome to the PeriLab documentation!

This resource aims to teach you everything you need to know to get up and
running with peridynamic simulations using the PeriLab.jl package.


[![Dynamic crack branching in a glass plate](assets/examples/Crack_branching.webp)](https://perilab-results.nimbus-extern.dlr.de/models/CrackBranching)

*Dynamic crack branching in a glass plate, computed with PeriLab. Click the picture to rotate and play the result.*

- **Try it in your browser**: [PeriHub](https://perihub.nimbus-extern.dlr.de) runs PeriLab without an installation or account (small models)
- **See results in 3D**: [PeriLab-Results](https://perilab-results.nimbus-extern.dlr.de)
- **Run it yourself**: [installation](man/getting_started.md) and [examples](examples.md)

## What is PeriLab.jl?


PeriLab.jl provides a Peridynamics [BobaruF2016](@cite) simulation core based on the material point method (MPM) [BeuthL2012](@cite).

Its design and functionality are similar to those of Peridigm [LittlewoodDJ2023](@cite) and several extensions [WillbergC2019](@cite), [WillbergC2023](@cite), [HesseJA2023](@cite).

!!! tip "PeriLab Project"
    The PeriLab project is built on collaboration and aims to make the world a better place. There is no space here for bullies, racists, or fascists. Groups that actively oppose progress and a better future are not welcome.

## PeriLab.jl and the Peridynamics Ecosystem
Mesh-free particle-based methods are mostly used for the numerical approximation of peridynamics equations. [WillbergC2024](@cite) provides an overview of current Peridynamics software developments. In addition to this, many local research groups are also developing their software. Most of the listed tools are problem-specific or developed by a single person. The most sophisticated software tools are EMU and Peridigm. EMU is not open source; its distribution is restricted by Sandia National Laboratories, so it is not generally available to researchers.

Peridigm is an open-source tool that can be used for large-scale problems. It includes multiple material laws and simple damage models. Peridigm is usable under a BSD license. Development is irregular. It provides multiple ways of model input and provides Paraview readable output. The whole code allows the analysis of large-scale problems. A lot of research has been performed utilizing the software.

```mermaid
sankey-beta
    Installation,Run time,20
    Build time, Run time, 10
    Implementation / Debugging, Run time, 60
    Calculation, Run time,10
    Run time, Installation productive, 0
    Run time, Build time productive, 10
    Run time, Implementation / Debugging productive, 10
    Run time, Calculation productive, 80
```

One challenge, however, remains. How can Peridynamics be widely adopted? Classical continuum mechanics is extensively utilized in the engineering field through the finite element method. There is a multitude of commercial and non-commercial software tools available for this purpose. In the case of Peridynamics, this is not the case. Peridigm as the most advanced one provides an open-source code with many functionalities. However, the implementation effort is substantial, and the installation process is difficult and time-consuming.
To implement the simplest material law you have to edit at least five files. If you add new files and folders in the project you have to deal with cmake scripts and all challenges related to it.

Moreover, the program is only partially maintained. This results in valuable research findings being underutilized, and Peridynamics, as a result, finds limited application outside of specific niche problems. There is a significant need for software that combines functionality, easy installation, and seamless integration.

```mermaid
quadrantChart
    x-axis Low Functionality --> High Functionality
    y-axis Hard to use --> Simple to use
    Peridigm: [0.85, 0.2]
    PeriLab: [0.9, 0.85]
    EMU: [0.95, 0.1]
    PeriPy: [0.2, 0.7]
    Peridynamics.jl: [0.7, 0.6]
    PeriPyDIC: [0.2, 0.6]
    LAMMPS: [0.3, 0.3]
    PeriFlakes: [0.35, 0.4]
    Relation-Based Software: [0.4, 0.25]
    BB_PD: [0.2, 0.50]
    PeriDEM: [0.13, 0.3]
    CabanaPD: [0.5, 0.35]
    MOOSE Peridynamics: [0.6, 0.4]
    NLMech: [0.3, 0.15]
    PeriFast: [0.25, 0.8]
    LS-DYNA: [0.45, 0.65]
```


## Why should I use PeriLab?

**If you already work with peridynamics**

- **All formulations in one code**: bond-based, bond-associated, ordinary and non-ordinary (correspondence) state-based. Compare them on the same mesh with the same input deck.
- **New models without a build system**: a material or damage model is one Julia file that follows a template and registers itself. No C++, no CMake, no recompiling the whole code.
- **Multiphysics in the same run**: mechanics, damage, contact, heat transfer, thermal expansion, degradation and additive manufacturing are combined in the input deck.
- **From laptop to cluster**: the same deck runs serial, with threads, or under MPI.
- **Reproducible input**: every key of the input deck is declared with type, default and range; all problems are reported before the run starts.

**If you come from the finite element method**

- **Use your meshes**: Abaqus and Gmsh meshes are imported; results are written as Exodus II for ParaView.
- **Use your material models**: Abaqus UMAT, VUMAT and HETVAL subroutines work as PeriLab models, and correspondence formulations take classical constitutive laws.
- **Peridynamics only where it is needed**: FEM/PD coupling (Arlequin) keeps peridynamics in the region where cracks grow, and Guyan or Craig-Bampton model reduction condenses linear regions.
- **Familiar solvers**: explicit Verlet, static, Newmark and matrix-based solvers; a fallback solver takes over steps that fail, and steps can switch solvers in one simulation.

PeriLab is open source under the BSD license and tested in continuous integration against reference results.

## PeriHub and other tools around PeriLab

PeriLab is controlled by an input deck and the command line. These projects build on it:

| Project | Use it to |
|:--------|:----------|
| [PeriHub](https://github.com/PeriHub/PeriHub) | set up a model, run it and analyse the results in the browser, without writing an input deck ([user guide](https://perihub.github.io/PeriHub/)) |
| [PeriHub Desktop](https://github.com/PeriHub/desktop) | use PeriHub and PeriLab as one Windows app, without Docker or a server ([download](https://github.com/PeriHub/desktop/releases)) |
| [perilab-runner](https://github.com/PeriHub/perilab-runner) | run and evaluate simulations and parameter sweeps from scripts and AI coding agents, locally, on a PeriLab server or on Slurm clusters (pre-release) |

PeriHub and PeriHub Desktop are distributed under the Sustainable Use License, perilab-runner under the BSD license.

## Questions?

If there is something you expect PeriLab to be capable of, but
cannot figure out how to do, please reach out with questions in
[GitHub Discussions](https://github.com/PeriHub/PeriLab.jl/discussions).

Please report bugs by
[opening an issue](https://github.com/PeriHub/PeriLab.jl/issues/new/choose).

You can follow the **source** links throughout the documentation to jump right
to the source files on GitHub to make pull requests for improving the
documentation and function capabilities.

Please review [PeriLab contributing
guidelines](https://github.com/PeriHub/PeriLab.jl/blob/main/CONTRIBUTING.md)
before submitting your first PR!

Information on specific versions can be found in the
[Changelog](https://github.com/PeriHub/PeriLab.jl/blob/main/CHANGELOG.md).

## Package Manual

```@contents
Pages = ["man/basics.md",
         "man/getting_started.md"]
Depth = 2
```

## API

Only exported (i.e. available for use without `PeriLab.` qualifier after
loading the PeriLab.jl package with `using PeriLab`) types and functions
are considered a part of the public API of the PeriLab.jl package. In general
all such objects are documented in this manual (in case some documentation is
missing please kindly report an issue
[here](https://github.com/PeriHub/PeriLab.jl/issues/new/choose)).
