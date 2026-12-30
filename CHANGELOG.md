<!--
SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>

SPDX-License-Identifier: BSD-3-Clause
-->

# Changelog

All notable changes to this project will be documented in this file.

## [3.1.4] - Unreleased

### Fixed

- Correspondence UMAT: `Zero Energy Control: Global` stabilizes the material with the stiffness of the elastic constants
  in the deck, as for the other correspondence materials; before, it was accepted but had no effect. Results of UMAT
  models with this option change

## [3.1.3] - 2026-12-30

### Added

- Critical Energy and Critical Energy Anisotropic: `Bond Deformation: no rotation` subtracts the rigid rotation of
  each node (polar decomposition of its deformation gradient) from the bond deformation, so that rotating a stressed
  body adds no bond energy (default `full`: unchanged)
- Critical Energy: `Only Interblock Bonds` evaluates only the bonds between different blocks (with their Interblock
  Critical Value); bonds within a block are skipped and never break, which saves most of the damage cost when only an
  interface can fail
- `Detach Eigenvalue Ratio` for correspondence materials: detaches nodes whose remaining bonds leave an ill-conditioned
  shape tensor, which made explicit runs unstable at crack tips (default 0: off)
- Critical Energy: `Bond Energy: path` integrates the bond energy along the deformation path, needed for inelastic
  materials (default `end point`: unchanged)

### Fixed

- Correspondence UMAT: `STRESS` holds the stress of the last step when the UMAT is called; before, a UMAT that adds the
  stress increment (the usual Abaqus form) started from the stress of the previous node and ended in NaN
- Correspondence UMAT: `DFGRD0` is the deformation gradient of the last step; before, it was zero for the first node and
  equal to `DFGRD1` for all others
- Correspondence UMAT and VUMAT, HETVAL: the state variables start every evaluation of a step from their values at the
  start of the step; before, nodes with new damage and every iteration of the static solver advanced them again
- Correspondence materials keep their stress, strain and plastic strain during solver steps with `Material Models: false`;
  before, Correspondence Plastic continued from a stress-free state after such a step (not with FEM)
- PD Solid Plastic (changes the results of this material):
  - unloading follows the elastic slope from the current plastic state instead of jumping back to the elastic line
  - the plastic extension is scaled with the weighted volume, as the elastic part
  - repeated evaluations of a step (static solver, new damage) no longer add up plastic deformation
  - the output `Lambda Plastic` holds the plastic multiplier instead of zero
  - the yield value follows from the weighted volume, so that the material yields at the entered von Mises stress also in
    2D (before about twice as high), at surfaces, with coarse neighborhoods, damage and other influence functions
- Bond filters with `Allow Contact`: the contact normal follows the deformed crack face and the overlap is measured at the
  nearest node on the other side, so that rotating, shearing or bending a cracked part no longer pushes the crack faces
  apart. Results of models with such a filter change; the `Deformation Gradient`
  is now computed for all material models in them
- Toolpath inspection and G-code meshing of large programs take seconds instead of minutes

## [3.1.2] - 2026-12-19

### Fixed

- Licensed modules work in the Linux and Windows downloads
- Toolpath inspection (`--inspect`, API `POST /inspect`) answers in seconds in the Linux and Windows downloads

## [3.1.1] - 2026-12-16

### Added

- HTTP API: with `PERILAB_API_TOKEN` set, every request needs it in the `X-PeriLab-Token` header
- HTTP API: a request can bring its own license in the `X-License-Key` and `X-Content-Signing-Secret` headers, which
  PeriLab then uses instead of `LICENSE_KEY` and `CONTENT_SIGNING_SECRET`

### Changed

- The program in the Linux and Windows downloads is named `PeriLab` (`PeriLab.exe`), not `PeriLab_exe`
- Those downloads no longer contain headers, link libraries, docs and debug data: about 300 MB less when unpacked and
  under 1,000 files instead of more than 10,000

### Fixed

- The Linux and Windows downloads start on any x86-64 CPU; those of 3.1.0 only ran on the CPU type they were
  built on (`Unable to find compatible target in cached code image`)
- MPI runs on Windows: merging the Exodus files of the ranks no longer fails at the end of the simulation
- HTTP API on Windows: health check, and cancelling an MPI job ends all its ranks

## [3.1.0] - 2026-12-16

### Added

- `Implicit Thermal` option of Linear Static Matrix Based: backward Euler thermal steps
  (matrix-free CG with the analytic diagonal of the heat flow as preconditioner), stable
  for any time step; also for thermal-only runs without Material Models
- Sinumerik NC program import (`.mpf`, `Type: Sinumerik`, licensed module), e.g. 5-axis DED paths
- Precompile workload: a fresh process (every MPI rank, every API call) starts a run in seconds instead of
  compiling for about a minute; precompiling PeriLab takes longer
- Toolpath inspection without meshing: `PeriLab --inspect <file> --type Gcode|Kuka|Sinumerik`, API `POST /inspect`
  (layer heights and count, strand width hint, path length, print time, bounding box, decimated paths)
- `Source_Line` mesh column / node field: line of the toolpath program that deposited a node;
  `Layer` and `Source_Line` are written to the Exodus output

### Fixed

- The order of the model categories no longer depends on earlier solver steps. Pre-calculations switched on
  by a thermal step ran before the damage models in a later step: the material used the shape tensor from
  before the bonds broke, up to NaN force densities
- `Pre Calculation Models: false` with a correspondence material: the automatically enabled pre-calculations
  ran after the material
- Models switched off in a solver step are no longer initialized in it
- No "exists already with different size" warning for `Active Nodes` and `Update Nodes` in multistep runs
- KernelAbstractions compat restricted to 0.9; 0.10 compiles CPU kernels via OpenCL/SPIR-V and the
  matrix solver kernels fail there

## [3.0.0] - 2026-12-07

### Added

**Input deck**

- Typed input: every key has a type, default, range and description; the deck is validated before the run
  and all problems are reported at once, with suggestions for misspelled keys
- `PeriLab.describe(name)` lists the keys of a section or model; `template = true` prints a YAML block
- JSON Schema of the input deck: `PeriLab --json_schema`, `PeriLab.to_json_schema(...)`, API `GET /schema`
- Input reference pages generated from the declarations (`PeriLab.generate_parameter_docs`)

**Solvers**

- `Fallback` solver: a failed step (Static without convergence, damage in Linear Static Matrix Based)
  is recomputed by the fallback solver; `Fallback Output Frequency` / `Fallback Number of Output Steps`
- Craig-Bampton and multi-level (cascade) model reduction in `Verlet Matrix Based` #406 #414;
  `Retained Node Sets` for boundary conditions inside the reduction blocks
- Matrix backends (CPU, GPU via CUDA extension, mixed), distributed under MPI #417
- `Linear Static Matrix Based`: `Thermal Substeps`; Young's modulus tables are re-evaluated every step

**Additive thermo-mechanics**

- Residual stresses and sag of prints with `Linear Static Matrix Based` and `Solidification Temperature`
- Viscous melt above Tg: `Melt Viscosity`, `Melt Temperature`, `Viscosity at Solidification`, `WLF C1`
- Boundary condition `Type: Elastic`: spring to the ground, e.g. an elastic print bed
- `Rotational Symmetry` in `Discretization`: compute one slice of a rotationally symmetric part

**Models**

- `STVD Flow` thermal model for reaction-controlled diffusion (serial)
- Radiation in `Heat Transfer` (`Emissivity`)
- `Zero Energy Control: Global` for the correspondence `Thermal Flow`
- `Detach Damage` for correspondence materials
- `Interlayer Bonding` in damage models (needs the licensed `Interlayer Bonding` thermal model)
- Anisotropic and transverse isotropic constants for correspondence plastic
- Material tables over a node field (e.g. `Young's Modulus` over `Crystallinity`) are output fields
- Models declare the pre-calculations they need; they are switched on automatically

**Mesh, output, parallel**

- Kuka robot program import (licensed module); `Nodes Across Width` / `Nodes Across Height` for G-code strands
- Exodus `Compression: true` (netCDF-4, zlib)
- `Distribution Type`: coordinate based MPI distribution (default)
- Contact under MPI and with correspondence materials
- Threaded node loops (`julia -t N`)

**Runs and API**

- `[Summary]` block at the end of every log; `PeriLab --version` / `PeriLab.version_info()`
- API (`app/`): jobs with MPI ranks and threads, `/schema`, `/validate`, `/health`
- Licensed additive modules can post-process the results

### Changed

**Breaking**

- Unknown keys in the input deck abort the run; `--no_strict` or `Strict Validation: false` only warns
- Values with fixed choices are compared exactly, including case (e.g. BC `Type`, `Output File Type`)
- Damage models: `Only Tension` is replaced by `Compression` (`none`, `full`, `shear`)
- Removed keys: `Bond Associated Deformation Gradient` (use `Bond Associated Correspondence`),
  `UMAT name`, `VUMAT name`, `HETVAL name`, `Scale` in `Gcode`, unused solver options
- `Contact Stiffness` and `Friction Coefficient` belong to the penalty contact model
- `PERIHUB_LICENSE_KEY` is now `LICENSE_KEY`

**Abort instead of wrong results**

- A failed step without `Fallback` aborts the run (exit code 1)
- `Static` aborts under MPI (ranks got out of step and hung)
- NaN or Inf in an output aborts the run
- Bond-based `Thermal Flow` with anisotropic `Horizon Mesh Scaling` aborts; use the correspondence version
- Correspondence and non-correspondence materials combined with `+` abort
- Stiffness-matrix symmetries without a correspondence model abort
- Incomplete `Flaw Function`, unknown bond filter or compute class type are input errors

**Developer interface** (user and licensed modules must be ported, see templates and developer docs)

- Models declare their keys with `@params` and register in `__init__()` (`register_material`, ...);
  the `*_name()` functions are removed
- All model categories use `init_model(nodes, p, ctx, block)` / `compute_model(nodes, p, ctx, block, time, dt)`
- Parameters come from the typed input; the `Data_Manager` properties API is removed
- Solvers register with `register_solver` and run on a shared time loop (`prepare_solver`, `time_step!`)
- Mesh importers and bond filters get the typed input instead of a `Dict`
- Bond fields are CSR `VectorOfVectors` with `SVector`/`SMatrix` elements
- `Data_Manager.initialize_data()` removes all fields

**Other**

- Log file is written into `output_dir` when given
- `Overwrite Mesh` in `Gcode` is optional (default `true`)
- An empty solver section uses the solver's defaults
- `Maximum Damage` works in all solvers and on every MPI rank
- Correspondence `Thermal Flow`: critical time step from the correspondence operator (was up to 100× too large)
- Faster: heat transfer, thermal flow, contact search, MPI communication, matrix assembly and solve

### Fixed

- The NaN/Inf check of the outputs aborted runs whose fields use Inf/NaN as "undefined" (e.g. `HDT Overprint Time` = Inf: never overprinted); such fields are registered with `Data_Manager.allow_nonfinite` and skipped
- Zero energy stiffness term of correspondence materials used the node instead of the neighbour volume
- `Linear Static Matrix Based`: stress after the solve ignored the thermal strain
- `Linear Static Matrix Based`: an updated stiffness matrix was not used (cached factorization)
- Correspondence `Linear Strain: true`: eigenstrain loads were too large by 1 + ε
- Correspondence `Thermal Flow`: heat flowed over broken bonds
- Bond-based `Thermal Flow` with isotropic `Horizon Mesh Scaling`: conductivity too small by s⁴
- Verlet added only half of the acceleration per step
- 2D critical energy constant of the energy release and anisotropic damage models
- Local damping
- Piola-Kirchhoff stress of correspondence materials
- `Forces` boundary conditions accumulated in `Newmark` and `Linear Static Matrix Based`
- UMAT state variable factor was applied repeatedly
- Shape tensor inversion of nearly singular neighbourhoods
- MPI: bond associated models, `Maximum Damage`, mixed damage blocks, Exodus time, `Nearest Point Data`,
  multistep runs
- Critical time step without bulk modulus and of thermal models

## [2.2.5] - 2026-09-21

### Added

- Bond visualization exodus export #396
- Influence function to correspondence formulation #397
- Reload functionality extended to MPI and new julia sessions #401

### Changed

- Mesh import moved to factory
- Additive module is now a licensed module

## [2.2.4] - 2026-08-19

### Added

- G2 and G3 arc command support #389

### Changed

- Contact optimized
- Small improvements

### Fixed

- Von mises calculation domain error

## [2.2.3] - 2026-08-03

### Added

- Horizon Mesh Scaling for reduced neighborhoods of irregular meshes #384
- Support for temperature dependent yield stress #387

### Changed

- HETVAL routine performance increased
- Improved multistep logging and added total runtime to std output

### Fixed

- Multistep additive solver

## [2.2.2] - 2026-07-21

### Added

- Multiple nodes can now be written to global outputs #345

### Changed

- FEM evaluation routine optimized #380
- Matrix based solver optimized
- Removed OrderedCollections #381
- More examples for PeriLab -e

### Fixed

- Sign error in matrix linear static

## [2.2.1] - 2026-07-03

### Added

- Model_reduction module
- Craig Bampton Condenstation
- HEX8 element support for FE-PD coupling #377

### Changed

- Coupling pair search improved

### Fixed

- FEM Coupling Example #375

## [2.2.0] - 2026-06-17

### Changed

- Minimal version of Julia is now 1.12

### Fixed

- Logging and error handling
- MPI multi call

## [2.1.1] - 2026-06-11

### Added

- Build compiler for windows and macOS

### Changed

- New installation method!:
    ```julia
    using Pkg
    Pkg.Apps.add("PeriLab")
    ```

### Fixed

- Logging and error handling #356
- Newmark fixes #369

## [2.1.0] - 2026-06-08

### Added

- Newmark solver #362
- Gmsh mesh import
- Variable output frequency for multisolver #361
- UMAT interface to correspondence matrix #355

### Fixed

- Matrix Verlet solver fixes

## [2.0.1] - 2026-03-31

### Changed

- Block summary only shows relevant models

### Fixed

- MPI Synchronization for low RAM #348
- Docker build

## [2.0.0] - 2026-03-27

### Added

- Correspondence Stiffness matrix #322
- Gyan reduction #323
- Rigid body material #253
- Bond Force calculation in matrix linear static #339
- Aniso damage for 3D #337

### Fixed

- Numerical Damping in Verlet

### Changed

- Optimized matrix assembly #336
- MPI Optimization
- Tests optimized
- Stability and Perfomance improvements

## [1.5.2] - 2025-12-08

### Added

- Matrix based prototype
- Gyan reduction prototype
- Improved dt assumption and warnings

### Fixed

- Zero bond length input handling

## [1.5.1] - 2025-11-27

### Added

- Exodus SPHERE element input type

### Fixed

- Cancellation for max. damage

## [1.5.0] - 2025-10-30

### Added

- PeriLabError, to handle known exceptions
- FieldTypes added and field creation streamlined

### Changed

- Data_Manager removed as an argument
- Removed module includes, reducing compilation time
- Module names streamlined
- TimerOutputs is now using the default timer

## [1.4.10] - 2025-10-06

### Added

- Result files will be merged even after an error ocurs

### Changed

- Reduced allocations via new function interface
- Optimized pre calculation factory
- Docker image updated

## [1.4.9] - 2025-08-13

### Added

- Print Bed Z Coordinate
- Time dependent environmental temperature
- Allow state variables for compute parameters

### Fixed

- Optimized Print Bed thermal flow

## [1.4.8] - 2025-08-07

### Added

- Curved Gcode interpretation
- Nearest Point Data Compute Class
- Global Variable fullscale test
- Fieldtype check befor export #287

### Fixed

- Global Variable calculation for MPI #285
- Nodeset evaluation for 2D

### Changed

- Moved the anisotropic damage calculation to a new material model

## [1.4.7] - 2025-07-17

### Fixed

- Bond rotation for heat transfer

## [1.4.6] - 2025-07-15

### Added

- Dwell (G4) callback #292
- 1D Bond based example

### Fixed

- Bond field export #288
- Node set id assignment
- Global value export for MPI

### Changed

- Reworked the gcode reader and specifc volume
- Optimized heat transfer module
- Substructured the datamanager for better readability
- Improve typstability and MPI calls

## [1.4.5] - 2025-06-30

### Added

- Only surface nodes options for contact
- Contact search frequency #279
- Documentation for search strategy #282

### Fixed

- Contact penalty model
- Contact for MPI #280
- Type stability

### Changed

- Contact search algorithm #281

## [1.4.4] - 2025-06-23

### Added

- Start, Stop and End command definiton for gcode input

## [1.4.3] - 2025-06-20

### Fixed

- Fixed parameter handling of globals #276
- Fixed a bug with the gcode import

## [1.4.2] - 2025-06-19

### Added

- Friction Coefficient for contact model #275
- Damage initiation flag
- Error Handling for eval of node sets
- Contact groups for multiple use of the same contact model

### Fixed

- Mesh angle definition
- MPI for conatct models

### Changed

- Contact search optimized
- BC evaluation optimized with function call
- Fields for all steps are initialized at first step
- Optimized plastic material model

## [1.4.1] - 2025-05-21

### Added

- Contact search radius

### Fixed

- Logging for silent mode
- Consisten Surface IDs #268

## [1.4.0] - 2025-05-14

### Added

- Multibody contact support #264
- cos, sin, tan BC functions for vector operations

### Fixed

- Contact Surface Detection
- Rotation tensor switch
- Logging path for filenames with underscores in the name

### Changed

- Improved critical stretch performance

## [1.3.7] - 2025-04-22

### Added

- Thermal decomposition model
- Dependent values for inter block damage model
- Block summary now also includs if a block is PD or FEM

### Fixed

- Block ID definition for MPI
- Static solver for non-thermal analysis
- BC check for missing variables
- STATEV exodus export for UMAT and VUMAT

### Changed

- Renamed corrosion to degredation
- Number of steps for static solver
- Nodeset definition, now supports x, y and z

## [1.3.6] - 2025-04-01

### Added

- [SciML Style](https://github.com/SciML/SciMLStyle)
- Reference temperature for the thermal expansion model #252
- Thermal expasion is now also usable with the static solver #248

### Fixed

- Static solver for multistep simulation

### Changed

- Neighborhood search is merged into the 'get_nearest_neighbors' function

## [1.3.5] - 2025-03-19

### Added

- Additional Time parameter for multistep analysis
- Block and nodeset definition via input deck
- Gcode files as input mesh

### Fixed

- Bond force calculation for correspondence models
- Init fields will only be called once

## [1.3.4] - 2025-03-10

### Added

- Surface correction #240
- Static solver start solution
- Static to verlet switch #238

### Fixed

- Critical stretch damage model
- Static solver
- Global vlues clculation
- VUMAT without temperature models

### Changed

- Boundary cnditions function

## [1.3.3] - 2025-02-18

### Added

- Multistep Solver #231
- VUMAT interface
- Documentations #232 #229 #228

### Fixed

- Critical time step estimation for orthotropic materials
- "Safety factor" warning

### Changed

- Deformation gradient is only calculated when needed
- PeriLab Banner width

## [1.3.2] - 2025-02-05

### Fixed

- Hooke matrix calculation for orthotropic materials
- Zero Energy Control with rotations #226
- HEATVAL interface speed

## [1.3.1] - 2025-02-02

### Breaking Changes

- Added "Block ID" definition

### Added

- Start and End Time for Output definition

### Changed

- Block name can be anything now
- Abaqus element block definition
- Renamed to "Calculate von Mises stress"

### Fixed

- UMAT interface parameter definition and speed
- Correspondence Plastic #223

## [1.3.0] - 2025-01-24

### Added

- FEM-PD Coupling #218
- Multiple Job Excution #222

## [1.2.7] - 2025-01.20

### Added

- Temperature dependent orthotropic material #215
- Blockwise angle definition

### Fixed

- Field allocation for additive
- MPI Testing

## [1.2.6] - 2025-01-10

### Added

- Unified Bond-based Elastic model #210
- Orthothropic material definition for Correspondence models #216
- Gcode reader script
- Dependency properties for Energy Release Damage Model and Bond-based Elastic #215

### Changed

- Bond fields are saved as vectors, reducing memory usage
- Optimzed memory allocation and speed
- Optimized additve process simuations

## [1.2.5] - 2024-10-24

### Fixed

- HETVAL subroutine
- Correspondence routines
- Damage index function

### Changed

- Optimzed memory allocation and speed
- Refine documentations

## [1.2.4] - 2024-10-08

### Added

- Include lambda rotation in Thermal flow #134
- Int support for solver params

### Fixed

- Many performance improvements
- Fix high abaqus mesh memory usage
- Fix OutOfMemory MPI Error

### Changed

- Removed view from get_field method and streamlined it

## [1.2.3] - 2024-09-13

### Added

- Calculation test

### Fixed

- Calculation methods

## [1.2.2] - 2024-09-13

### Added

- HEATVAL fortran routine
- Two block test #195

### Fixed

- Test cmd config files
- calculate_nodelist
- Logging
- Fix Poisson's ratio #196

### Changed

- Physics module is now the Model_Factory #198
- Inputdeck: Definition changes from Physics to Models
- Restructuring of the physics factory #168
- Block Wise Defintion of pre calculation #193
- Move pre calculation in models #191
- Optimized damage models and geometry routines #188

## [1.2.1] - 2024-08-14

### Fixed

- Varying material properties #175

### Changed

- pre-commit hooks
- code cleaning

## [1.2.0] - 2024-08-09

### Added

- Bond associated formulation #154
- Surface extrusion for Abaqus
- Strain for non correspondence models

### Fixed

- Quasi-contact
- Inter critical value

## [1.1.6] - 2024-06-24

### Added

- Bond associated basis
- Many tests
- Element support for exodus export #20
- State variable in exodus export #148

### Fixed

- FEM basis, not yet coupled with PD #132
- Testset continues running after error

### Changed

- Moved datamanager #61
- Code cleaning and test coverage
- Optimized handling with specific volume

## [1.1.5] - 2024-05-13

### Fixed

- CSV Output order
- Force Boundary Condition
- Nodeset compute class
- Orientation
- UMAT Interface

### Added

- Solver summary
- Calculate cauchy and von Mises stress
- calculate_shape_tensor and calculate_deformation_gradient functions #152

### Changed

- Optimized Anisotropic Damage
- Optimized MPI communication #151

## [1.1.4] - 2024-04-10

### Fixed

- Exodus global export #145
- UMAT Header #139
- Anisotropic Damage #136

### Added

- UMAT #138
- Abaqus mesh to txt
- Docs

### Changed

- MPI non-blocking
- Bond length seperated from field #137

## [1.1.3] - 2024-03-28

### Fixed

- Volume calculation for Abaqus
- #137

### Added

- Abaqus Test

## [1.1.2] - 2024-03-25

### Fixed

- Abaqus surface extension

## [1.1.1] - 2024-03-21

### Fixed

- Abaqus input, still waiting for [Pull Request](https://github.com/JuliaFEM/AbaqusReader.jl/pull/71)

## [1.1.0] - 2024-03-19

### Changed

- Julia version

### Fixed

- MPI Issue
- Logging

## [1.0.7] - 2024-03-12

### Added

- Degradation
- PrettyTables logging
- Logging Datetime
- MPI summary
- StaticArrays for performance

### Fixed

- Global export in MPI
- CSV export

### Changed

- Neighborhood Distribution
- CompactTension Example
- Docs

## [1.0.6] - 2024-02-14

### Fixed

- Silent mode allows log file

### Changed

- get_field uses an initialized function, performance improvements
- Allow older dependencies
- Dockerfile

## [1.0.5] - 2024-02-07

### Added

- Bond Filter Contact
- Surface Extension
- Von Mises Calculation
- Basic FEM support (#137, #136, #135, #134, #132, #129, #128, #124, #123, #122)
- Aqua test
- Variable datafield input (#139)
- Correspondence flexible material (#138)
- Plasticity (#120)
- Git info to logging

### Fixed

- Memory Leaks
- Reimport warnings

### Changed

- Read nodeset moved to core 1 (#140)

## [1.0.4] - 2024-01-11

### Added

- Abaqus mesh input (.inp)

## [1.0.3] - 2024-01-08

### Added

- Specific volume for additive models
- Tests for additive models
- Exodus input

### Fixed

- Memory issues with exodus

## [1.0.2] - 2023-12-18

### Added

- Anistropic Damage Model

## [1.0.1] - 2023-12-06

### Added

- JuliaHub support
- Codecov Support (#37)
- Docs
- PackageCompiler

### Fixed

- Wrong output path

### Changed

- Readme
- License
- Project.toml
- Optimized pd_solid
- Haskey with get()

### Removed

- Unecessary functions

## [1.0.0] - 2023-11-30

### Added

- First full PeriLab release

[1.0.2]: https://github.com/PeriHub/PeriLab.jl/-/compare/v1.0.1...v1.0.2
[1.0.1]: https://github.com/PeriHub/PeriLab.jl/-/compare/v1.0.0...v1.0.1
[1.0.0]: https://github.com/PeriHub/PeriLab.jl/-/tags/v1.0.0
