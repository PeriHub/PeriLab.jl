<!--
SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>

SPDX-License-Identifier: BSD-3-Clause
-->

# Changelog

All notable changes to this project will be documented in this file.

## [3.0.0] - unreleased

### Added

- Boundary condition `Type: Elastic`: a spring of a displacement component to the fixed ground on a node set, `Value` = stiffness per contact area (e.g. an elastic bed connection of a print); output `Elastic Support Traction` (k u, positive when pulled away); `Linear Static Matrix Based`
- `Rotational Symmetry` in `Discretization`: the mesh is one slice of a rotationally symmetric part (e.g. a printed ring); rotated images of the slice are added as ghost nodes, so the slice behaves like the whole part (thermal, correspondence materials, static additive thermo-mechanics; 3D, serial, no damage, contact or FEM)
- Residual stresses and sag of additive prints with `Linear Static Matrix Based` (examples `examples/additive_thermomechanics`): `Solidification Temperature` (Tg) in `Thermal Expansion` carries the stress of every node over the steps (σ_{n+1} = σ_n + C (Δε − Δε_th), per-node `Stress-Free Strain`; the zero energy control force carries its state the same way); freshly printed nodes start stress-free in the shape they are printed into. With `Melt Viscosity`, `Melt Temperature` and `Viscosity at Solidification` the material above Tg is a viscous melt: Maxwell relaxation of the stress with the WLF viscosity through Tg and the melt point (`WLF C1`), integrated exactly per step; without it a node is reset only when it melts again
- `Linear Static Matrix Based`: Young's modulus tables (e.g. over `Temperature`) are re-evaluated every step and the stiffness matrix follows
- `Thermal Substeps` in `Linear Static Matrix Based`: explicit thermal (and additive activation) steps of dt / n per static solve
- `Zero Energy Control: Global` for the correspondence `Thermal Flow`: stabilises temperature patterns the nodal gradient does not see (a checkerboard grew without it), zero for linear fields; the stiffness is capped at the value of a full neighborhood so the bond-based critical time step stays valid
- Typed input: every key of the input deck is declared with type, default, range and description; the deck is validated before the run starts and all problems are reported at once, with suggestions for misspelled keys
- Strict validation: unknown keys are errors; `--no_strict` on the command line or `Strict Validation: false` in the deck reports them as warnings
- `PeriLab.describe(name)` prints the keys of a section or model, `PeriLab.describe(name; template = true)` a YAML block to copy into an input deck
- `PeriLab.to_json_schema(PeriLab.InputDeck.PeriLabInput)`: JSON Schema of the input deck, e.g. for editor completion
- `PeriLab --json_schema` prints the input deck's JSON Schema; the API serves it as `GET /schema`. Fields PeriLab evaluates as Julia are flagged `x-perilab-eval`, enum spellings are listed as `examples`
- Input reference pages generated from the declarations (`PeriLab.generate_parameter_docs`)
- JSON Schema for front ends: keys are listed in declaration order (most important first); `x-perilab-when` marks keys that are read only for some values of a sibling key (e.g. `Young's Modulus X` only for orthotropic and transverse isotropic `Symmetry`, `Number of Steps` only for some solvers, `{"$solver": [...]}`), declared with `when` in `opt` / `req`; keys required only for some value of a sibling (bond filter keys per `Type`, compute class keys, stiffness constants per `Symmetry`, an active `Flaw Function`) are `if`/`then` cases; `Solver` requires `Initial Time` and `Final Time`, a `Multistep Solver` step `Step ID`; `Symmetry`, `Discretization` `Type` and the bond filter `Type` list their values as `enum`
- A docstring above an `@params` field is its description
- Section and model descriptions: `@params "Description" struct ...` describes a section or model; the JSON Schema, `describe` and the generated input reference show it. Every section, model and key of the input deck now has a description, and a unit test keeps it that way
- `Fallback` in a solver section: a step the solver cannot compute (Static without convergence, Linear Static Matrix Based when damage starts) is recomputed by the fallback solver, which runs to the final time of the step. Outputs keep their time interval over the switch; `Fallback Output Frequency` and `Fallback Number of Output Steps` in an output set the frequency for the fallback steps
- Run summary: every run (also after an abort, also in silent mode) ends its log with `[Summary]` lines: status and first error, commit, licensed modules, ranks, nodes, time steps with dt range, runtime, number of warnings, `nan_detected`, output files; the API returns it with the job
- `PeriLab --version` / `PeriLab.version_info()`: version, commit and loaded licensed modules; `PeriLab.parameter_schema()`: the JSON Schema of `--json_schema` with the licensed models loaded
- API: `POST /validate` runs a dry run on an uploaded deck and returns errors, warnings and estimates; `/health` reports the PeriLab commit, licensed modules and the size of `/dev/shm` (start the container with `--shm-size=8g`, Docker's 64 MB make parallel MPI jobs die with SIGBUS); the image takes the commit as build argument `PERILAB_COMMIT`
- Models can declare the pre-calculations they need (`required_pre_calculations(part)` in their module); they are switched on automatically, also in solver steps with `Pre Calculation Models: false`. The correspondence `Thermal Flow` needs no `Pre Calculation` section anymore
- Material parameters given as a table over a node field (e.g. `Young's Modulus` over `Crystallinity`) are output fields named by their key, also if the material starts only in a later solver step

### Changed

- Input decks with keys PeriLab does not know (misspelled, or not used by the chosen model, e.g. `Yield Stress` for an elastic material or `Only Surface Contact Nodes` in a contact model instead of `Contact: Globals`) now abort; use `--no_strict` to run them with warnings
- `Bond Associated Deformation Gradient` in the pre calculation models is no longer supported; use `Bond Associated Correspondence`
- Model modules get their parameters as a typed struct instead of a dict: each module declares its keys with `@params` and registers them in `__init__()` (`register_material`, `register_damage`, `register_thermal`, `register_additive`, `register_degradation`, `register_pre_calculation`, `register_contact`); the input deck uses the registered name. User and licensed modules have to be ported, see the templates and the developer documentation
- Contact models declare their own keys; `Contact Stiffness` and `Friction Coefficient` belong to the penalty contact model
- PeriLab finds a model module by its `register_*` call; the name functions (`material_name()`, `damage_name()`, `thermal_model_name()`, `degradation_name()`, `additive_name()`, `pre_calculation_name()`, `correspondence_name()`, `contact_model_name()`) are removed
- All model categories call their models the same way: `init_model(nodes, p, ctx, block)` and `compute_model(nodes, p, ctx, block, time, dt)`; material models get `block` in `init_model`, additive and degradation models get `nothing` as `ctx`, pre-calculations get their parameters and `compute` is renamed to `compute_model`
- A material model runs in the correspondence formulation if it is defined in the Correspondence module, not if its name contains "Correspondence"; combining correspondence and other material models with `+` aborts with a message (it failed at run time before)
- Parameters are read from the typed input instead of `Data_Manager` getters (the `properties` API is removed)
- An active `Flaw Function` without size, magnitude or location, and integers out of range, are input errors
- A stiffness-matrix symmetry (anisotropic, orthotropic, transverse isotropic) with a model that is not a correspondence model, and a 3D `Rectangular_Plane` bond filter without Z components, abort with a message (they failed at run time before)
- Bond filters register themselves with `register_bond_filter(name, run; required)` in `__init__()` instead of defining `bond_filter_name()`; an unknown filter `Type` is an input error (it was skipped with a warning, together with all following filters)
- Values with a fixed set of choices are compared exactly, including upper and lower case: `Output File Type` must be `Exodus` or `CSV`, a boundary condition `Type` `Initial`, `Dirichlet` or `Neumann` (an unknown BC type became `Dirichlet` before)
- Mesh importers (`read_mesh(input::PeriLabInput, filename)`) and bond filters (`run(..., filter::BondFilterParams, ...)`) get the typed input; own importers and filters with the old `Dict` signature fail with a `MethodError` and have to be ported
- `Data_Manager.initialize_data()` removes all fields, so a field of an earlier run in the same Julia session is no longer found
- Solvers register their options with `register_solver(name, Params)` in `__init__()`, like the models; `solver_name()` in solver modules is removed. A new `one_of` field kind selects the solver section, so the registered solvers appear in the schema, `describe` and the input reference
- Solver modules implement `init_solver(options, params, models, bcs, block_nodes)` (returns a `TimeWindow` and the solver state) and `run_solver(run::SolverRun, ctx::SolverContext)`; the `solver_options` dict and the 10-argument `run_solver` are removed. `Solver_Manager.init` returns a `SolverRun`, `Model_Factory.init_models` and `calculate_stresses` take the active models and `CalculationOptions`
- An empty solver section (`Verlet:` without keys) uses the solver's defaults
- All solvers run on one shared time loop; solver modules implement `prepare_solver(run, ctx)` and `time_step!(ws, run, ctx, clock)` instead of `run_solver`, which remains possible for solvers with their own time control
- Static writes the step that reaches `Maximum Damage` before cancelling; Newmark, Verlet Matrix Based and Linear Static Matrix Based apply `Maximum Damage`, pass the maximum damage to the output (`write_after_damage`) and cancel on every MPI rank
- Linear Static Matrix Based fails a step that starts damage: the run is cancelled, or continued by the `Fallback` solver
- Solver options that a solver never read (e.g. `Safety Factor` for Newmark and Static) are removed; decks that still set them get an unknown-key warning
- `Compute Class`, `Calculation Type` and model reduction `Type` only accept their fixed values (an unknown value failed or was ignored at run time); a compute class without the `Block`, `Node Set` or `X`/`Y` its class needs is an input error
- Keys that were never read are removed: `UMAT name`, `VUMAT name`, `HETVAL name` (PeriLab always calls `umat_`, `vumat_`, `hetval_`) and `Scale` in `Gcode`
- `Overwrite Mesh` in `Gcode` is optional (default `true`); with `false` an existing `.txt` mesh from a previous run is read instead of the G-code
- The log file is written into `output_dir` when one is given (with the results), otherwise next to the input deck as before
- A step that fails without a `Fallback` solver (Static without convergence, damage in Linear Static Matrix Based, BiCGStab without convergence) aborts the run (exit code 1) instead of silently skipping the rest of the solver step
- The `Static` solver aborts under MPI: NLsolve decided convergence per rank, the ranks got out of step and hung; every converged static step is logged with its iterations and residual
- NaN or Inf in an output field at an active node, or in a global output, aborts the run (all solvers); a global force output that jumps above 100 times its earlier maximum warns
- `Thermal Flow` `Bond based` with `Horizon Mesh Scaling`: an isotropic scaling uses the physical horizon δ/s in the kernel (the conductivity was too small by s⁴); an anisotropic scaling aborts (the scalar kernel cannot represent it, the conductivity was off by up to 200×), use `Type: Correspondence` with `Zero Energy Control: Global`
- Correspondence `Thermal Flow`: the zero energy cap uses the scaled (ellipsoidal) neighborhood, the stabilization was switched off nearly completely by a strong `Horizon Mesh Scaling`; the critical time step is estimated from the correspondence operator (shape tensors, zero energy stiffness) instead of the bond-based kernel, which overestimated it up to 100×. The bond-based estimate uses the scaled horizon
- `Zero Energy Control` on a non-correspondence material warns that it is ignored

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

- Stiffness matrix of correspondence materials with zero energy control (`Linear Static Matrix Based`, matrix solvers): the diagonal zero energy term of the neighbour row used the volume of the node instead of the neighbour's; with non-uniform node volumes (e.g. half volumes at the edges, polar meshes) the matrix was not the derivative of the forces and static solutions were wrong (free thermal expansion gave stresses)
- `Linear Static Matrix Based` with thermal expansion: the stress after the solve now includes the thermal strain (it was the stress of the total strain, e.g. E α ΔT/(1 − ν) in a freely cooled part), and both evaluations of a step use the total stress σ = C ε instead of the incremental update, which mixed two strain definitions
- `Linear Static Matrix Based` with all nodes active: a stiffness matrix updated during the run (`Matrix Update: true`, moduli over the temperature) was not used, the solver kept the cached factorization of the first matrix
- Correspondence with `Linear Strain: true`: bond forces use P = σ (geometrically linear, consistent with the linear stiffness matrix) instead of F σ; an eigenstrain load (thermal strain) was too large by the factor 1 + ε
- Correspondence `Thermal Flow`: heat flowed over broken bonds, e.g. into nodes not printed yet in additive simulations (energy was not conserved)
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
