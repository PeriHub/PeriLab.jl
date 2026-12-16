# Getting Started

## Installation

The `PeriLab` package is available through the Julia package system and can be installed as an App using the following commands:

```julia
using Pkg
Pkg.Apps.add("PeriLab")
```

!!! info "Bundled Installation"
    Alternatively, you can also download the binaries for Windows or Linux directly from the [release page](https://github.com/PeriHub/PeriLab.jl/releases), Julia is already included there.

## Using `PeriLab`

The simplest way to run the `PeriLab` simulation core is to use the provided PeriLab Application and go.

```sh
PeriLab -e
PeriLab examples/DCB/DCBmodel.yaml
```
The output should look like this:

```@raw html
<script src="https://asciinema.org/a/649032.js" id="asciicast-649032" async="true"></script>
```

`PeriLab -e` lists the examples (`examples/examples.yaml`) and copies the chosen one to `./examples`. The structure of the `yaml` input deck is described in [Input File](input_yaml.md).

Useful options:

| Option | |
|---|---|
| `--dry_run` | runs 10 steps and estimates runtime and output size; do this before a large simulation |
| `--no_strict` | unknown keys in the deck are warnings instead of errors |
| `--json_schema` | prints the JSON Schema of the input deck (editor completion) |
| `--version` | version, commit and loaded licensed modules |
| `--inspect` | prints facts about a toolpath program as JSON without running a simulation, see [Inspect a toolpath](@ref) |

Every run ends its log with `[Summary]` lines: status and first error, commit, ranks, nodes,
time steps, runtime, number of warnings and the output files. NaN or Inf in an output aborts
the run. The log file is written into the output directory if one is given.

## Using `PeriLab` with multiple processors (MPI)

In order to run `PeriLab` for large scale problems [MPI](https://juliaparallel.org/MPI.jl/stable/usage/) needs to be installed:

```sh
$ julia
julia> using MPI
julia> MPI.install_mpiexecjl()
```

Run PeriLab with two processors:
```sh
$ mpiexecjl -n 2 -bind-to core julia -e 'using PeriLab' examples/DCB/DCBmodel.yaml
```

`-bind-to core` pins every rank to one core, so the operating system does not move ranks between cores or sockets. This keeps caches and memory local and can shorten runs with many ranks considerably. For ranks with several threads, reserve a core per thread, e.g. 4 ranks with 4 threads each:
```sh
$ mpiexecjl -n 4 -bind-to core:4 julia -t 4 -e 'using PeriLab' examples/DCB/DCBmodel.yaml
```
With OpenMPI the options are `--bind-to core` and `--map-by slot:PE=4`; with Slurm use `srun --cpu-bind=cores`.

Which solvers and models run in parallel, the matrix backends (CPU, GPU, Mixed) and hints on the scaling are described in [Parallel Computing](parallel.md).

## Postprocessing

For post-processing of the Exodus result files  [ParaView](https://www.paraview.org) is used. You can open the .e file directly. All output data can be find there. At step 0 all zero. They are filled in the first step. The number of steps are defined in the yaml.

The figure shows an example of a plate and the list of possible options.


![](../assets/paraview_example.png)

Because the points are very small, you have the option to use point gaussian as an option. The points get a volume. The standard is a sphere.
The size can be scaled.

![](../assets/point_gaussian.png)

![](../assets/gauss_scale.png)


## Index
```@index
Pages = ["getting_started.md"]
```

## Functions
```@meta
CurrentModule = PeriLab
```

```@docs
main
get_examples
```
