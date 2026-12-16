# Mesh Input File Structure

The mesh input file is a text or exodus file used to define the geometry of the simulation domain. The file has a header and subsequent lines representing individual nodes with their corresponding coordinates, block IDs, volumes, and optional user-defined values. Below is an example of the structure:

## Header
The header of the mesh input file specifies the format of the subsequent data columns. In this example, the header consists of the following columns:

**Variable definition**

| Parameter | Datamanager name | Header name 2D | Header name 3D | Type |
|:---|:---|:---|:---|:---|
|x, y, z (optional) coordinate of the node | Coordinates | x, y | x, y, z | Float64, Int64|
| Definition to which block the node corresponds. Is needed in the Yaml file to define properties | Block_Id | block_id | block_id | Int64|
| Volume the node represents. | Volume | volume | volume | Float64, Int64|


**Optional**

| Parameter | Datamanager name | Header name 2D | Header name 3D | Type |
|:---|:---|:---|:---|:---|
| Orientation of a Node | Angles | Angles | Anglesx, Anglesy, Anglesz | Float64, Int64|
| Activation time of a node, e.g. used for additive manufacturing to define when the node will be acativated | Activation_Time | Activation_Time | Activation_Time | Float64, Int64|
| Status of the node. If it is false the node is deactivated, but exists. This variable is automatically created if additive models are used and set everywhere to false, if it is not predefined | Active | Active | Active | Bool |


The difference between 2D and 3D is found automatically. If no z occurs PeriLab identifies it as 2D problem and requests a plane stress or plane strain definition.


!!! tip "Additional parameter"
    Additional parameter can be applied in the header. They will be added in the datamanager and can be used in the programm. If you add x,y,z to the parameter a multidimensional field will be created, e.g.
    MyVarx, MyVary will be created as field MyVar with 2 degrees of freedom

### Data Lines
The data lines represent individual nodes in the mesh, with values corresponding to the columns specified in the header.

Example Data Lines:

```plaintext
header: x y block_id volume
0.0 0.0 1 1.0E-02
0.1 0.0 1 1.0E-02
0.1 0.1 1 1.0E-02
...
```

```yaml
PeriLab:
  Discretization:
    Input Mesh File: example.txt
```


# Abaqus Input

You can use the Abaqus input file to define the geometry of the simulation domain. In order to do that, refer in the input deck to your .inp file:

```yaml
PeriLab:
  Discretization:
    Input Mesh File: ABAQUS_FILE.inp
    Type: Abaqus
```

All elements that are defined in a element set in the Abaqus input file will be translated to PeriLab nodes. The center and volume of the elements will be calculated automatically. Have a look at the [AbaqusReader.jl](https://github.com/JuliaFEM/AbaqusReader.jl) package to see what elements are supported.

!!! warning "Supported elements"
    Currently only Quad4, Tet4, Wedge6 and Hex8 elements are tested!

### How to define blocks and nodesets with Abaqus?

The element sets are defined in the Abaqus input file and can be used to define blocks and nodesets. The order of the blocks will be similar to the order in the .inp file. Nodesets can be referenced via the correspoinding element set in the Abaqus input file.

!!! tip "Block order"
    If you are not sure what order the blocks in the .inp file will be read in, you can use PeriLab to create an exodus file and check the order of the blocks in ParaView.

# Gmsh Input

In order to utilize Gmsh for mesh generation and simulation, you need to provide a Gmsh input file. The Gmsh input file should be saved with a `.msh` extension and placed in the same directory as your yaml input file.

```yaml
PeriLab:
  Discretization:
    Input Mesh File: GMSH_FILE.msh
    Type: Gmsh
```

# Toolpath Programs

For additive manufacturing the mesh can be generated from the program of the printer or robot.
PeriLab samples the printed paths and sets the activation time of every node to the time the
tool gets there.

| `Type` | Program | Printed moves | License |
|:---|:---|:---|:---|
| `Gcode` | G-code (`.gcode`) | extruding moves, or the moves between `Start Command` and `Stop Command` | no |
| `Kuka` | KUKA KRL (`.src`) | `LIN` | yes |
| `Sinumerik` | Sinumerik NC (`.mpf`), e.g. 5-axis DED | `G1` | yes |

The parameters are in a section named like the type:

```yaml
PeriLab:
  Discretization:
    Input Mesh File: part.gcode
    Type: Gcode
    Gcode:
      Sampling: 0.5
      Width: 0.4
      Height: 0.2
```

`Sampling` is the distance between two nodes along a path; together with the strand `Width` and
`Height` it sets the node volume. All keys are listed in the
[input reference](../generated/input_sections.md).

The generated mesh is written as `.txt` file next to the program. With `Overwrite Mesh: false`
the next run reads this file instead of the program. Its column `Layer` is the printed layer and
`Source_Line` the line of the program that deposited the node. Both are node fields: add
`Layer: true` and `Source_Line: true` to the `Output Variables` to write them to the Exodus output.

## Sinumerik

```yaml
PeriLab:
  Discretization:
    Input Mesh File: part.mpf
    Type: Sinumerik
    Sinumerik:
      Sampling: 1.0
      Width: 3.0
      Height: 1.0
      Speed Factor: 0.8
      Variables:
        VelocityPerimeter: 600
```

- Every `G1` move deposits a strand; the modal motion is `G1` until the program sets another one.
- `G0` is travel. `G2` and `G3` arcs are skipped with a warning.
- Feeds are in mm/min. `Speed Factor` scales them, e.g. `0.8` for a feed override of 80 %.
- `Variables` sets the variables the program uses but does not define, e.g. for
  `F=VelocityPerimeter`. Without a value the run aborts. Assignments in the program override them.
- `; LAYER n` comments set the layer. Without them a new layer starts where the path rises, as for
  G-code.
- The tool vector `A3= B3= C3=` orients the strand cross section. The rotary axes A, B and C are
  ignored.

## Inspect a toolpath

`--inspect` reads a program without meshing it, e.g. to choose `Width`, `Height` and `Sampling`:

```sh
PeriLab --inspect part.gcode
PeriLab --inspect part.mpf --type Sinumerik
```

`--type` is `Gcode` (default), `Kuka` or `Sinumerik`. For G-code, `--start_command`,
`--stop_command` and `--end_command` have the meaning of the keys in the `Gcode` section.
For Sinumerik programs, moves with an undefined feed variable only give a warning and are missing in
the print time. The result is one line of JSON:

| Key | |
|:---|:---|
| `layer_heights` | `dominant`, `min` and `max` height step between layers |
| `layer_count` | number of layers |
| `strand_width_hint` | median of the `;WIDTH:` comments of the slicer, `null` without them |
| `path_length` | length of the printed paths |
| `print_time` | time at the end of the last printed move in s |
| `max_print_speed` | fastest printed move (length per s), `null` without timed moves |
| `print_speeds` | `speed` and printed `path_length` for every speed |
| `bbox` | `min` and `max` corner of the printed paths |
| `paths` | points of the printed paths per layer, thinned out for large programs |

The HTTP API returns the same JSON:

```sh
curl -F program=@part.gcode -F type=Gcode http://localhost:3000/inspect
```

# Nodeset Input File Structure

The nodeset input file is a text file used to define sets of nodes in the simulation domain. The file has a header and subsequent lines representing individual node global IDs that belong to the nodeset. Below is an example of the structure:

## Header
The header of the nodeset input file specifies the format of the subsequent data columns. In this example, the header consists of the following column:

- `global_id`: Global ID of the node.

### Data Lines
The data lines represent individual nodes in the nodeset, with values corresponding to the columns specified in the header.

Example Data Lines:

```plaintext
header: global_id
1
2
11
12
```

# Rotational Symmetry

A rotationally symmetric part (e.g. a printed ring) can be computed from one slice. The mesh
contains only the nodes between 0 and `Sector Angle` about the axis; PeriLab adds the rotated
images of the slice as ghost nodes, so the slice behaves like the whole part. 2π / `Sector Angle`
must be an integer.

```yaml
Discretization:
  Type: "Text File"
  Input Mesh File: "slice.txt"
  Rotational Symmetry:
    Axis: "z"
    Sector Angle: 0.1963495   # 2π / 32
```

Supported are 3D thermal models, correspondence materials and the static additive
thermo-mechanics, serial only, without damage, contact or FEM.
