# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

# Two correspondence blocks across a bond filter with `Allow Contact`: the faces must
# transmit compression, slide freely && open freely.

const NX, NY = 12, 16 # nodes; blocks y <= 7 && y >= 8, filter plane at y = 7.5

function write_contact_deck(name, ux, uy; filter = true,
                            material = "Correspondence Elastic")
    bond_filter = filter ? """
    Bond Filters:
      crack:
        Type: Rectangular_Plane
        Normal X: 0.0
        Normal Y: 1.0
        Normal Z: 0.0
        Lower Left Corner X: -1.0
        Lower Left Corner Y: 7.5
        Lower Left Corner Z: -1.0
        Bottom Unit Vector X: 1.0
        Bottom Unit Vector Y: 0.0
        Bottom Unit Vector Z: 0.0
        Bottom Length: $(NX + 2.0)
        Side Length: 2.0
        Allow Contact: true
""" : ""
    write(name * ".yaml",
          """
          PeriLab:
            Discretization:
              Type: Text File
              Input Mesh File: contact_mesh.txt
              Node Sets:
                bottom: "y < 2.5"
                top: "y > 12.5"
                lower_face: "y > 6.5 && y < 7.5"
                upper_face: "y > 7.5 && y < 8.5"
          $bond_filter
            Models:
              Pre Calculation Global:
                Deformed Bond Geometry: true
                Deformation Gradient: true
                Shape Tensor: true
              Material Models:
                Mat:
                  Material Model: $material
                  Symmetry: isotropic plane stress
                  Young's Modulus: 1000.0
                  Poisson's Ratio: 0.3
          $(material == "Correspondence Elastic" ? "        Zero Energy Control: Global" : "")
              Damage Models:
                Damage:
                  Damage Model: Critical Stretch
                  Critical Value: 10.0
            Blocks:
              block_1:
                Block ID: 1
                Material Model: Mat
                Damage Model: Damage
                Density: 1.0e-6
                Horizon: 3.015
              block_2:
                Block ID: 2
                Material Model: Mat
                Damage Model: Damage
                Density: 1.0e-6
                Horizon: 3.015
            Boundary Conditions:
              BC_1:
                Variable: Displacements
                Node Set: bottom
                Coordinate: x
                Value: 0.0
                Type: Dirichlet
              BC_2:
                Variable: Displacements
                Node Set: bottom
                Coordinate: y
                Value: 0.0
                Type: Dirichlet
              BC_3:
                Variable: Displacements
                Node Set: top
                Coordinate: x
                Value: $ux*t
                Type: Dirichlet
              BC_4:
                Variable: Displacements
                Node Set: top
                Coordinate: y
                Value: $uy*t
                Type: Dirichlet
            Compute Class Parameters:
              F_top:
                Compute Class: Node_Set_Data
                Calculation Type: Sum
                Node Set: top
                Variable: Forces
              F_bottom:
                Compute Class: Node_Set_Data
                Calculation Type: Sum
                Node Set: bottom
                Variable: Forces
              u_lower:
                Compute Class: Node_Set_Data
                Calculation Type: Maximum
                Node Set: lower_face
                Variable: Displacements
              u_upper:
                Compute Class: Node_Set_Data
                Calculation Type: Minimum
                Node Set: upper_face
                Variable: Displacements
              damage_face:
                Compute Class: Node_Set_Data
                Calculation Type: Minimum
                Node Set: lower_face
                Variable: Damage
            Solver:
              Initial Time: 0.0
              Final Time: 1.0
              Number of Steps: 4
              Damage Models: true
              Static:
                Maximum number of iterations: 100
                Residual tolerance: 1e-8
                Solution tolerance: 1e-8
                Residual scaling: 1000
                Linear Start Value: 0 0 0 0
            Outputs:
              Output1:
                Output File Type: CSV
                Output Filename: $name
                Output Frequency: 1
                Output Variables:
                  F_top: true
                  F_bottom: true
                  u_lower: true
                  u_upper: true
                  damage_face: true
          """)
end

# last row of the CSV output as Dict column => value
function last_csv_row(name)
    lines = readlines(name * ".csv")
    header = strip.(split(lines[1], ","))
    values = parse.(Float64, split(lines[end], ","))
    return Dict(zip(header, values))
end

function run_contact(name, ux, uy; kwargs...)
    write_contact_deck(name, ux, uy; kwargs...)
    PeriLab.run(name * ".yaml"; silent = true)
    result = last_csv_row(name)
    rm(name * ".yaml")
    rm(name * ".csv")
    return result
end

# Every node is prescribed: the lower half gets the rigid rotation R, the upper half in
# addition the approach d normal to the faces (before the rotation). Both halves are
# undeformed, so all forces are contact forces.
const N3 = 4 # node layers in 3D
# force on the upper half per dof for an approach of 0.05, from the unrotated formulation
const PRESSED_FORCE = Dict(2 => 492.95264029523605, 3 => 1033.7154822294)

function write_rigid_deck(name, R, d; material = "Correspondence Elastic", options = "")
    dof = size(R, 1)
    coordinates = ("x", "y", "z")[1:dof]
    bcs = ""
    for (set, approach) in (("lower", 0.0), ("upper", d)), i in 1:dof
        shift = -R[i, 2] * approach
        value = join(["($(R[i, j] - (i == j)))*$(coordinates[j])" for j in 1:dof], " + ")
        bcs *= """
    BC_$(set)_$i:
      Variable: Displacements
      Node Set: $set
      Coordinate: $(coordinates[i])
      Value: "$value + ($shift)"
      Type: Dirichlet
"""
    end
    symmetry = dof == 2 ? "isotropic plane stress" : "isotropic"
    write(name * ".yaml",
          """
PeriLab:
  Discretization:
    Type: Text File
    Input Mesh File: contact_mesh_$(dof)d.txt
    Node Sets:
      lower: "y < 7.5"
      upper: "y > 7.5"
    Bond Filters:
      crack:
        Type: Rectangular_Plane
        Normal X: 0.0
        Normal Y: 1.0
        Normal Z: 0.0
        Lower Left Corner X: -1.0
        Lower Left Corner Y: 7.5
        Lower Left Corner Z: -1.0
        Bottom Unit Vector X: 1.0
        Bottom Unit Vector Y: 0.0
        Bottom Unit Vector Z: 0.0
        Bottom Length: $(NX + 2.0)
        Side Length: $(N3 + 2.0)
        Allow Contact: true
  Models:
    Material Models:
      Mat:
        Material Model: $material
        Symmetry: $symmetry
        Young's Modulus: 1000.0
        Poisson's Ratio: $(material == "Bond-based Elastic" && dof == 3 ? 0.25 : 0.3)
$options
  Blocks:
    block_1:
      Block ID: 1
      Material Model: Mat
      Density: 1.0e-6
      Horizon: 3.015
    block_2:
      Block ID: 2
      Material Model: Mat
      Density: 1.0e-6
      Horizon: 3.015
  Boundary Conditions:
$bcs
  Compute Class Parameters:
    F_upper:
      Compute Class: Node_Set_Data
      Calculation Type: Sum
      Node Set: upper
      Variable: Forces
    F_lower:
      Compute Class: Node_Set_Data
      Calculation Type: Sum
      Node Set: lower
      Variable: Forces
  Solver:
    Initial Time: 0.0
    Final Time: 1.0e-6
    Number of Steps: 1
    Verlet:
      Safety Factor: 1.0
  Outputs:
    Output1:
      Output File Type: CSV
      Output Filename: $name
      Output Frequency: 1
      Output Variables:
        F_upper: true
        F_lower: true
""")
end

# node forces and the forces on both halves; with more than one rank only the latter
function run_rigid(R, d; ranks = 1, kwargs...)
    dof = size(R, 1)
    name = "rigid"
    write_rigid_deck(name, R, d; kwargs...)
    run_perilab(name, ranks, false)
    csv = last_csv_row(name)
    rm(name * ".yaml")
    rm(name * ".csv")
    half(set) = [csv["F_$set$c"] for c in ("x", "y", "z")[1:dof]]
    nodes = ranks == 1 ? copy(PeriLab.Data_Manager.get_field("Forces", "N")) : nothing
    return (; nodes, upper = half("upper"), lower = half("lower"))
end

rotation_2d(angle) = [cosd(angle) -sind(angle); sind(angle) cosd(angle)]
# Rodrigues' formula; an axis in no coordinate plane
function rotation_3d(angle, axis = [1.0, 2.0, 3.0] / sqrt(14.0))
    K = [0 -axis[3] axis[2]; axis[3] 0 -axis[1]; -axis[2] axis[1] 0]
    return [i == j for i in 1:3, j in 1:3] + sind(angle) * K + (1 - cosd(angle)) * K^2
end

folder_name = basename(@__FILE__)[1:(end - 3)]
cd("fullscale_tests/" * folder_name) do
    open("contact_mesh.txt", "w") do io
        println(io, "header: x y block_id volume")
        for y in 0:(NY - 1), x in 0:(NX - 1)
            println(io, "$x.0 $y.0 $(y < 8 ? 1 : 2) 1.0")
        end
    end
    d = 0.05
    # approach of the face rows (gap < 0) and the load in an intact model
    glued = run_contact("glued", 0.0, -d; filter = false)
    glued_gap = glued["u_uppery"] - glued["u_lowery"]

    for material in ("Correspondence Elastic", "Bond-based Elastic")
        compression = run_contact("compression", 0.0, -d; material)
        # the load is transmitted
        @test compression["F_topy"] > 0
        @test isapprox(compression["F_topy"], -compression["F_bottomy"]; rtol = 1e-4)
        # the faces only overlap by about the elastic approach of the intact model
        @test compression["u_uppery"] - compression["u_lowery"] > 2 * glued_gap
        # contact bonds count as broken in the damage index
        @test compression["damage_face"] > 0.3
        material == "Correspondence Elastic" &&
            @test isapprox(compression["F_topy"], glued["F_topy"]; rtol = 0.3)
    end

    # frictionless: no shear force across the plane
    glued_shear = run_contact("glued_shear", d, 0.0; filter = false)
    shear = run_contact("shear", d, 0.0)
    @test abs(shear["F_topx"]) < 1e-4 * abs(glued_shear["F_topx"])

    # opening: no force across the plane
    opening = run_contact("opening", 0.0, d)
    @test abs(opening["F_topy"]) < 1e-4 * glued["F_topy"]
    rm("contact_mesh.txt")

    # the contact is invariant to a rigid rotation of the model
    open("contact_mesh_2d.txt", "w") do io
        println(io, "header: x y block_id volume")
        for y in 0:(NY - 1), x in 0:(NX - 1)
            println(io, "$x.0 $y.0 $(y < 8 ? 1 : 2) 1.0")
        end
    end
    open("contact_mesh_3d.txt", "w") do io
        println(io, "header: x y z block_id volume")
        for z in 0:(N3 - 1), y in 4:11, x in 0:5
            println(io, "$x.0 $y.0 $z.0 $(y < 8 ? 1 : 2) 1.0")
        end
    end
    bond_associated = "        Bond Associated: true\n"
    for (material, options) in (("Correspondence Elastic", ""),
             ("Correspondence Elastic", bond_associated),
             ("Bond-based Elastic", ""), ("PD Solid Elastic", "")),
        rotation in (rotation_2d, rotation_3d)

        pressed = run_rigid(rotation(0), d; material, options)
        @test pressed.upper[2] ≈ PRESSED_FORCE[size(rotation(0), 1)]
        @test pressed.upper ≈ -pressed.lower
        scale = maximum(abs, pressed.nodes)
        # Bond Associated is not invariant to rotations itself, also without a filter
        # (2D: only the rotation by 90 degrees gives no force)
        not_invariant = options == bond_associated
        for angle in (1, 10, 90)
            force = maximum(abs, run_rigid(rotation(angle), 0.0; material, options).nodes)
            @test force<1e-8 * scale broken=not_invariant &&
                                           !(rotation === rotation_2d && angle == 90)
        end
        rotated = run_rigid(rotation(30), d; material, options)
        @test rotated.nodes≈pressed.nodes * rotation(30)' broken=not_invariant
        @test rotated.upper ≈ -rotated.lower
    end
    for R in (rotation_2d(30), rotation_3d(30))
        serial = run_rigid(R, d)
        parallel = run_rigid(R, d; ranks = 2)
        @test parallel.upper ≈ serial.upper
        @test parallel.lower ≈ serial.lower
    end
    rm("contact_mesh_2d.txt")
    rm("contact_mesh_3d.txt")
end
