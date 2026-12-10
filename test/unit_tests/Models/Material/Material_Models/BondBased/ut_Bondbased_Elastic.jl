# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

#using Test
using TimerOutputs
using LinearAlgebra: norm
using StaticArrays: SVector
#include("../../../../../../src/PeriLab.jl")
# #using .PeriLab

# const to = TimerOutput()

@testset "material_name" begin
    @test parentmodule(PeriLab.ParameterSpec.lookup_model(:material, "Bond-based Elastic")) ===
          PeriLab.Solver_Manager.Model_Factory.Material.Bondbased_Elastic
    @test !(PeriLab.Solver_Manager.Model_Factory.Material.Bondbased_Elastic.fe_support())
end
@testset "compute_model" begin
    nodes = 2

    PeriLab.Data_Manager.initialize_data()
    PeriLab.Data_Manager.set_num_controller(nodes)
    dof = 3
    PeriLab.Data_Manager.set_dof(dof)
    nn = PeriLab.Data_Manager.create_constant_node_scalar_field("Number of Neighbors",
                                                                Int64)
    nn[1] = 2
    nn[2] = 3
    h = PeriLab.Data_Manager.create_constant_node_scalar_field("Horizon", Float64)

    h[1:nodes] = 1:nodes
    bf = PeriLab.Data_Manager.create_constant_bond_vector_state("Bond Forces", Float64, dof)

    bdN,
    bdNP1 = PeriLab.Data_Manager.create_bond_scalar_state("Bond Damage", Float64;
                                                          default_value = 1)
    dbN,
    dbNP1 = PeriLab.Data_Manager.create_bond_vector_state("Deformed Bond Geometry", Float64,
                                                          dof; default_value = 1)
    dbdN,
    dbdNP1 = PeriLab.Data_Manager.create_bond_scalar_state("Deformed Bond Length", Float64)
    bg = PeriLab.Data_Manager.create_bond_vector_state("Bond Geometry", Float64, dof)
    bd = PeriLab.Data_Manager.create_constant_bond_scalar_state("Bond Length", Float64;
                                                                default_value = 1)
    for iID in 1:nodes
        dbdNP1[iID] .= 1 + (-1)^iID * 0.1
    end
    material = typed_block_material(Dict("Material Model" => "Bond-based Elastic",
                                         "Young's Modulus" => 1.0))
    PeriLab.Solver_Manager.Model_Factory.Material.Bondbased_Elastic.init_model(Vector{Int64}(1:nodes),
                                                                               material.model,
                                                                               material, 1)
    PeriLab.Solver_Manager.Model_Factory.Material.Bondbased_Elastic.compute_model(Vector{Int64}(1:nodes),
                                                                                  material.model,
                                                                                  material,
                                                                                  1,
                                                                                  0.0,
                                                                                  0.0)

    bf = PeriLab.Data_Manager.get_field("Bond Forces")
    @test isapprox(bf[1],
                   [
                       [-0.21220659078919374, -0.21220659078919374, -0.21220659078919374],
                       [-0.21220659078919374, -0.21220659078919374, -0.21220659078919374]
                   ])
    @test isapprox(bf[2],
                   [
                       [0.010851473392629237, 0.010851473392629237, 0.010851473392629237],
                       [0.010851473392629237, 0.010851473392629237, 0.010851473392629237],
                       [0.010851473392629237, 0.010851473392629237, 0.010851473392629237]
                   ])

    bf[1][1] = zero(bf[1][1])
    bf[1][2] = zero(bf[1][2])
    bf[2][1] = zero(bf[2][1])
    bf[2][2] = zero(bf[2][2])
    bf[2][3] = zero(bf[2][3])
    material = typed_block_material(Dict("Material Model" => "Bond-based Elastic",
                                         "Young's Modulus" => 1.0,
                                         "Symmetry" => "here is something"))
    PeriLab.Solver_Manager.Model_Factory.Material.Bondbased_Elastic.init_model(Vector{Int64}(1:nodes),
                                                                               material.model,
                                                                               material, 1)
    PeriLab.Solver_Manager.Model_Factory.Material.Bondbased_Elastic.compute_model(Vector{Int64}(1:nodes),
                                                                                  material.model,
                                                                                  material,
                                                                                  1,
                                                                                  0.0,
                                                                                  0.0)

    bf = PeriLab.Data_Manager.get_field("Bond Forces")

    @test isapprox(bf[1],
                   [
                       [-0.21220659078919374, -0.21220659078919374, -0.21220659078919374],
                       [-0.21220659078919374, -0.21220659078919374, -0.21220659078919374]
                   ])
    @test isapprox(bf[2],
                   [
                       [0.010851473392629237, 0.010851473392629237, 0.010851473392629237],
                       [0.010851473392629237, 0.010851473392629237, 0.010851473392629237],
                       [0.010851473392629237, 0.010851473392629237, 0.010851473392629237]
                   ])

    bf[1][1] = zero(bf[1][1])
    bf[1][2] = zero(bf[1][2])
    bf[2][1] = zero(bf[2][1])
    bf[2][2] = zero(bf[2][2])
    bf[2][3] = zero(bf[2][3])
    # plane strain is ignored in 3D (check_symmetry); build the material as in 2D
    material = typed_block_material(Dict("Material Model" => "Bond-based Elastic",
                                         "Young's Modulus" => 1.0,
                                         "Symmetry" => "plane strain"); dof = 2)
    PeriLab.Solver_Manager.Model_Factory.Material.Bondbased_Elastic.init_model(Vector{Int64}(1:nodes),
                                                                               material.model,
                                                                               material, 1)

    PeriLab.Solver_Manager.Model_Factory.Material.Bondbased_Elastic.compute_model(Vector{Int64}(1:nodes),
                                                                                  material.model,
                                                                                  material,
                                                                                  1,
                                                                                  0.0,
                                                                                  0.0)

    bf = PeriLab.Data_Manager.get_field("Bond Forces")

    @test isapprox(bf[1],
                   [
                       [-0.16976527263135502, -0.16976527263135502, -0.16976527263135502],
                       [-0.16976527263135502, -0.16976527263135502, -0.16976527263135502]
                   ])
    @test isapprox(bf[2],
                   [
                       [0.01736235742820678, 0.01736235742820678, 0.01736235742820678],
                       [0.01736235742820678, 0.01736235742820678, 0.01736235742820678],
                       [0.01736235742820678, 0.01736235742820678, 0.01736235742820678]
                   ])

    bf[1][1] = zero(bf[1][1])
    bf[1][2] = zero(bf[1][2])
    bf[2][1] = zero(bf[2][1])
    bf[2][2] = zero(bf[2][2])
    bf[2][3] = zero(bf[2][3])
    material = typed_block_material(Dict("Material Model" => "Bond-based Elastic",
                                         "Young's Modulus" => 1.0,
                                         "Symmetry" => "plane stress"); dof = 2)
    PeriLab.Solver_Manager.Model_Factory.Material.Bondbased_Elastic.init_model(Vector{Int64}(1:nodes),
                                                                               material.model,
                                                                               material, 1)
    PeriLab.Solver_Manager.Model_Factory.Material.Bondbased_Elastic.compute_model(Vector{Int64}(1:nodes),
                                                                                  material.model,
                                                                                  material,
                                                                                  1,
                                                                                  0.0,
                                                                                  0.0)

    bf = PeriLab.Data_Manager.get_field("Bond Forces")
    @test isapprox(bf[1][1][1], -0.15915494309189532)
    @test isapprox(bf[1][1][2], -0.15915494309189532)
    @test isapprox(bf[1][2][1], -0.15915494309189532)
    @test isapprox(bf[1][2][2], -0.15915494309189532)
    @test isapprox(bf[2][1][1], 0.016277210088943856)
    @test isapprox(bf[2][1][2], 0.016277210088943856)
    @test isapprox(bf[2][2][1], 0.016277210088943856)
    @test isapprox(bf[2][2][2], 0.016277210088943856)
end

include("../../tangent_test_helpers.jl")

@testset "tangent vs finite differences" begin
    BBE = PeriLab.Solver_Manager.Model_Factory.Material.Bondbased_Elastic
    ET = PeriLab.Solver_Manager.Element_Tangent
    for (dof, symmetry) in ((2, "plane stress"), (3, "isotropic"))
        undeformed_bond = bond_element_setup(dof, 4)
        material = typed_block_material(Dict("Material Model" => "Bond-based Elastic",
                                             "Young's Modulus" => 2.5,
                                             "Symmetry" => symmetry); dof = dof)
        BBE.init_model([1], material.model, material, 1)
        η = [SVector{dof,Float64}(0.05 .* (rand(dof) .- 0.5)) for _ in 1:4]

        function forces(η)
            set_bond_displacements!(undeformed_bond, η)
            fields = BBE.model_fields(material.model, material)
            BBE.bond_forces!(fields.bond_force[1], material.model, fields, 1)
            return copy(fields.bond_force[1])
        end

        set_bond_displacements!(undeformed_bond, η)
        tangent = ET.ElementTangent(Val(dof), Val(0))
        ET.resize_tangent!(tangent, 2:5)
        fields = BBE.model_fields(material.model, material)
        BBE.compute_tangent!(tangent, material.model, fields, 1)

        @test ET.has_tangent(typeof(material.model))
        @test isapprox(tangent_matrix(tangent), numerical_bond_tangent(forces, η);
                       rtol = 1e-6, atol = 1e-9)
        @test all(iszero, tangent.bond_stiffness[1])   # broken bond
    end
end
