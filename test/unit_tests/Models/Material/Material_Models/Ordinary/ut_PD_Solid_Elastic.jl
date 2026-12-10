# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

#using Test
@testset "get_name&fe_support" begin
    @test parentmodule(PeriLab.ParameterSpec.lookup_model(:material, "PD Solid Elastic")) ===
          PeriLab.Solver_Manager.Model_Factory.Material.PD_Solid_Elastic
    @test !(PeriLab.Solver_Manager.Model_Factory.Material.PD_Solid_Elastic.fe_support())
end

using StaticArrays: SVector
include("../../tangent_test_helpers.jl")

@testset "tangent vs finite differences" begin
    PDE = PeriLab.Solver_Manager.Model_Factory.Material.PD_Solid_Elastic
    ET = PeriLab.Solver_Manager.Element_Tangent
    for (dof, symmetry) in ((2, "plane stress"), (2, "plane strain"), (3, "isotropic"))
        undeformed_bond = bond_element_setup(dof, 5)
        material = typed_block_material(Dict("Material Model" => "PD Solid Elastic",
                                             "Bulk Modulus" => 2.0,
                                             "Shear Modulus" => 1.0,
                                             "Symmetry" => symmetry); dof = dof)
        PDE.init_model([1], material.model, material, 1)
        η = [SVector{dof,Float64}(0.05 .* (rand(dof) .- 0.5)) for _ in 1:5]

        function forces(η)
            set_bond_displacements!(undeformed_bond, η)
            fields = PDE.model_fields(material.model, material)
            PDE.bond_forces!(fields.bond_force[1], material.model, fields, 1)
            return copy(fields.bond_force[1])
        end

        forces(η)
        tangent = ET.ElementTangent(Val(dof), Val(1))
        ET.resize_tangent!(tangent, 2:6)
        fields = PDE.model_fields(material.model, material)
        PDE.compute_tangent!(tangent, material.model, fields, 1)

        @test ET.has_tangent(typeof(material.model))
        @test ET.coupling_size(typeof(material.model)) == 1
        @test isapprox(tangent_matrix(tangent), numerical_bond_tangent(forces, η);
                       rtol = 1e-6, atol = 1e-9)

        # no intact bond: no forces, no tangent
        PeriLab.Data_Manager.get_bond_damage("NP1")[1] .= 0.0
        @test all(iszero, forces(η))
        PDE.compute_tangent!(tangent, material.model, fields, 1)
        @test all(iszero, tangent_matrix(tangent))
        @test fields.weighted_volume[1] == 0.0
    end
end
