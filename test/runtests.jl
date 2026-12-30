# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

using Test
using TestSetExtensions
using Aqua
using Logging
using MPI
import PeriLab
Logging.disable_logging(Logging.Warn)
# the expected error messages of @test_throws tests would look like failures; @test_logs
# and PeriLab.run install their own loggers
global_logger(NullLogger())

include("helper.jl")

MPI.Init()

# PERILAB_TEST_GROUP runs one part of the tests (the CI jobs run the parts in parallel):
# unit, fullscale_a, fullscale_b or examples; all parts by default
const TEST_GROUP = get(ENV, "PERILAB_TEST_GROUP", "all")
TEST_GROUP in ("all", "unit", "fullscale_a", "fullscale_b", "examples") ||
    error("Unknown PERILAB_TEST_GROUP \"$TEST_GROUP\"")
run_group(group) = TEST_GROUP in ("all", group)

@testset ExtendedTestSet "PeriLab" begin
    if run_group("unit")
        @testset "ut_perilab" begin
            include("unit_tests/ut_perilab.jl")
        end
        @testset "ut_docs_references" begin
            include("unit_tests/ut_docs_references.jl")
        end
        @testset "Aqua" begin
            Aqua.test_all(PeriLab, ambiguities = false,
                          stale_deps = (ignore = [:ZipArchives],))
        end
        @testset "unit_tests" begin
            @testset "FEM" begin
                @testset "ut_FEM_routines" begin
                    include("unit_tests/FEM/ut_FEM_routines.jl")
                end
                @testset "ut_FEM_Factory" begin
                    include("unit_tests/FEM/ut_FEM_Factory.jl")
                end
                @testset "ut_Lagrange_element" begin
                    include("unit_tests/FEM/Element_formulation/ut_lagrange_element.jl")
                end
                @testset "ut_Arlequin" begin
                    include("unit_tests/FEM/Coupling/ut_Arlequin.jl")
                end
            end
            @testset "Compute" begin
                @testset "ut_compute_global_values" begin
                    include("unit_tests/Compute/ut_compute_global_values.jl")
                end
                @testset "ut_compute_field_values" begin
                    include("unit_tests/Compute/ut_compute_field_values.jl")
                end
            end
            @testset "Support" begin
                @testset "Parameters" begin
                    @testset "ParameterSpec" begin
                        include("unit_tests/Support/Parameters/Spec/spec_tests.jl")
                    end
                    @testset "InputDeck" begin
                        include("unit_tests/Support/Parameters/Input/input_tests.jl")
                    end
                end

                @testset "ut_helpers" begin
                    include("unit_tests/Support/ut_helpers.jl")
                end

                @testset "ut_geometry" begin
                    include("unit_tests/Support/ut_geometry.jl")
                end
            end
            @testset "Surface Correction" begin
                @testset "ut_Surface_correction" begin
                    include("unit_tests/Surface_correction/ut_Surface_correction.jl")
                end
            end
            @testset "Core" begin
                @testset "ut_data_manager" begin
                    include("unit_tests/Core/ut_data_manager.jl")
                end
                @testset "ut_block_models_store" begin
                    include("unit_tests/Core/ut_block_models_store.jl")
                end
                @testset "ut_data_manager" begin
                    include("unit_tests/Core/Model_reduction/ut_Model_reduction.jl")
                end

                @testset "ut_influence_function" begin
                    include("unit_tests/Core/ut_Influence_function.jl")
                end
                @testset "Solver" begin
                    @testset "ut_Solver_control" begin
                        include("unit_tests/Core/Solver/ut_Solver_control.jl")
                    end

                    @testset "ut_Verlet" begin
                        include("unit_tests/Core/Solver/ut_Verlet.jl")
                    end
                    @testset "ut_solver_plugin" begin
                        include("unit_tests/Core/Solver/ut_solver_plugin.jl")
                    end
                    @testset "ut_time_loop" begin
                        include("unit_tests/Core/Solver/ut_time_loop.jl")
                    end
                    @testset "Matrix" begin
                        include("unit_tests/Core/Solver/Matrix/matrix_helper.jl")
                        include("unit_tests/Core/Solver/Matrix/ut_Matrix_Assembly.jl")
                        include("unit_tests/Core/Solver/Matrix/ut_Operators.jl")
                        include("unit_tests/Core/Solver/Matrix/ut_BiCGStab.jl")
                        include("unit_tests/Core/Solver/Matrix/ut_Elements.jl")
                        include("unit_tests/Core/Solver/Matrix/ut_matrix_verlet_params.jl")
                        include("unit_tests/Core/Solver/Matrix/ut_static_thermomechanics.jl")
                        # needs the licensed matrix elements (like the additive tests)
                        include("unit_tests/Core/Solver/Matrix/ut_perilab_correspondence.jl")
                    end
                end
                @testset "Module_inclusion" begin
                    include("unit_tests/Core/Module_inclusion/ut_set_Modules.jl")
                end
                @testset "ut_BC_manager" begin
                    include("unit_tests/Core/ut_BC_manager.jl")
                end
            end
            @testset "IO" begin
                @testset "ut_exodus_export" begin
                    include("unit_tests/IO/ut_exodus_export.jl")
                end
                @testset "ut_read_inputdeck" begin
                    include("unit_tests/IO/ut_read_inputdeck.jl")
                end
                @testset "ut_IO" begin
                    include("unit_tests/IO/ut_IO.jl")
                end

                @testset "ut_mesh_data" begin
                    include("unit_tests/IO/ut_mesh_data.jl")
                end

                @testset "ut_bond_filter" begin
                    include("unit_tests/IO/ut_bond_filter.jl")
                end

                @testset "ut_gcode_mesh" begin
                    include("unit_tests/IO/ut_gcode_mesh.jl")
                end
                @testset "ut_exodus_mesh" begin
                    include("unit_tests/IO/ut_exodus_mesh.jl")
                end
                @testset "ut_rotational_symmetry" begin
                    include("unit_tests/IO/ut_rotational_symmetry.jl")
                end
            end
            @testset "MPI" begin
                @testset "ut_MPI" begin
                    include("unit_tests/MPI_communication/ut_MPI_call.jl")
                end
                @testset "test_MPI_matrix" begin
                    # halo exchange of PD_Matrix (3 ranks: arbitrary ghost order, end ranks)
                    run_mpi_test("test_MPI_matrix.jl", 3, false, "multifunctional_test")
                end
            end

            @testset "Models" begin
                @testset "ut_templates" begin
                    include("unit_tests/Models/ut_templates.jl")
                end
                @testset "Additive" begin
                    @testset "ut_Additive_Factory" begin
                        include("unit_tests/Models/Additive/ut_Additive_Factory.jl")
                    end
                end
                @testset "Contact" begin
                    @testset "ut_Contact_Factory" begin
                        include("unit_tests/Models/Contact/ut_Contact_Factory.jl")
                    end
                    @testset "ut_Contact_search" begin
                        include("unit_tests/Models/Contact/ut_Contact_search.jl")
                    end
                    @testset "ut_Penalty_model" begin
                        include("unit_tests/Models/Contact/ut_Penalty_model.jl")
                    end
                end

                @testset "Degradation" begin
                    @testset "ut_Degradation_Factory" begin
                        include("unit_tests/Models/Degradation/ut_Degradation_Factory.jl")
                    end
                end
                @testset "Thermal" begin
                    @testset "ut_Thermal_Factory" begin
                        include("unit_tests/Models/Thermal/ut_Thermal_Factory.jl")
                    end
                    @testset "ut_Thermal_Flow" begin
                        include("unit_tests/Models/Thermal/ut_Thermal_flow.jl")
                    end
                    @testset "ut_STVD_Flow" begin
                        include("unit_tests/Models/Thermal/ut_STVD_flow.jl")
                    end
                    @testset "ut_Thermal_Expansion" begin
                        include("unit_tests/Models/Thermal/ut_Thermal_expansion.jl")
                    end
                    @testset "ut_Heat_transfer" begin
                        include("unit_tests/Models/Thermal/ut_Heat_transfer.jl")
                    end
                    @testset "ut_HETVAL" begin
                        include("unit_tests/Models/Thermal/ut_HETVAL.jl")
                    end
                end

                @testset "ut_Model_Factory" begin
                    include("unit_tests/Models/ut_Model_Factory.jl")
                end
                @testset "ut_block_models" begin
                    include("unit_tests/Models/ut_block_models.jl")
                end
                @testset "ut_Pre_calculation" begin
                    include("unit_tests/Models/Pre_calculation/ut_pre_bond_associated_correspondence.jl")
                    include("unit_tests/Models/Pre_calculation/ut_shape_tensor_detach.jl")
                end
                @testset "ut_Damage" begin
                    include("unit_tests/Models/Damage/ut_Damage_Factory.jl")
                    include("unit_tests/Models/Damage/ut_Energy_release.jl")
                    include("unit_tests/Models/Damage/ut_block_damage.jl")
                    include("unit_tests/Models/Damage/ut_Energy_release_aniso.jl")
                end
                @testset "ut_Material" begin
                    @testset "ut_Material_Factory" begin
                        include("unit_tests/Models/Material/ut_Material_Factory.jl")
                    end
                    @testset "ut_control" begin
                        include("unit_tests/Models/Material/Zero_Energy_Control/ut_Global_Zero_Energy_Control.jl")
                    end
                    @testset "ut_material_basis" begin
                        include("unit_tests/Models/Material/ut_material_basis.jl")
                    end
                    @testset "ut_block_material" begin
                        include("unit_tests/Models/Material/ut_block_material.jl")
                    end
                    @testset "ut_bond_based" begin
                        include("unit_tests/Models/Material/Material_Models/BondBased/ut_1D_Bondbased_Elastic.jl")
                        include("unit_tests/Models/Material/Material_Models/BondBased/ut_Bondbased_Elastic.jl")
                        include("unit_tests/Models/Material/Material_Models/BondBased/ut_Unified_Bondbased_Elastic.jl")
                    end
                    @testset "ut_correspondence" begin
                        include("unit_tests/Models/Material/Material_Models/Correspondence/ut_Correspondence.jl")
                        include("unit_tests/Models/Material/Material_Models/Correspondence/ut_Correspondence_Plastic.jl")
                        include("unit_tests/Models/Material/Material_Models/Correspondence/ut_Correspondence_UMAT.jl")
                        include("unit_tests/Models/Material/Material_Models/Correspondence/ut_Correspondence_VUMAT.jl")
                        include("unit_tests/Models/Material/Material_Models/Correspondence/ut_Bond_Associated_Correspondence.jl")
                    end
                    @testset "ut_ordinary" begin
                        include("unit_tests/Models/Material/Material_Models/Ordinary/ut_ordinary.jl")
                        include("unit_tests/Models/Material/Material_Models/Ordinary/ut_PD_Solid_Elastic.jl")
                        include("unit_tests/Models/Material/Material_Models/Ordinary/ut_PD_Solid_Plastic.jl")
                    end
                end
            end
            @testset "Logging" begin
                include("unit_tests/IO/ut_logging.jl")
            end
            @testset "ut_run_guards" begin
                include("unit_tests/IO/ut_run_guards.jl")
            end
        end
    end

    Logging.disable_logging(Logging.Debug)
    if run_group("fullscale_a")
        @testset "fullscale_tests_a" begin
            @testset "test_reload" begin
                include("fullscale_tests/test_reload/test_reload.jl")
            end
            @testset "test_linear_static_matrix_based" begin
                include("fullscale_tests/test_linear_static_matrix_based_solver/test_linear_static_matrix_based_solver.jl")
                include("fullscale_tests/test_additive_static_tm/test_additive_static_tm.jl")
                include("fullscale_tests/test_rotational_symmetry/test_rotational_symmetry.jl")
            end
            @testset "test_Newmark" begin
                include("fullscale_tests/test_Newmark/test_Newmark.jl")
            end
            @testset "test_surface_correction" begin
                include("fullscale_tests/test_Surface_Correction/test_Surface_Correction.jl")
            end
            @testset "test_global_variables" begin
                include("fullscale_tests/test_global_variables/test_global_variables.jl")
            end
            @testset "test_multistep" begin
                include("fullscale_tests/test_Multistep/test_Multistep.jl")
            end
            @testset "test_dry_run" begin
                include("fullscale_tests/test_dry_run/test_dry_run.jl")
            end
            @testset "test_two_block" begin
                include("fullscale_tests/test_two_block/test_two_block.jl")
            end
            @testset "test_symmetry" begin
                include("fullscale_tests/test_symmetry/test_symmetry.jl")
            end
            @testset "test_additive_simple" begin
                include("fullscale_tests/test_Additive/test_Additive.jl")
            end
            @testset "test_matrix_based_additive" begin
                include("fullscale_tests/test_matrix_based_additive/test_matrix_based_additive.jl")
            end
            @testset "test_heat_transfer" begin
                include("fullscale_tests/test_heat_transfer/test_heat_transfer.jl")
            end
            @testset "test_BCs" begin
                include("fullscale_tests/test_BCs/test_BCs.jl")
            end
            # @testset "test_body_force" begin
            #     include("fullscale_tests/test_body_force/test_body_force.jl")
            # end
            @testset "test_PD_Solid_Elastic" begin
                include("fullscale_tests/test_PD_Solid_Elastic/test_PD_Solid_Elastic.jl")
            end
            @testset "test_PD_Solid_Plastic" begin
                include("fullscale_tests/test_PD_solid_plastic/test_PD_solid_plastic.jl")
            end
            @testset "test_material_pause" begin
                include("fullscale_tests/test_material_pause/test_material_pause.jl")
            end
            @testset "test_UMAT_damage" begin
                include("fullscale_tests/test_UMAT_damage/test_UMAT_damage.jl")
            end
            @testset "test_plastic_unloading" begin
                include("fullscale_tests/test_plastic_unloading/test_plastic_unloading.jl")
            end
            @testset "test_calculation" begin
                include("fullscale_tests/test_calculation/test_calculation.jl")
            end
            @testset "test_Critical_stretch" begin
                include("fullscale_tests/test_critical_stretch/test_critical_stretch.jl")
            end
            @testset "test_bond_value_export" begin
                include("fullscale_tests/test_bond_value_export/test_bond_value_export.jl")
            end
            @testset "test_critical_energy" begin
                include("fullscale_tests/test_critical_energy/test_critical_energy.jl")
            end
        end
    end
    if run_group("fullscale_b")
        @testset "fullscale_tests_b" begin
            @testset "test_MPI_batch" begin
                include("fullscale_tests/test_MPI_batch.jl")
            end
            @testset "test_thermal_expansion" begin
                include("fullscale_tests/test_thermal_expansion/test_thermal_expansion.jl")
            end
            @testset "test_thermal_flow" begin
                include("fullscale_tests/test_thermal_flow/test_thermal_flow.jl")
            end
            @testset "test_thermal_guards" begin
                include("fullscale_tests/test_thermal_guards/test_thermal_guards.jl")
            end
            @testset "test_stvd_flow" begin
                include("fullscale_tests/test_stvd_flow/test_stvd_flow.jl")
            end
            @testset "test_thermal_decomp" begin
                include("fullscale_tests/test_thermal_decomp/test_thermal_decomp.jl")
            end
            @testset "test_Correspondence_Elastic" begin
                include("fullscale_tests/test_Correspondence_Elastic/test_Correspondence_Elastic.jl")
            end
            @testset "test_Correspondence_Elastic_with_zero_E_control" begin
                include("fullscale_tests/test_correspondence_elastic_with_zero_E_control/test_correspondence_elastic_with_zero_E_control.jl")
            end
            @testset "test_Correspondence_Elastic_3D" begin
                include("fullscale_tests/test_correspondence_elastic_3D/test_correspondence_elastic_3D.jl")
            end
            @testset "test_DCB" begin
                include("fullscale_tests/test_DCB/test_DCB.jl")
            end
            @testset "test_aniso_damage" begin
                include("fullscale_tests/test_aniso_damage/test_aniso_damage.jl")
            end
            @testset "test_3D_aniso_material" begin
                include("fullscale_tests/test_3D_aniso_material/test_3D_aniso_material.jl")
            end
            @testset "test_Craig_Bampton" begin
                include("fullscale_tests/test_Craig_Bampton/test_Craig_Bampton.jl")
            end
            @testset "test_point_wise_material" begin
                include("fullscale_tests/test_point_wise_material/test_point_wise_material.jl")
            end
            @testset "test_FEM" begin
                include("fullscale_tests/test_FEM/test_FEM.jl")
            end
            @testset "test_model_reduction_Verlet_matrix" begin
                include("fullscale_tests/test_model_reduction_Verlet_matrix/test_model_reduction_Verlet_matrix.jl")
            end
            @testset "test_retained_node_sets" begin
                include("fullscale_tests/test_retained_node_sets/test_retained_node_sets.jl")
            end
            @testset "test_youngs_modulus_table" begin
                include("fullscale_tests/test_youngs_modulus_table/test_youngs_modulus_table.jl")
            end
            @testset "test_matrix_backend" begin
                # distributed PD_Matrix backend, needs the licensed matrix elements
                include("fullscale_tests/test_matrix_backend/test_matrix_backend.jl")
            end
            @testset "test_large_model_matrix_model_based" begin
                include("fullscale_tests/test_large_model_matrix_based/test_large_model_matrix_based.jl")
            end
            @testset "test_FEM_coupling" begin
                include("fullscale_tests/test_FEM_Coupling/test_FEM_Coupling.jl")
            end
            @testset "test_bond_based_elastic" begin
                include("fullscale_tests/test_Bond_Based_Elastic/test_Bond_Based_Elastic.jl")
            end
            @testset "test_PD_Solid_Elastic_3D" begin
                include("fullscale_tests/test_PD_solid_elastic_3D/test_PD_solid_elastic_3D.jl")
            end
            @testset "test_penalty_contact" begin
                include("fullscale_tests/test_Penalty_Contact/test_Penalty_Contact.jl")
            end
            @testset "test_bond_filter_contact" begin
                include("fullscale_tests/test_bond_filter_contact/test_bond_filter_contact.jl")
            end
        end
    end
    if run_group("examples")
        @testset "examples" begin
            # every example of examples/examples.yaml, see examples_tests.jl
            include("examples_tests.jl")
        end
    end
end

Logging.disable_logging(Logging.Warn)

MPI.Finalize()

#cleanup
rm("tmp", force = true, recursive = true)
run(`find . -name "*.log" -type f -delete`)
