# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

"""
    InputDeck

Typed declarations of PeriLab's fixed input sections and `read_input`, which
turns the `PeriLab:` part of a YAML deck into a validated `PeriLabInput`.
Model parameters (`Models`) are declared by the model modules and registered with `register_material` etc.
"""
module InputDeck

using ..ParameterSpec
using ..ParameterSpec: @params, req, opt, one_of, ParseContext, add_error!, join_path,
                       parse_section
import ..ParameterSpec: check!, derive
using ..PeriLabExceptions: @abort
using DataStructures: OrderedDict

include("discretization.jl")
include("blocks.jl")
include("solver.jl")
include("outputs.jl")
include("conditions.jl")
include("contact.jl")
include("input.jl")
include("generators.jl")

function __init__()
    ParameterSpec.register_base!(:contact, ContactBaseParams)
    ParameterSpec.register_one_of_type!(:solver, SolverOptions)
end

export read_input, PeriLabInput, SolverParams, SolverOptions, FallbackParams,
       solver_name, CalculationOptions, calculation_options, start_time, end_time,
       model_options, solver_steps,
       solver_step,
       BlockParams, DiscretizationParams, GcodeParams, KukaParams, SinumerikParams,
       BondFilterParams,
       register_bond_filter, bond_filter,
       SurfaceExtrusionParams, ExternalTopologyParams, block_by_id, block_angles,
       block_names_and_ids, mesh_scaling, gcode_block_ids, OutputParams, ComputeClassParams,
       check_for_duplicates, output_filenames, output_frequencies,
       fallback_output_frequencies, output_fieldnames,
       compute_names, active_computes,
       BoundaryConditionParams, bc_node_set_names, bc_step_ids,
       ContactInput, ContactBaseParams, ContactGroupParams, ContactGlobalsParams,
       contact_blocks, contact_search_frequency, FEMParams, FEMCouplingParams, fem_degree,
       SurfaceCorrectionParams

end
