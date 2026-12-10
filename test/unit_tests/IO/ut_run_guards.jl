# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

# Checks that make PeriLab stop or warn instead of writing wrong results, the run summary,
# the log location and the parameter schema export.
using Test

const RG_DM = PeriLab.Data_Manager
const RG_LM = PeriLab.Logging_Module

@testset "log file in the output folder" begin
    log = RG_LM.set_log_file("decks/model.yaml", false, 0, 1, "results")
    @test startswith(log, joinpath("results", "model_")) && endswith(log, ".log")
    @test startswith(RG_LM.set_log_file("decks/model.yaml", false, 0, 1), "decks/model_")
    @test RG_LM.set_log_file("decks/model.yaml", false, 1, 2, "results") == ""
    @test endswith(RG_LM.set_log_file("decks/model.yaml", true, 1, 2, "results"),
                   "_2.1.log")
end

@testset "run summary" begin
    previous = global_logger()
    mktempdir() do dir
        deck = joinpath(dir, "model.yaml")
        RG_LM.init_logging(deck, false, true, 0, 1, joinpath(dir, "out"))
        RG_LM.reset_run_stats!()
        RG_LM.count_step!(0.1)
        RG_LM.count_step!(0.2)
        RG_LM.write_summary(; status = "aborted", error = "a \"b\"\nsecond line",
                            commit = "abc", licensed = ["M1", "M2"], ranks = 2,
                            runtime = 1.3, outputs = ["x.e", "y.csv"],
                            nan_detected = true)
        RG_LM.restore_stderr()
        global_logger(previous)
        lines = readlines(RG_LM.get_log_file())
        @test dirname(RG_LM.get_log_file()) == joinpath(dir, "out")
        @test lines[(end - 3):end] == ["[Summary] status=aborted error=\"a 'b'\"",
            "[Summary] commit=abc licensed_modules=M1,M2 ranks=2 nodes=0",
            "[Summary] steps=2 dt_min=1.000000e-01 dt_max=2.000000e-01 runtime_s=1.3 warnings=0 nan_detected=true",
            "[Summary] outputs=x.e,y.csv"]
    end
end

@testset "NaN in an output at an active node aborts" begin
    RG_DM.initialize_data()
    RG_DM.set_num_controller(3)
    RG_DM.set_dof(2)
    RG_DM.set_distribution([1, 2, 3])
    T = RG_DM.create_node_scalar_field("Temperature", Float64)[2]
    active = RG_DM.create_constant_node_scalar_field("Active", Bool; default_value = true)
    out = Dict("Temperature" => Dict("fieldname" => "Temperature", "time" => "NP1",
                    "dof" => 1))
    PeriLab.IO.check_finite_outputs(out, 0.0)
    T[2] = NaN
    active[2] = false
    # inactive nodes may hold NaN ("undefined")
    PeriLab.IO.check_finite_outputs(out, 0.0)
    active[2] = true
    PeriLab.Helpers.NAN_DETECTED[] = false
    @test_throws PeriLab.PeriLabError PeriLab.IO.check_finite_outputs(out, 0.0)
    @test PeriLab.Helpers.NAN_DETECTED[]
end

@testset "fields with an undefined value (Inf, NaN) are not checked" begin
    # e.g. HDT Overprint Time = Inf: the node is never overprinted
    RG_DM.initialize_data()
    RG_DM.set_num_controller(2)
    RG_DM.set_dof(2)
    RG_DM.set_distribution([1, 2])
    t = RG_DM.create_constant_node_scalar_field("HDT Overprint Time", Float64)
    RG_DM.create_constant_node_scalar_field("Active", Bool; default_value = true)
    t[2] = Inf
    out = Dict("HDT Overprint Time" => Dict("fieldname" => "HDT Overprint Time",
                    "time" => "Constant", "dof" => 1))
    @test_throws PeriLab.PeriLabError PeriLab.IO.check_finite_outputs(out, 0.0)
    RG_DM.allow_nonfinite("HDT Overprint Time")
    PeriLab.IO.check_finite_outputs(out, 0.0)
    RG_DM.initialize_data() # a new run checks it again
    @test !RG_DM.nonfinite_allowed("HDT Overprint Time")
end

@testset "global force jumps by orders of magnitude" begin
    history = PeriLab.IO.force_history
    empty!(history)
    for v in (0.0, 1.0, 3.0, 2.5)
        PeriLab.IO.check_force_jump("F", v)
    end
    @test history["F"] == 3.0
    PeriLab.IO.check_force_jump("F", [10.0, -600.0])
    @test history["F"] == -1.0 # warned (once)
    PeriLab.IO.check_force_jump("F", 1e6)
    @test history["F"] == -1.0
end

@testset "Static solver refuses MPI" begin
    ctx = PeriLab.ParameterSpec.ParseContext()
    params = PeriLab.ParameterSpec.parse_section(PeriLab.InputDeck.SolverParams,
                                                 Dict{String,Any}("Initial Time" => 0.0,
                                                                  "Final Time" => 1.0,
                                                                  "Static" => Dict{String,
                                                                       Any}()),
                                                 "Solver", ctx)
    RG_DM.initialize_data()
    RG_DM.set_max_rank(2)
    @test_throws PeriLab.PeriLabError PeriLab.Solver_Manager.Static_Solver.init_solver(params.options,
                                                                                       params,
                                                                                       ["Material"],
                                                                                       Dict{String,
                                                                                            PeriLab.Solver_Manager.Boundary_Conditions.BoundaryCondition}(),
                                                                                       Dict{Int64,
                                                                                            Vector{Int64}}())
    RG_DM.set_max_rank(1)
end

@testset "parameter schema contains every registered model" begin
    PS = PeriLab.ParameterSpec
    schema = JSON.json(PeriLab.parameter_schema())
    names = [name
             for category in (:material, :damage, :thermal, :additive, :degradation,
                 :contact, :solver, :pre_calculation)
             for name in PS.registered_names(category)]
    @test length(names) > 30
    missing_names = filter(name -> !occursin("\"$name\"", schema), names)
    isempty(missing_names) || @error "not in the schema: $missing_names"
    @test isempty(missing_names)
    @test occursin("x-perilab-when", schema) && occursin("\"default\"", schema)
end

@testset "version info" begin
    line, license_error = PeriLab.version_info()
    @test startswith(line, "PeriLab $(PeriLab.PERILAB_VERSION) commit=")
    @test isnothing(license_error)
end
