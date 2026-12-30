# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

using Test

module UTLoopSolver
import PeriLab
using PeriLab.ParameterSpec: @params
using PeriLab.InputDeck: SolverOptions, SolverParams, start_time, end_time
using PeriLab.Solver_Manager: TimeWindow, SolverRun, SolverContext, StepClock, StepFailed
import PeriLab.Solver_Manager: prepare_solver, time_step!
const DM = PeriLab.Data_Manager

@params "Solver of the time loop tests" struct UTLoopParams <: SolverOptions
    "Number of steps"
    steps::Int64 = opt("Steps"; default = 4, min = 1)
    "Step that fails"
    fail_at::Int64 = opt("Fail At"; default = 0)
    "Step that cancels the run"
    cancel_at::Int64 = opt("Cancel At"; default = 0)
    "Step that reports damage"
    damage_at::Int64 = opt("Damage At"; default = 0)
    "Adds the load of every step"
    accumulate::Bool = opt("Accumulate"; default = false)
end

struct UTLoopWorkspace
    clocks::Vector{StepClock}
    start_load::Float64
end

const WORKSPACES = UTLoopWorkspace[]

function init_solver(options::UTLoopParams, params::SolverParams, models, bcs, block_nodes)
    t0 = start_time(params, DM.get_current_time())
    t1 = end_time(params, DM.get_current_time())
    return TimeWindow(t0, t1, (t1 - t0) / options.steps, options.steps), nothing
end

function prepare_solver(run::SolverRun{UTLoopParams}, ctx::SolverContext)
    load = DM.has_key("External Force Densities") ?
           DM.get_field("External Force Densities")[1, 1] : 0.0
    ws = UTLoopWorkspace(StepClock[], load)
    push!(WORKSPACES, ws)
    return ws
end

function time_step!(ws::UTLoopWorkspace, run::SolverRun{UTLoopParams}, ctx::SolverContext,
                    clock::StepClock)
    push!(ws.clocks, clock)
    o = run.params.options
    DM.get_field("Displacements", "NP1") .= clock.idt
    clock.idt == o.damage_at && (DM.get_damage("NP1")[1] = 0.5)
    clock.idt == o.cancel_at && DM.set_cancel(true)
    o.accumulate && (DM.get_field("External Force Densities") .+= 1.0)
    clock.idt == o.fail_at && return StepFailed("UT failure")
    return nothing
end
end

const UTL_SM = PeriLab.Solver_Manager
const UTL_BC = UTL_SM.Boundary_Conditions.BoundaryCondition
const UTL_DM = PeriLab.Data_Manager

function utl_data()
    UTL_DM.initialize_data()
    UTL_DM.set_num_controller(3)
    UTL_DM.set_dof(2)
    UTL_DM.create_constant_node_scalar_field("Active", Bool; default_value = true)
    UTL_DM.create_node_vector_field("Displacements", Float64, 2)
    UTL_DM.create_node_scalar_field("Damage", Float64)
    UTL_DM.set_cancel(false)
    empty!(UTLoopSolver.WORKSPACES)
end

function utl_run(solver::Dict{String,Any}; models = ["Material"],
                 extra = Dict{String,Any}(),
                 times = Dict{String,Any}("Initial Time" => 0.0, "Final Time" => 1.0))
    ctx = PeriLab.ParameterSpec.ParseContext()
    deck = merge(times, Dict{String,Any}("UT Loop" => solver), extra)
    params = PeriLab.ParameterSpec.parse_section(PeriLab.InputDeck.SolverParams, deck,
                                                 "Solver", ctx)
    @test isempty(ctx.errors)
    return UTL_SM.create_run(params, models, models,
                             PeriLab.InputDeck.calculation_options(params),
                             Dict{String,UTL_BC}(), Dict{Int64,Vector{Int64}}())
end

function utl_ctx(writes; fallback_output_frequency = (nsteps, dt, fallback_dt) -> nothing)
    write = (rf, t, max_damage, outputs) -> (push!(writes, (t, max_damage)); rf)
    return UTL_SM.SolverContext(Dict{Int64,Vector{Int64}}(), Dict{String,UTL_BC}(),
                                Dict{Int64,Dict{}}(), Dict[], write, true,
                                fallback_output_frequency)
end

function utl_with_solver(f)
    PeriLab.ParameterSpec.register_solver("UT Loop", UTLoopSolver.UTLoopParams)
    try
        utl_data()
        f()
    finally
        delete!(PeriLab.ParameterSpec.REGISTRY[:solver], "UT Loop")
    end
end

@testset "time_loop runs nsteps + 1 steps" begin
    utl_with_solver() do
        writes = Tuple{Float64,Float64}[]
        result = UTL_SM.solver(utl_run(Dict{String,Any}("Steps" => 4)), utl_ctx(writes))
        @test result == Dict[]
        clocks = only(UTLoopSolver.WORKSPACES).clocks
        @test [c.idt for c in clocks] == 1:5
        @test [c.time for c in clocks] ≈ [0.0, 0.25, 0.5, 0.75, 1.0]
        @test [c.step_time for c in clocks] ≈ [0.0, 0.25, 0.5, 0.75, 1.0]
        @test all(c -> c.dt == 0.25, clocks)
        @test first.(writes) ≈ [0.0, 0.25, 0.5, 0.75, 1.0]
        @test all(w -> w[2] == 0.0, writes)
        @test UTL_DM.get_current_time() == 1.0
        @test !UTL_DM.get_cancel()
    end
end

@testset "time_loop stops on cancel after writing the step" begin
    utl_with_solver() do
        writes = Tuple{Float64,Float64}[]
        UTL_SM.solver(utl_run(Dict{String,Any}("Cancel At" => 2)), utl_ctx(writes))
        @test length(only(UTLoopSolver.WORKSPACES).clocks) == 2
        @test first.(writes) ≈ [0.0, 0.25]
        @test UTL_DM.get_current_time() == 1.0
    end
end

@testset "time_loop passes max damage and cancels at the damage limit" begin
    utl_with_solver() do
        writes = Tuple{Float64,Float64}[]
        run = utl_run(Dict{String,Any}("Damage At" => 3); models = ["Material", "Damage"],
                      extra = Dict{String,Any}("Maximum Damage" => 0.4))
        UTL_SM.solver(run, utl_ctx(writes))
        @test last.(writes) == [0.0, 0.0, 0.5]
        @test UTL_DM.get_cancel()
    end
end

@testset "time_loop ignores damage without damage models" begin
    utl_with_solver() do
        writes = Tuple{Float64,Float64}[]
        UTL_SM.solver(utl_run(Dict{String,Any}("Damage At" => 2)), utl_ctx(writes))
        @test all(w -> w[2] == 0.0, writes) && length(writes) == 5
    end
end

@testset "a failed step without fallback is discarded and aborts" begin
    utl_with_solver() do
        writes = Tuple{Float64,Float64}[]
        @test_throws PeriLab.PeriLabError UTL_SM.solver(utl_run(Dict{String,Any}("Fail At" =>
                                                                                     3)),
                                                        utl_ctx(writes))
        @test length(only(UTLoopSolver.WORKSPACES).clocks) == 3
        @test first.(writes) ≈ [0.0, 0.25]
        @test all(UTL_DM.get_field("Displacements", "NP1") .== 0)
        @test all(UTL_DM.get_field("Displacements", "N") .== 2)
    end
end

@testset "reset_NP1 restores the state after switch_NP1_to_N" begin
    UTL_DM.initialize_data()
    UTL_DM.set_num_controller(2)
    UTL_DM.set_dof(2)
    UTL_DM.create_constant_node_scalar_field("Active", Bool; default_value = true)
    UTL_DM.create_node_scalar_field("A", Float64)
    UTL_DM.get_field("A", "NP1") .= 3.0
    UTL_DM.switch_NP1_to_N()
    UTL_DM.get_field("A", "NP1") .= 7.0
    UTL_DM.reset_NP1()
    @test UTL_DM.get_field("A", "NP1") == [0.0, 0.0]
    @test UTL_DM.get_field("A", "N") == [3.0, 3.0]
end

@testset "every evaluation of a step starts from the same state" begin
    UTL_DM.initialize_data()
    UTL_DM.set_num_controller(2)
    UTL_DM.set_dof(2)
    UTL_DM.create_constant_node_scalar_field("Active", Bool; default_value = true)
    state = UTL_DM.create_constant_node_vector_field("State", Float64, 2)
    UTL_DM.keep_step_start("State")
    # changes before the first evaluation (e.g. initial conditions) belong to the start
    state .= 1.0
    for _ in 1:3
        UTL_DM.start_from_step_start!()
        @test all(state .== 1.0)
        state .+= 1.0
    end
    # update pass: only the flagged nodes are evaluated again
    UTL_DM.start_from_step_start!([true, false])
    @test state == [1.0 1.0; 2.0 2.0]
    # a finished step keeps its state
    state .= 2.0
    UTL_DM.switch_NP1_to_N()
    UTL_DM.start_from_step_start!()
    @test all(state .== 2.0)
    # a failed step does not
    state .= 5.0
    UTL_DM.reset_NP1()
    @test all(state .== 2.0)
end

@testset "NP1 start modes" begin
    UTL_DM.initialize_data()
    UTL_DM.set_num_controller(2)
    UTL_DM.set_dof(2)
    UTL_DM.create_constant_node_scalar_field("Active", Bool; default_value = true)
    for name in ("F", "C", "K")
        UTL_DM.create_node_scalar_field(name, Float64)
    end
    UTL_DM.set_np1_start("C", :copy)
    UTL_DM.set_np1_start("K", :keep)
    @test_logs (:error, "Unknown NP1 start mode zero for K.") @test_throws PeriLab.PeriLabError UTL_DM.set_np1_start("K",
                                                                                                                     :zero)
    for step in 1:2
        foreach(name -> UTL_DM.get_field(name, "NP1") .= step, ("F", "C", "K"))
        UTL_DM.switch_NP1_to_N()
    end
    # N holds step 2; NP1 is filled, a copy of N, or the untouched buffer of step 1
    @test UTL_DM.get_field("F", "NP1") == [0.0, 0.0]
    @test UTL_DM.get_field("C", "NP1") == [2.0, 2.0]
    @test UTL_DM.get_field("K", "NP1") == [1.0, 1.0]
    UTL_DM.get_field("C", "NP1") .= 5.0
    UTL_DM.reset_NP1()
    @test UTL_DM.get_field("C", "NP1") == [2.0, 2.0]
end

@testset "Bond Damage N is only copied if tracked" begin
    UTL_DM.initialize_data()
    UTL_DM.set_num_controller(2)
    UTL_DM.set_dof(2)
    UTL_DM.create_constant_node_scalar_field("Active", Bool; default_value = true)
    nn = UTL_DM.create_constant_node_scalar_field("Number of Neighbors", Int64)
    nn .= 1
    UTL_DM.create_bond_scalar_state("Bond Damage", Float64; default_value = 1)
    UTL_DM.get_bond_damage("NP1")[1][1] = 0.5
    UTL_DM.switch_NP1_to_N()
    @test UTL_DM.get_bond_damage("N")[1][1] == 1.0
    @test UTL_DM.get_bond_damage("NP1")[1][1] == 0.5
    UTL_DM.track_bond_damage_N()
    @test UTL_DM.get_bond_damage("N")[1][1] == 0.5
    UTL_DM.get_bond_damage("NP1")[1][1] = 0.0
    UTL_DM.switch_NP1_to_N()
    @test UTL_DM.get_bond_damage("N")[1][1] == 0.0
    UTL_DM.get_bond_damage("NP1")[1][1] = 0.25
    UTL_DM.reset_NP1()
    @test UTL_DM.get_bond_damage("NP1")[1][1] == 0.0
end

@testset "reset_NP1 flags all nodes for the update pass" begin
    UTL_DM.initialize_data()
    UTL_DM.set_num_controller(2)
    UTL_DM.set_dof(2)
    UTL_DM.create_constant_node_scalar_field("Active", Bool; default_value = true)
    UTL_DM.create_constant_node_scalar_field("Update", Bool) .= false
    UTL_DM.reset_NP1()
    @test UTL_DM.get_field("Update") == [true, true]
end

function utl_fallback(steps; fail_at = 0)
    return Dict{String,Any}("Fallback" => Dict{String,Any}("UT Loop" =>
                                                 Dict{String,Any}("Steps" => steps,
                                                                  "Fail At" => fail_at)))
end

@testset "a failed step continues with the fallback solver" begin
    utl_with_solver() do
        writes = Tuple{Float64,Float64}[]
        frequencies = Tuple{Int64,Float64,Float64}[]
        run = utl_run(Dict{String,Any}("Fail At" => 3); extra = utl_fallback(2))
        UTL_SM.solver(run,
                      utl_ctx(writes;
                              fallback_output_frequency = (n, dt,
                                                           fallback_dt) -> push!(frequencies,
                                                                                 (n, dt,
                                                                                  fallback_dt))))
        first_run, fallback = UTLoopSolver.WORKSPACES
        @test length(first_run.clocks) == 3
        @test [c.time for c in fallback.clocks] ≈ [0.5, 0.75, 1.0]
        @test [c.step_time for c in fallback.clocks] ≈ [0.5, 0.75, 1.0]
        @test first.(writes) ≈ [0.0, 0.25, 0.5, 0.75, 1.0]
        @test frequencies == [(2, 0.25, 0.25)]
        @test !UTL_DM.get_cancel()
        @test UTL_DM.get_current_time() == 1.0
    end
end

@testset "fallback after a failure in the first step" begin
    utl_with_solver() do
        writes = Tuple{Float64,Float64}[]
        UTL_SM.solver(utl_run(Dict{String,Any}("Fail At" => 1); extra = utl_fallback(2)),
                      utl_ctx(writes))
        @test [c.time for c in UTLoopSolver.WORKSPACES[2].clocks] ≈ [0.0, 0.5, 1.0]
        @test first.(writes) ≈ [0.0, 0.5, 1.0]
    end
end

@testset "a failing fallback aborts" begin
    utl_with_solver() do
        writes = Tuple{Float64,Float64}[]
        @test_throws PeriLab.PeriLabError UTL_SM.solver(utl_run(Dict{String,Any}("Fail At" =>
                                                                                     2);
                                                                extra = utl_fallback(4;
                                                                                     fail_at = 1)),
                                                        utl_ctx(writes))
        @test length(UTLoopSolver.WORKSPACES) == 2
        @test first.(writes) ≈ [0.0]
    end
end

@testset "a dry run with a fallback does not crash" begin
    utl_with_solver() do
        writes = Tuple{Float64,Float64}[]
        run = UTL_SM.with_steps(utl_run(Dict{String,Any}("Fail At" => 2, "Steps" => 4);
                                        extra = utl_fallback(2)), 3)
        UTL_SM.solver(run, utl_ctx(writes))
        @test length(UTLoopSolver.WORKSPACES) == 2
        @test !UTL_DM.get_cancel()
    end
end

@testset "the fallback ends at the end of a step given by Additional Time" begin
    utl_with_solver() do
        writes = Tuple{Float64,Float64}[]
        UTL_DM.set_current_time(2.0)
        run = utl_run(Dict{String,Any}("Fail At" => 3); extra = utl_fallback(2),
                      times = Dict{String,Any}("Additional Time" => 1.0))
        @test run.time.initial_time == 2.0 && run.time.final_time == 3.0
        UTL_SM.solver(run, utl_ctx(writes))
        @test [c.time for c in UTLoopSolver.WORKSPACES[2].clocks] ≈ [2.5, 2.75, 3.0]
        @test UTL_DM.get_current_time() == 3.0
    end
end

@testset "the fallback starts from the external loads of the step start" begin
    utl_with_solver() do
        UTL_DM.create_constant_node_vector_field("External Force Densities", Float64, 2)
        UTL_DM.get_field("External Force Densities") .= 5.0
        writes = Tuple{Float64,Float64}[]
        UTL_SM.solver(utl_run(Dict{String,Any}("Fail At" => 3, "Accumulate" => true);
                              extra = utl_fallback(2)), utl_ctx(writes))
        @test UTLoopSolver.WORKSPACES[2].start_load == 5.0
    end
end

@testset "max_active_damage does not allocate per node" begin
    function damage_allocations(nnodes)
        UTL_DM.initialize_data()
        UTL_DM.set_num_controller(nnodes)
        UTL_DM.set_dof(2)
        UTL_DM.create_constant_node_scalar_field("Active", Bool; default_value = true)
        UTL_DM.create_node_scalar_field("Damage", Float64)
        UTL_SM.Solver_Common.max_active_damage()
        return @allocated UTL_SM.Solver_Common.max_active_damage()
    end
    @test damage_allocations(3) == damage_allocations(3000)
end
