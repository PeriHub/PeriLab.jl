# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

module Linear_static_matrix_based
using Printf
using SparseArrays
using LinearAlgebra
using TimerOutputs: @timeit

using ...Data_Manager
using ...PeriLabExceptions: @abort
using ...Helpers: check_inf_or_nan, find_active_nodes, matrix_style,
                  create_permutation
# using ...MPI_Communication: barrier
using ..Boundary_Conditions: apply_bc_dirichlet, apply_bc_neumann, find_bc_free_dof,
                             DOF_MAPPING,
                             BoundaryCondition
using ...ParameterSpec: @params, register_solver, ParseContext, add_error!, join_path
import ...ParameterSpec: check!
using ...InputDeck: SolverParams, SolverOptions, start_time, end_time
using ..Solver_Common: TimeWindow, SolverRun, SolverContext, StepClock, StepFailed,
                       synchronise_field,
                       compute_parabolic_problems_before_model_evaluation,
                       compute_parabolic_problems_after_model_evaluation

@params "Linear static solver with the stiffness matrix of correspondence materials" struct LinearStaticMatrixParams <:
                                                                                            SolverOptions
    "Rebuilds the stiffness matrix in every step, e.g. for damage; otherwise the initial matrix is reused"
    matrix_update::Bool = opt("Matrix Update"; default = false)
    "Where the stiffness matrix lives: SparseArrays (serial SparseMatrixCSC), CPU (distributed over the MPI ranks), GPU or Mixed (CPU and GPU ranks); CPU, GPU and Mixed need the licensed matrix elements and Linear Solver: BiCGStab"
    matrix_backend::String = opt("Matrix Backend"; default = "SparseArrays",
                                 allowed = ["SparseArrays", "CPU", "GPU", "Mixed"])
    "Nodes of a GPU rank relative to a CPU rank (Matrix Backend: Mixed)"
    gpu_weight::Float64 = opt("GPU Weight"; default = 1.0, min = 0)
    "LU (direct, Matrix Backend: SparseArrays) or BiCGStab (iterative with Jacobi, Matrix Backend: CPU, GPU or Mixed)"
    linear_solver::String = opt("Linear Solver"; default = "LU",
                                allowed = ["LU", "BiCGStab"])
    "Relative residual at which BiCGStab (and CG of Implicit Thermal) stops"
    linear_solver_tolerance::Float64 = opt("Linear Solver Tolerance"; default = 1e-10,
                                           min = 0)
    "BiCGStab (and CG of Implicit Thermal) iterations after which a step fails (StepFailed)"
    linear_solver_maximum_iterations::Int64 = opt("Linear Solver Maximum Iterations";
                                                  default = 20000, min = 1)
    "Explicit thermal (and additive activation) steps per static solve, each with dt / Thermal Substeps; the mechanics runs once per step with the temperature at its end (Matrix Backend: SparseArrays only)"
    thermal_substeps::Int64 = opt("Thermal Substeps"; default = 1, min = 1)
    "Backward Euler thermal steps instead of explicit ones: stable for any time step (thin layers, fine meshes), each solved matrix-free with CG (Linear Solver Tolerance, Linear Solver Maximum Iterations); also without Material Models (thermal only). Matrix Backend: SparseArrays, one MPI rank"
    implicit_thermal::Bool = opt("Implicit Thermal"; default = false)
end

function check!(p::LinearStaticMatrixParams, path::String, ctx::ParseContext)
    check_implicit_backend!(p, path, ctx)
    if p.thermal_substeps > 1 && p.matrix_backend != "SparseArrays"
        add_error!(ctx, join_path(path, "Thermal Substeps"),
                   "is only supported with Matrix Backend: SparseArrays")
    end
    if p.implicit_thermal && p.matrix_backend != "SparseArrays"
        add_error!(ctx, join_path(path, "Implicit Thermal"),
                   "is only supported with Matrix Backend: SparseArrays")
    end
end
__init__() = register_solver("Linear Static Matrix Based", LinearStaticMatrixParams)

using ..Model_Factory: compute_stiff_matrix_compatible_models,
                       compute_matrix_based_bond_forces, compute_heat_flow!,
                       thermal_active_nodes, heat_flow_diagonal!

using ..Correspondence_matrix_based: init_model, init_matrix, rebuild_matrix_with_moduli!,
                                     compute_model
using ..Matrix_Adapter: MatrixSystem, init_matrix_system, apply_stiffness!,
                        ImplicitWorkspace, init_implicit, set_prescribed!, solve_implicit!,
                        check_implicit_backend!
using ..Model_Factory.Pre_Calculation.Bond_Deformation
using ..Static_Thermomechanics: prepare_mechanical_step!, refresh_moduli!
using ...IO.Rotational_Symmetry: fold_matrix

export init_solver
import ..Solver_Common: prepare_solver, time_step!

mutable struct DisplacementSolverCache
    # Workspace
    F_modified::Vector{Float64}
    bc_mask::BitVector
    temp::Vector{Float64}
    u_free::Vector{Float64}

    # LU cache
    K_free_lu::Union{Nothing,Any}
    last_non_BCs::Vector{Int}

    # Active DOFs cache
    K_active_cached::Union{Nothing,AbstractMatrix{Float64}}
    last_active_dofs::Vector{Int}

    function DisplacementSolverCache(n_total::Int)
        new(Float64[], BitVector(undef, n_total), Float64[], Float64[],
            nothing, Int[], nothing, Int[])
    end
end

"""
	init_solver(options::LinearStaticMatrixParams, params::SolverParams, models::Vector{String}, bcs::Dict{String,BoundaryCondition}, block_nodes::Dict{Int64,Vector{Int64}})

Initialize the linear static matrix based solver: the stiffness matrix of the
correspondence models and the time discretization (`Number of Steps` load steps).

# Arguments
- `options::LinearStaticMatrixParams`: The solver options of the step.
- `params::SolverParams`: The solver parameters of the current step.
- `models::Vector{String}`: The model categories of the step.
- `bcs::Dict{String,BoundaryCondition}`: Boundary conditions
- `block_nodes::Dict{Int64,Vector{Int64}}`: A dictionary mapping block IDs to collections of nodes.

# Returns
- `TimeWindow`: initial and final time, time step and number of steps.
- `nothing`: the run reads `Matrix Update` from `options`.

# Dependencies
This function may depend on the following functions:
- `start_time` and the fields of `params` (final time, safety factor, fixed time step): The simulation parameters.
- `get_integration_steps`: Used to determine the number of integration steps and adjust the time step.
- `find_and_set_core_value_min` and `find_and_set_core_value_max`: Used to set core values in a distributed computing environment.
"""
function init_solver(options::LinearStaticMatrixParams,
                     params::SolverParams,
                     models::Vector{String},
                     bcs::Dict{String,BoundaryCondition},
                     block_nodes::Dict{Int64,Vector{Int64}})
    find_bc_free_dof(bcs)
    delta_u = Data_Manager.create_constant_node_vector_field("Delta Displacements", Float64,
                                                             Data_Manager.get_dof())
    if any(bc -> bc.type == "Elastic", values(bcs))
        options.matrix_backend == "SparseArrays" ||
            @abort "Elastic boundary conditions need Matrix Backend: SparseArrays."
        # traction of the springs on the part per contact area: k u (positive: pulled away)
        Data_Manager.create_constant_node_vector_field("Elastic Support Traction", Float64,
                                                       Data_Manager.get_dof())
    end
    initial_time = start_time(params, Data_Manager.get_current_time())
    final_time = end_time(params, Data_Manager.get_current_time())

    nsteps = something(params.number_of_steps, 1)
    ## Remark: For static analysis, the number of steps is mandatory
    # dt cannot be defined here; Number of steps define the value,
    # because for static analysis it is a virtual case
    # for thermal analysis this must be adopted and dt and nsteps must be computed
    dt = (final_time - initial_time) / nsteps

    if options.implicit_thermal
        "Thermal" in models ||
            @abort "Implicit Thermal of the Linear Static Matrix Based solver needs Thermal Models."
        Data_Manager.get_max_rank() == 1 ||
            @abort "Implicit Thermal of the Linear Static Matrix Based solver runs on one MPI rank only."
    end
    if !("Material" in models)
        options.implicit_thermal ||
            @abort "The Linear Static Matrix Based solver without Material Models needs Implicit Thermal: true."
        return TimeWindow(initial_time, final_time, dt, nsteps), nothing
    end

    for (block, nodes) in pairs(block_nodes)
        material = Data_Manager.get_block_models(block).material
        if !material.correspondence
            @abort "Only Correspondence Models are supported with the Linear Static Matrix based solver"
        end
        init_model(nodes, material, block;
                   distributed = options.matrix_backend != "SparseArrays")
    end

    state = nothing
    if options.matrix_backend == "SparseArrays"
        @timeit "init matrix" init_matrix()
    else
        state = @timeit "init_matrix_system" init_matrix_system(options.matrix_backend)
    end
    Data_Manager.create_node_scalar_field("Damage", Float64)
    deformed_coorN = Data_Manager.get_field("Deformed Coordinates", "N")
    deformed_coorNP1 = Data_Manager.get_field("Deformed Coordinates", "NP1")
    coor = Data_Manager.get_field("Coordinates")
    deformed_coorN .= coor
    deformed_coorNP1 .= coor
    return TimeWindow(initial_time, final_time, dt, nsteps), state

    ### for coupled thermal analysis

    #critical_time_step::Float64 = 1.0e50
    #for iblock in eachindex(block_nodes)
    #	if thermal
    #		lambda = block_thermal_conductivity(iblock)
    #		# if Cv and lambda are not defined it is valid, because an analysis can take place, if material is still analysed
    #		if isnothing(lambda)
    #			if !mechanical
    #				@abort "No time step can be calculated, because the heat conduction is not defined."
    #				return nothing
    #			end
    #		else
    #			t = compute_thermodynamic_critical_time_step(block_nodes[iblock],
    #				datamanager,
    #				lambda)
    #			critical_time_step = test_timestep(t, critical_time_step)
    #		end
    #	end
    #end
end

"""
    LinearStaticWorkspace

Fields, stiffness matrix and solver cache of the linear static solver; `K`,
`active_nodes` and `all_nodes_active` follow the active nodes from step to step.
"""
mutable struct LinearStaticWorkspace
    volume::Vector{Float64}
    coor::Matrix{Float64}
    external_forces::Matrix{Float64}
    external_force_densities::Matrix{Float64}
    nodes::Vector{Int64}
    dof::Int64
    nnodes::Int64
    delta_u::Matrix{Float64}
    matrix_update::Bool
    active_nodes::AbstractVector{Int64}
    K::AbstractMatrix{Float64}
    displacement_solver_cache::DisplacementSolverCache
    all_nodes_active::Bool
    non_BCs_global::Vector{Int64}
    "springs of the Elastic boundary conditions: stiffness per contact area (node x dof)"
    support::Matrix{Float64}
    "their stiffness per volume on the dof diagonal (empty without springs)"
    springs::Vector{Float64}
end

"""
    elastic_supports(bcs, nnodes, dof) -> Matrix

Stiffness per contact area of the `Elastic` boundary conditions (springs of the
displacement to the fixed ground) per node and direction, zero elsewhere.
"""
function elastic_supports(bcs, nnodes::Int64, dof::Int64)
    k = zeros(nnodes, dof)
    for bc in values(bcs)
        bc.type == "Elastic" || continue
        d = DOF_MAPPING[bc.coordinate]
        for i in bc.node_set
            i <= nnodes && (k[i, d] += bc.value)
        end
    end
    return k
end

"""
    support_diagonal(k, nnodes, dof) -> Vector

Spring stiffness per volume of the supports on the dof diagonal (block style index
(d - 1) nnodes + node): k A/V with the contact area per volume A/V = 1 / extent of the node
in that direction (`Extent`, else V^(1/dof)).
"""
function support_diagonal(k::Matrix{Float64}, nnodes::Int64, dof::Int64)
    any(!iszero, k) || return Float64[]
    volume = Data_Manager.get_field("Volume")
    extent = Data_Manager.has_key("Extent") ? Data_Manager.get_field("Extent") : nothing
    diag = zeros(nnodes * dof)
    for d in 1:dof, i in 1:nnodes
        iszero(k[i, d]) && continue
        # ponytail: Extent is in the node frame; for rotated nodes with unequal extents the
        # component of the global direction would be the exact contact length
        h = extent === nothing ? volume[i]^(1 / dof) : extent[i, d]
        diag[(d - 1) * nnodes + i] = k[i, d] / h
    end
    return diag
end

"""
    slice_matrix(K, nnodes, dof, springs = Float64[])

The stiffness matrix of the `nnodes` local nodes: with rotational symmetry K (assembled
over slice + ghost nodes) folded onto the slice dofs, otherwise K itself; plus the springs
of elastic supports on the diagonal.
"""
function slice_matrix(K, nnodes::Int64, dof::Int64, springs::Vector{Float64} = Float64[])
    if Data_Manager.has_rotational_symmetry()
        map = Data_Manager.rotational_ghosts()
        # ponytail: folded in every step (small slices); cache it with K if it ever matters
        K = fold_matrix(K, nnodes, map.partner, map.k, map.R, dof)
    end
    isempty(springs) && return K
    return K + spdiagm(springs)
end

"""
    thermal_substep!(ws, run, ctx, time, step_time, dt)

One explicit thermal step (temperature boundary conditions, additive activation, heat
flow without the thermal expansion) inside a static step; switches only the thermal
fields to N.
"""
function thermal_substep!(ws::LinearStaticWorkspace, run::SolverRun, ctx::SolverContext,
                          time::Float64, step_time::Float64, dt::Float64)
    active_list = Data_Manager.get_field("Active")
    active_nodes = find_active_nodes(active_list, Data_Manager.get_field("Active Nodes"),
                                     ws.nodes)
    compute_parabolic_problems_before_model_evaluation(active_nodes, run)
    apply_bc_dirichlet(["Temperature"], ctx.bcs, time, step_time)
    compute_stiff_matrix_compatible_models(ctx.block_nodes, dt, time, run.models,
                                           synchronise_field; phase = :parabolic)
    active_nodes = find_active_nodes(active_list, Data_Manager.get_field("Active Nodes"),
                                     ws.nodes)
    compute_parabolic_problems_after_model_evaluation(active_nodes, run, dt)
    Data_Manager.switch_NP1_to_N(["Temperature", "Heat Flow"])
    return nothing
end

"""
    implicit_thermal_steps!(run, ctx, clock)

The implicit thermal steps of a static step: `Thermal Substeps` steps of dt / Thermal
Substeps up to `clock.time` (as the explicit sub-steps, the first step has only the last
one). The last step leaves its state in NP1. `StepFailed` if one fails.
"""
function implicit_thermal_steps!(run::SolverRun, ctx::SolverContext, clock::StepClock)
    n_sub = run.params.options.thermal_substeps
    dt = clock.dt / n_sub
    for k in (clock.idt > 1 ? 1 : n_sub):n_sub
        failed = implicit_thermal_step!(run, ctx, clock.time - (n_sub - k) * dt,
                                        clock.step_time - (n_sub - k) * dt, dt;
                                        switch = k < n_sub)
        failed === nothing || return failed
    end
    return nothing
end

"""
    implicit_thermal_step!(run, ctx, time, step_time, dt; switch)

One backward Euler thermal step `ρc (T - T_N) / dt + Q(T) = 0` inside a static step.
`Q` is the heat flow: the models of the `:parabolic` phase (additive activation, heat
sources, ...) run once at `T_N` and give the part `b` that does not depend on the
temperature; the thermal models are affine in `T`, `Q(T) = Q_th(T) + b` (radiation is
linearized: one secant step). The increment solves `(ρc/dt + A) δ = -Q(T_N)` on the active
nodes without a Dirichlet temperature, matrix-free: `A δ = Q_th(T_N + δ) - Q_th(T_N)`, with
CG (A of the thermal flow and heat transfer is symmetric) and the Jacobi preconditioner
`ρc/dt + diag A` (`heat_flow_diagonal!`); BiCGStab if CG fails (e.g. a model with an
unsymmetric flow). The heat transfer is evaluated without its explicit relaxation
(dt = 0). Switches the thermal fields to N if `switch`; returns `StepFailed` if neither
converges.
"""
function implicit_thermal_step!(run::SolverRun, ctx::SolverContext, time::Float64,
                                step_time::Float64, dt::Float64; switch::Bool)
    nnodes = Data_Manager.get_nnodes()
    active_list = Data_Manager.get_field("Active")::Vector{Bool}
    temperature = Data_Manager.get_field("Temperature", "NP1")::Vector{Float64}
    heat_flow = Data_Manager.get_field("Heat Flow", "NP1")::Vector{Float64}
    delta_T = Data_Manager.get_field("Delta Temperature")::Vector{Float64}
    options = run.params.options

    # activation, sources and heat flow at T_N (Additive runs before Thermal)
    delta_T .= 0
    heat_flow .= 0
    active_nodes = find_active_nodes(active_list, Data_Manager.get_field("Active Nodes"),
                                     1:nnodes)
    compute_parabolic_problems_before_model_evaluation(active_nodes, run)
    apply_bc_dirichlet(["Temperature"], ctx.bcs, time, step_time)
    compute_stiff_matrix_compatible_models(ctx.block_nodes, dt, time, run.models,
                                           synchronise_field; phase = :parabolic)
    T0 = temperature[1:nnodes]
    source = heat_flow[1:nnodes]
    thermal_nodes = thermal_active_nodes(ctx.block_nodes)
    compute_heat_flow!(thermal_nodes, time, dt)
    source .-= @view heat_flow[1:nnodes]
    compute_heat_flow!(thermal_nodes, time, 0.0)
    Q_th0 = heat_flow[1:nnodes]

    fixed = falses(nnodes)
    for bc in values(ctx.bcs)
        bc.variable == "Temperature" && bc.type == "Dirichlet" &&
            (fixed[bc.node_set] .= true)
    end
    free = [i for i in 1:nnodes if active_list[i] && !fixed[i]]
    density = Data_Manager.get_field("Density")::Vector{Float64}
    heat_capacity = Data_Manager.get_field("Specific Heat Capacity")::Vector{Float64}
    c = [density[i] * heat_capacity[i] / dt for i in free]
    all(>(0), c) ||
        @abort "Implicit Thermal: density and specific heat capacity must be positive on all active nodes."

    # y = (ρc/dt + A) x on the free nodes
    function apply!(y, x)
        @views temperature[1:nnodes] .= T0
        @views temperature[free] .+= x
        compute_heat_flow!(thermal_nodes, time, 0.0)
        @. y = c * x + $(view(heat_flow, free)) - $(view(Q_th0, free))
        return y
    end
    rhs = -(Q_th0[free] .+ source[free])
    diag = zeros(length(temperature))
    heat_flow_diagonal!(diag, thermal_nodes, time)
    precond = [1 / (c[k] + max(diag[i], 0.0)) for (k, i) in enumerate(free)]
    tol = options.linear_solver_tolerance
    maxiter = options.linear_solver_maximum_iterations
    δ, converged, iterations = cg(apply!, rhs, precond, tol, maxiter)
    if converged
        @debug "Implicit thermal step: $iterations CG iterations"
    else
        δ, converged, iterations = bicgstab(apply!, rhs, precond, tol, maxiter)
        converged ||
            return StepFailed("Implicit Thermal: CG and BiCGStab did not converge after $iterations iterations")
        @debug "Implicit thermal step: CG failed, $iterations BiCGStab iterations"
    end

    @views temperature[1:nnodes] .= T0
    @views temperature[free] .+= δ
    compute_heat_flow!(thermal_nodes, time, 0.0)
    @views heat_flow[1:nnodes] .+= source
    check_inf_or_nan(temperature, "Temperature")
    switch && Data_Manager.switch_NP1_to_N(["Temperature", "Heat Flow"])
    return nothing
end

"""
    cg(apply!, b, precond, tol, maxiter) -> (x, converged, iterations)

Preconditioned conjugate gradients for the symmetric positive definite operator
`apply!(y, x)` (y = A x) with the diagonal preconditioner `precond` (the inverse diagonal),
starting at x = 0; converged at |r| <= tol |b|. Not converged at a non-positive curvature
`p'Ap` (the operator is not SPD).
"""
function cg(apply!, b::Vector{Float64}, precond::Vector{Float64}, tol::Float64,
            maxiter::Int)
    x = zero(b)
    r = copy(b)
    limit = tol * norm(b)
    norm(r) <= limit && return x, true, 0
    z = precond .* r
    p = copy(z)
    q = zero(b)
    rz = dot(r, z)
    for it in 1:maxiter
        apply!(q, p)
        pq = dot(p, q)
        pq > 0 || return x, false, it
        alpha = rz / pq
        @. x += alpha * p
        @. r -= alpha * q
        norm(r) <= limit && return x, true, it
        @. z = precond * r
        rz_new = dot(r, z)
        @. p = z + (rz_new / rz) * p
        rz = rz_new
    end
    return x, false, maxiter
end

"""
    bicgstab(apply!, b, precond, tol, maxiter) -> (x, converged, iterations)

BiCGStab with right diagonal preconditioning `precond` (the inverse diagonal) for the
operator `apply!(y, x)` (y = A x), starting at x = 0; converged at |r| <= tol |b|.
"""
function bicgstab(apply!, b::Vector{Float64}, precond::Vector{Float64}, tol::Float64,
                  maxiter::Int)
    x = zero(b)
    r = copy(b)
    r0 = copy(b)
    p = zero(b)
    v = zero(b)
    t = zero(b)
    phat = zero(b)
    shat = zero(b)
    limit = tol * norm(b)
    norm(r) <= limit && return x, true, 0
    rho, alpha, omega = 1.0, 1.0, 1.0
    for it in 1:maxiter
        rho_new = dot(r0, r)
        @. p = r + (rho_new / rho) * (alpha / omega) * (p - omega * v)
        @. phat = precond * p
        apply!(v, phat)
        alpha = rho_new / dot(r0, v)
        s = r # in place: r becomes s
        @. s = r - alpha * v
        if norm(s) <= limit
            @. x += alpha * phat
            return x, true, it
        end
        @. shat = precond * s
        apply!(t, shat)
        omega = dot(t, s) / dot(t, t)
        @. x += alpha * phat + omega * shat
        @. r = s - omega * t
        norm(r) <= limit && return x, true, it
        rho = rho_new
    end
    return x, false, maxiter
end

"""
    prepare_solver(run::SolverRun{LinearStaticMatrixParams}, ctx::SolverContext)

Fetches the fields, the stiffness matrix and the active nodes.
"""
function prepare_solver(run::SolverRun{LinearStaticMatrixParams}, ctx::SolverContext)
    material = "Material" in run.models
    nnodes = Data_Manager.get_nnodes()
    dof = Data_Manager.get_dof()
    nodes::Vector{Int64} = collect(1:nnodes)
    active_nodes = Data_Manager.get_field("Active Nodes")
    active_list = Data_Manager.get_field("Active")
    active_nodes = find_active_nodes(active_list, active_nodes, nodes)
    @info "Static time increment: $(run.time.dt)"
    support = elastic_supports(ctx.bcs, nnodes, dof)
    return LinearStaticWorkspace(Data_Manager.get_field("Volume"),
                                 Data_Manager.get_field("Coordinates"),
                                 material ? Data_Manager.get_field("External Forces") :
                                 zeros(0, 0),
                                 material ?
                                 Data_Manager.get_field("External Force Densities") :
                                 zeros(0, 0),
                                 nodes, dof, nnodes,
                                 Data_Manager.get_field("Delta Displacements"),
                                 run.params.options.matrix_update,
                                 active_nodes,
                                 material ? Data_Manager.get_stiffness_matrix() :
                                 spzeros(0, 0),
                                 DisplacementSolverCache(nnodes * dof),
                                 length(active_nodes) == nnodes,
                                 convert(Vector{Int64}, Data_Manager.get_bc_free_dof()),
                                 support, support_diagonal(support, nnodes, dof))
end

"""
    time_step!(ws::LinearStaticWorkspace, run::SolverRun{LinearStaticMatrixParams}, ctx::SolverContext, clock::StepClock)

One linear static step with the stiffness matrix; the matrix is rebuilt for the
active nodes when nodes become inactive. Returns `StepFailed` when the step
initiates damage, because the matrix does not follow damage.
"""
function time_step!(ws::LinearStaticWorkspace, run::SolverRun{LinearStaticMatrixParams},
                    ctx::SolverContext, clock::StepClock)
    # thermal only (Implicit Thermal, checked in init_solver)
    "Material" in run.models || return implicit_thermal_steps!(run, ctx, clock)
    block_nodes = ctx.block_nodes
    bcs = ctx.bcs
    time = clock.time
    step_time = clock.step_time
    dt = clock.dt
    volume = ws.volume
    coor = ws.coor
    external_forces = ws.external_forces
    external_force_densities = ws.external_force_densities
    nodes = ws.nodes
    dof = ws.dof
    nnodes = ws.nnodes
    delta_u = ws.delta_u
    matrix_update = ws.matrix_update
    active_nodes = ws.active_nodes
    K = ws.K
    displacement_solver_cache = ws.displacement_solver_cache
    all_nodes_active = ws.all_nodes_active
    non_BCs_global = ws.non_BCs_global
    uN::NodeVectorField{Float64} = Data_Manager.get_field("Displacements", "N")
    uNP1::NodeVectorField{Float64} = Data_Manager.get_field("Displacements", "NP1")
    velocities::NodeVectorField{Float64} = Data_Manager.get_field("Velocity", "NP1")
    deformed_coorN::NodeVectorField{Float64} = Data_Manager.get_field("Deformed Coordinates",
                                                                      "N")
    deformed_coorNP1::NodeVectorField{Float64} = Data_Manager.get_field("Deformed Coordinates",
                                                                        "NP1")

    forces::NodeVectorField{Float64} = Data_Manager.get_field("Forces", "NP1")
    force_densities_N::NodeVectorField{Float64} = Data_Manager.get_field("Force Densities",
                                                                         "N")
    force_densities_NP1::NodeVectorField{Float64} = Data_Manager.get_field("Force Densities",
                                                                           "NP1")

    deformed_coorNP1 .= coor

    # thermal sub-steps: they fill the interval since the last mechanical step (none in
    # the first step), the last thermal step runs with the mechanics at `time`; the
    # thermal steps are the single steps of dt / Thermal Substeps and the output time is
    # the time of the state
    n_sub = run.params.options.thermal_substeps
    dt_thermal = dt / n_sub
    implicit = run.params.options.implicit_thermal
    if implicit
        failed = implicit_thermal_steps!(run, ctx, clock)
        failed === nothing || return failed
        active_nodes = find_active_nodes(Data_Manager.get_field("Active"),
                                         Data_Manager.get_field("Active Nodes"), nodes)
    elseif n_sub > 1 && "Thermal" in run.models && clock.idt > 1
        for k in 1:(n_sub - 1)
            thermal_substep!(ws, run, ctx, time - (n_sub - k) * dt_thermal,
                             step_time - (n_sub - k) * dt_thermal, dt_thermal)
        end
        active_nodes = find_active_nodes(Data_Manager.get_field("Active"),
                                         Data_Manager.get_field("Active Nodes"), nodes)
    end

    implicit || compute_parabolic_problems_before_model_evaluation(active_nodes, run)
    apply_bc_dirichlet([
                           "Displacements",
                           "Forces",
                           "Force Densities",
                           "Temperature"
                       ],
                       bcs,
                       time,
                       step_time)

    # the load of this step; the field keeps only the Force Densities boundary
    # conditions, adding the forces in place would apply them again every step
    external_force_densities = external_force_densities .+ external_forces ./ volume

    if "Thermal" in run.models && "Material" in run.models
        # heat flow and activation first: the moduli, ε* and the eigenstrain load of the
        # mechanics see the new temperature and the nodes printed in this step (the
        # implicit thermal step did both already)
        implicit ||
            @timeit "compute_models" compute_stiff_matrix_compatible_models(block_nodes,
                                                                            dt_thermal,
                                                                            time,
                                                                            run.models,
                                                                            synchronise_field;
                                                                            phase = :parabolic)
        moduli_changed = refresh_moduli!(block_nodes)
        # the first step is the state at the initial time: no time for relaxation
        moduli_changed |= prepare_mechanical_step!(block_nodes, clock.idt == 1 ? 0.0 : dt)
        @timeit "compute_models" compute_stiff_matrix_compatible_models(block_nodes,
                                                                        dt_thermal, time,
                                                                        run.models,
                                                                        synchronise_field;
                                                                        phase = :mechanical)
    else
        moduli_changed = "Material" in run.models && refresh_moduli!(block_nodes)
        @timeit "compute_models" compute_stiff_matrix_compatible_models(block_nodes,
                                                                        dt_thermal, time,
                                                                        run.models,
                                                                        synchronise_field)
    end

    active_nodes = Data_Manager.get_field("Active Nodes")
    active_list = Data_Manager.get_field("Active")
    active_nodes = find_active_nodes(active_list, active_nodes, nodes)

    # Test current status
    current_all_active = length(active_nodes) == nnodes

    if !current_all_active
        @timeit "rebuild matrix (partial active)" begin
            compute_matrix(active_nodes)
            K = Data_Manager.get_stiffness_matrix()
        end

        # Build global DOF indices for active nodes
        # Using block-style indexing: global_idx = (d - 1) * nnodes + node
        active_dofs_global = Vector{Int}(undef, length(active_nodes) * dof)
        idx = 1
        for d in 1:dof
            for node in active_nodes
                active_dofs_global[idx] = (d - 1) * nnodes + node
                idx += 1
            end
        end
        sort!(active_dofs_global)

        # Filter non_BCs to active DOFs
        active_non_BCs_global = intersect(non_BCs_global, active_dofs_global)

        @timeit "compute_displacements (partial)" begin
            if length(active_non_BCs_global) > 0
                # Create views to active node data in matrix form
                u_active_nodes = @view uNP1[active_nodes, :]
                F_int_active_nodes = @view force_densities_NP1[active_nodes, :]
                F_ext_active_nodes = @view external_force_densities[active_nodes, :]

                # Build mapping from global to active indices
                global_to_active = Dict{Int,Int}()
                sizehint!(global_to_active, length(active_dofs_global))
                for (active_idx, global_idx) in enumerate(active_dofs_global)
                    global_to_active[global_idx] = active_idx
                end

                # Map BC indices to active system
                active_non_BCs_local = Vector{Int}(undef,
                                                   length(active_non_BCs_global))
                @inbounds for (i, g) in enumerate(active_non_BCs_global)
                    active_non_BCs_local[i] = global_to_active[g]
                end

                # Extract submatrix for active DOFs
                K_active = slice_matrix(K, nnodes, dof, ws.springs)[active_dofs_global,
                                                                    active_dofs_global]

                # Solve system using same structure as reference
                # but with mapping for active nodes
                compute_displacements_active_subset!(-K_active,
                                                     active_dofs_global,
                                                     active_non_BCs_local,
                                                     u_active_nodes,
                                                     F_int_active_nodes,
                                                     F_ext_active_nodes,
                                                     volume[active_nodes],
                                                     active_nodes,
                                                     nnodes,
                                                     dof,
                                                     displacement_solver_cache)
            end

            # Update forces for active nodes
            @inbounds for iID in active_nodes
                for d in 1:dof
                    forces[iID, d] = force_densities_NP1[iID, d] * volume[iID]
                end
            end
        end

    else
        # All nodes are active
        if moduli_changed
            # every node changed: from a blank slate, not incremental
            @timeit "rebuild matrix (moduli)" begin
                rebuild_matrix_with_moduli!(active_nodes)
                K = Data_Manager.get_stiffness_matrix()
            end
        elseif matrix_update
            @timeit "update matrix (all active)" begin
                compute_matrix(active_nodes)
                K = Data_Manager.get_stiffness_matrix()
            end
        end
        if moduli_changed || matrix_update
            # the solver caches K and its factorization: drop them for the new matrix
            displacement_solver_cache.K_active_cached = nothing
        end

        all_dofs = collect(1:(nnodes * dof))

        @timeit "compute_displacements (all active)" begin
            # rotational symmetry: the folded matrix of the slice and its rows
            @views compute_displacements!(-slice_matrix(K, nnodes, dof, ws.springs),
                                          all_dofs,
                                          non_BCs_global,
                                          uNP1[1:nnodes, :],
                                          force_densities_NP1[1:nnodes, :],
                                          external_force_densities[1:nnodes, :],
                                          displacement_solver_cache)

            # Update forces for all nodes
            @inbounds for iID in nodes
                for d in 1:dof
                    forces[iID, d] += force_densities_NP1[iID, d] .* volume[iID]
                end
            end
        end
    end
    if !isempty(ws.springs)
        traction = Data_Manager.get_field("Elastic Support Traction")
        @views traction[1:nnodes, :] .= ws.support .* uNP1[1:nnodes, :]
    end
    deformed_coor = Data_Manager.get_field("Deformed Coordinates", "NP1")
    @. deformed_coor = coor + uNP1
    compute_matrix_based_bond_forces(block_nodes, time, dt)

    all_nodes_active = current_all_active

    active_nodes = Data_Manager.get_field("Active Nodes")
    active_list = Data_Manager.get_field("Active")
    active_nodes = find_active_nodes(active_list, active_nodes, 1:nnodes)

    implicit ||
        compute_parabolic_problems_after_model_evaluation(active_nodes, run, dt_thermal)

    @. velocities = (uNP1 - uN) / dt
    ws.K = K
    ws.active_nodes = active_nodes
    ws.all_nodes_active = all_nodes_active
    if "Damage" in run.models
        damageN = Data_Manager.get_damage("N")
        damageNP1 = Data_Manager.get_damage("NP1")
        for i in active_nodes
            damageNP1[i] > damageN[i] &&
                return StepFailed("damage initiated; the stiffness matrix does not follow damage")
        end
    end
    return nothing
end

function compute_displacements_active_subset!(K_active::AbstractMatrix{Float64},
                                              active_dofs_global::AbstractVector{Int},
                                              active_non_BCs::AbstractVector{Int},
                                              u_active::AbstractMatrix{Float64},
                                              F_int_active::AbstractMatrix{Float64},
                                              F_ext_active::AbstractMatrix{Float64},
                                              volume_active::AbstractVector{Float64},
                                              active_nodes::AbstractVector{Int},
                                              nnodes::Int,
                                              dof::Int,
                                              solver::DisplacementSolverCache)
    isempty(active_non_BCs) && return nothing

    n_active_nodes = length(active_nodes)
    n_active_dofs = n_active_nodes * dof

    # Vectorize matrices (same as reference)
    u_vec = vec(u_active)
    F_int_vec = vec(F_int_active)
    F_ext_vec = vec(F_ext_active)
    n_free = length(active_non_BCs)
    has_BCs = n_free < n_active_dofs

    # Resize buffers
    length(solver.F_modified) != n_free && resize!(solver.F_modified, n_free)
    length(solver.bc_mask) != n_active_dofs && resize!(solver.bc_mask, n_active_dofs)

    # Modify force vector to account for prescribed displacements (same as reference)
    if has_BCs
        fill!(solver.bc_mask, true)
        @inbounds for i in active_non_BCs
            solver.bc_mask[i] = false
        end
        K_sub = K_active[active_non_BCs, solver.bc_mask]
        u_bc = @view u_vec[solver.bc_mask]
        length(solver.temp) != n_free && resize!(solver.temp, n_free)
        mul!(solver.temp, K_sub, u_bc)
        @inbounds for (idx, i) in enumerate(active_non_BCs)
            F_int_vec[i] += solver.temp[idx]
        end
    end

    # Build modified force vector (same as reference)
    @inbounds for (idx, i) in enumerate(active_non_BCs)
        solver.F_modified[idx] = -F_ext_vec[i] - F_int_vec[i]
    end

    # LU factorization and solve (same as reference)
    @timeit "LU factorization" begin
        K_free = sparse(K_active[active_non_BCs, active_non_BCs])
        try
            solver.K_free_lu = lu(K_free)
        catch e
            @abort "LU factorization failed for reduced system"
            @abort "Matrix size: $(size(K_free))"
            @abort "Rank: $(rank(K_free))"
            rethrow(e)
        end
    end

    length(solver.u_free) != n_free && resize!(solver.u_free, n_free)
    @timeit "ldiv" ldiv!(solver.u_free, solver.K_free_lu, solver.F_modified)

    # Write solution back (same as reference)
    @inbounds for (idx, i) in enumerate(active_non_BCs)
        u_vec[i] = solver.u_free[idx]
    end

    # Update internal forces at prescribed DOFs
    if has_BCs
        bc_dofs = findall(solver.bc_mask)
        K_bc_rows = K_active[bc_dofs, :]
        r_bc = K_bc_rows * u_vec
        @inbounds for (idx, i) in enumerate(bc_dofs)
            F_int_vec[i] = r_bc[idx] - F_ext_vec[i]
        end
    end

    return nothing
end

function compute_matrix(nodes::AbstractVector{Int64})
    if length(nodes) == 0
        return Data_Manager.get_stiffness_matrix()
    end
    compute_model(nodes)
end

"""
	compute_displacements!(K, non_BCs, u, F, F_temp, K_reduced, lu_fact, temp)

Compute displacements with prescribed displacement boundary conditions.
No memory allocations.

Arguments:
- K: Global stiffness matrix
- non_BCs: Free DOF indices
- u: Displacement vector (contains prescribed values at fixed DOFs)
- F: External force vector
- F_temp: Temporary force vector (pre-allocated)

"""
function compute_displacements!(K::AbstractMatrix{Float64},
                                active_dofs::AbstractVector{Int},
                                active_non_BCS::AbstractVector{Int},
                                u_active::AbstractMatrix{Float64},
                                F_int_active::AbstractMatrix{Float64},
                                F_ext_active::AbstractMatrix{Float64},
                                solver::DisplacementSolverCache)
    isempty(active_non_BCS) && return nothing

    # STEP 1: Cache K[active_dofs, active_dofs] if active_dofs changed
    if solver.K_active_cached === nothing || solver.last_active_dofs != active_dofs
        @timeit "extract K_active" begin
            solver.K_active_cached = K
            solver.last_active_dofs = copy(active_dofs)
        end
        solver.K_free_lu = nothing
    end

    K_active = solver.K_active_cached

    # Step 2: Modify force vector to account for prescribed displacements
    u_vec = vec(u_active)
    F_int_vec = vec(F_int_active)
    F_ext_vec = vec(F_ext_active)
    n_total = length(u_vec)
    n_free = length(active_non_BCS)

    length(solver.F_modified) != n_free && resize!(solver.F_modified, n_free)
    length(solver.bc_mask) != n_total && resize!(solver.bc_mask, n_total)

    has_BCs = n_free < n_total

    if has_BCs
        fill!(solver.bc_mask, true)
        @inbounds for i in active_non_BCS
            solver.bc_mask[i] = false
        end

        K_sub = K_active[active_non_BCS, solver.bc_mask]
        u_bc = @view u_vec[solver.bc_mask]

        length(solver.temp) != n_free && resize!(solver.temp, n_free)
        mul!(solver.temp, K_sub, u_bc)

        @inbounds for (idx, i) in enumerate(active_non_BCS)
            F_int_vec[i] += solver.temp[idx]
        end
    end

    @inbounds for (idx, i) in enumerate(active_non_BCS)
        solver.F_modified[idx] = -F_ext_vec[i] - F_int_vec[i]
    end

    # Step 3: LU cachen
    if solver.K_free_lu === nothing || solver.last_non_BCs != active_non_BCS
        @timeit "LU factorization" begin
            K_free = K_active[active_non_BCS, active_non_BCS]

            try
                solver.K_free_lu = lu(K_free)
            catch e
                @abort "LU factorization failed. The stiffness matrix may be singular, please check the boundary conditions."
            end
            solver.last_non_BCs = copy(active_non_BCS)
        end
    end

    length(solver.u_free) != n_free && resize!(solver.u_free, n_free)

    @timeit "ldiv" ldiv!(solver.u_free, solver.K_free_lu, solver.F_modified)

    @inbounds for (idx, i) in enumerate(active_non_BCS)
        u_vec[i] = solver.u_free[idx]
    end
    if has_BCs
        bc_dofs = findall(solver.bc_mask)
        # K_active[bc_dofs, :] * u_vec = K_bc,free * u_free + K_bc,bc * u_bc
        K_bc_rows = K_active[bc_dofs, :]
        r_bc = K_bc_rows * u_vec
        @inbounds for (idx, i) in enumerate(bc_dofs)
            F_int_vec[i] = r_bc[idx] - F_ext_vec[i]
        end
    end
    return nothing
end

"""
    DistributedStaticWorkspace

Fields, the distributed matrix and the BiCGStab solve of the linear static solver with
`Matrix Backend` CPU, GPU or Mixed (`Linear Solver: BiCGStab`).
"""
struct DistributedStaticWorkspace{I<:ImplicitWorkspace}
    volume::Vector{Float64}
    coor::Matrix{Float64}
    external_forces::Matrix{Float64}
    external_force_densities::Matrix{Float64}
    implicit::I
    free::Vector{Int64}
    rhs::Matrix{Float64}
    b::Matrix{Float64}
    ku::Matrix{Float64}
    rtol::Float64
    itmax::Int64
end

"""
    prepare_solver(run::SolverRun{LinearStaticMatrixParams,<:MatrixSystem}, ctx::SolverContext)

Workspace of the distributed linear static solver.
"""
function prepare_solver(run::SolverRun{LinearStaticMatrixParams,<:MatrixSystem},
                        ctx::SolverContext)
    n = Data_Manager.get_nnodes()
    dof = Data_Manager.get_dof()
    options = run.params.options
    material = "Material" in run.models
    return DistributedStaticWorkspace(Data_Manager.get_field("Volume"),
                                      Data_Manager.get_field("Coordinates"),
                                      material ?
                                      Data_Manager.get_field("External Forces") :
                                      zeros(n, dof),
                                      material ?
                                      Data_Manager.get_field("External Force Densities") :
                                      zeros(n, dof),
                                      init_implicit(run.state),
                                      convert(Vector{Int64},
                                              Data_Manager.get_bc_free_dof()),
                                      zeros(n, dof), zeros(n, dof), zeros(n, dof),
                                      options.linear_solver_tolerance,
                                      options.linear_solver_maximum_iterations)
end

"""
    time_step!(ws::DistributedStaticWorkspace, run::SolverRun{LinearStaticMatrixParams}, ctx::SolverContext, clock::StepClock)

One linear static step with BiCGStab on the distributed matrix: `K_ff u_f = f_ext + f_int −
K_fp u_p`; force densities as in the LU path (free: `f_int − K_fp u_p`, prescribed: the
reaction `−(K u)_p − f_ext`). A step that does not converge returns `StepFailed`.
"""
function time_step!(ws::DistributedStaticWorkspace,
                    run::SolverRun{LinearStaticMatrixParams},
                    ctx::SolverContext, clock::StepClock)
    time, step_time, dt = clock.time, clock.step_time, clock.dt
    sys = ws.implicit.sys
    n, dof = sys.n_own, sys.dof
    nodes = 1:n
    uN::NodeVectorField{Float64} = Data_Manager.get_field("Displacements", "N")
    uNP1::NodeVectorField{Float64} = Data_Manager.get_field("Displacements", "NP1")
    velocities::NodeVectorField{Float64} = Data_Manager.get_field("Velocity", "NP1")
    deformed_coorNP1::NodeVectorField{Float64} = Data_Manager.get_field("Deformed Coordinates",
                                                                        "NP1")
    forces::NodeVectorField{Float64} = Data_Manager.get_field("Forces", "NP1")
    fd::NodeVectorField{Float64} = Data_Manager.get_field("Force Densities", "NP1")
    # the load of this step, the field is not changed (see the LU path)
    f_ext = ws.external_force_densities
    deformed_coorNP1 .= ws.coor
    active_list = Data_Manager.get_field("Active")
    active_nodes = find_active_nodes(active_list, Data_Manager.get_field("Active Nodes"),
                                     collect(nodes))
    compute_parabolic_problems_before_model_evaluation(active_nodes, run)
    apply_bc_dirichlet(["Displacements", "Forces", "Force Densities", "Temperature"],
                       ctx.bcs, time, step_time)
    f_ext = f_ext .+ ws.external_forces ./ ws.volume
    @timeit "compute_models" compute_stiff_matrix_compatible_models(ctx.block_nodes, dt,
                                                                    time, run.models,
                                                                    synchronise_field)
    set_prescribed!(ws.implicit, ws.free, active_list)
    @views @. ws.rhs = f_ext[nodes, :] + fd[nodes, :]
    stats = @timeit "BiCGStab" solve_implicit!(uNP1, ws.rhs, ws.implicit; rtol = ws.rtol,
                                               itmax = ws.itmax, b_field = ws.b)
    if !stats.solved
        @warn "BiCGStab did not converge: relative residual $(stats.residual) after $(stats.niter) iterations"
        return StepFailed("BiCGStab did not converge (relative residual $(stats.residual))")
    end
    apply_stiffness!(ws.ku, uNP1, sys)
    prescribed = trues(n, dof)
    prescribed[ws.free] .= false
    @inbounds for c in 1:dof, i in nodes
        fd[i, c] = prescribed[i, c] || !active_list[i] ? ws.ku[i, c] - f_ext[i, c] :
                   fd[i, c] + ws.b[i, c]
        forces[i, c] += fd[i, c] * ws.volume[i]
    end
    @. deformed_coorNP1 = ws.coor + uNP1
    compute_matrix_based_bond_forces(ctx.block_nodes, time, dt)
    active_nodes = find_active_nodes(active_list, Data_Manager.get_field("Active Nodes"),
                                     collect(nodes))
    compute_parabolic_problems_after_model_evaluation(active_nodes, run, dt)
    @. velocities = (uNP1 - uN) / dt
    if "Damage" in run.models
        damageN = Data_Manager.get_damage("N")
        damageNP1 = Data_Manager.get_damage("NP1")
        for i in active_nodes
            damageNP1[i] > damageN[i] &&
                return StepFailed("damage initiated; the stiffness matrix does not follow damage")
        end
    end
    return nothing
end

end
