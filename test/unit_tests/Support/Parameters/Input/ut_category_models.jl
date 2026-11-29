# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

const CMID = PeriLab.InputDeck

function ut_category_deck(models; block = Dict{String,Any}())
    return Dict{String,Any}("Discretization" => Dict{String,Any}("Type" => "Text File",
                                             "Input Mesh File" => "m.txt"),
                            "Blocks" => Dict{String,Any}("block_1" =>
                                                 merge(Dict{String,Any}("Block ID" => 1,
                                                                        "Density" =>
                                                                            1.0,
                                                                        "Horizon" =>
                                                                            1.0),
                                                       block)),
                            "Models" => Dict{String,Any}(models),
                            "Solver" => Dict{String,Any}("Initial Time" => 0.0,
                                             "Final Time" => 1.0,
                                             "Verlet" => Dict{String,Any}()))
end
ut_category_messages(ctx) = Dict(e.path => e.message for e in ctx.errors)

@testset "additive input errors" begin
    _, ctx = CMID.read_input(ut_category_deck(Dict("Additive Models" => Dict("Add" =>
                                                            Dict("Additive Model" => "Simple",
                                                                 "Print Temperature" =>
                                                                     100.0)))))
    msg = ut_category_messages(ctx)["Models.\"Additive Models\".Add.\"Additive Model\""]
    @test startswith(msg, "model \"Simple\"")
    input, ctx = CMID.read_input(ut_category_deck(Dict{String,Any}()))
    @test isempty(input.additives)
end

@testset "degradation models are parsed into typed structs" begin
    input, ctx = CMID.read_input(ut_category_deck(Dict("Degradation Models" =>
                                                           Dict("Deg" =>
                                                                    Dict("Degradation Model" => "Thermal Decomposition",
                                                                         "Decomposition Temperature" =>
                                                                             50)))))
    @test isempty(ctx.errors)
    @test input.degradations["Deg"].decomposition_temperature == 50.0
    _, ctx = CMID.read_input(ut_category_deck(Dict("Degradation Models" => Dict("Deg" =>
                                                            Dict("Degradation Model" => "Thermal Decomposition")))))
    @test ut_category_messages(ctx)["Models.\"Degradation Models\".Deg.\"Decomposition Temperature\""] ==
          "missing (required by Thermal Decomposition)"
end

function ut_thermal(entry)
    return CMID.read_input(ut_category_deck(Dict("Thermal Models" =>
                                                     Dict("Th" => Dict{String,Any}(entry)))))
end
const TH_PATH = "Models.\"Thermal Models\".Th"

@testset "thermal models are parsed into typed structs" begin
    input, ctx = ut_thermal(Dict("Thermal Model" => "Thermal Flow + Heat Transfer",
                                 "Thermal Conductivity" => 2.0, "Type" => "Correspondence",
                                 "Heat Transfer Coefficient" => 1.0,
                                 "Environmental Temperature" => "20+t"))
    @test isempty(ctx.errors)
    th = input.thermals["Th"]
    @test th.base.thermal_conductivity == 2.0
    flow, transfer = th.model.parts
    @test string(flow.type) == "Correspondence"
    @test transfer.environmental_temperature == "20+t"
    @test transfer.allow_surface_change
    input, _ = ut_thermal(Dict("Thermal Model" => "Thermal Flow+Heat Transfer",
                               "Heat Transfer Coefficient" => 1.0,
                               "Environmental Temperature" => 30))
    flow, transfer = input.thermals["Th"].model.parts
    @test string(flow.type) == "BondBased"                     # default
    @test transfer.environmental_temperature === 30.0
    @test input.thermals["Th"].base.thermal_conductivity === nothing
    input, _ = ut_thermal(Dict("Thermal Model" => "Thermal Expansion",
                               "Thermal Expansion Coefficient" => [1.0, 2.0]))
    @test input.thermals["Th"].model.thermal_expansion_coefficient == [1.0, 2.0]
    @test input.thermals["Th"].model.reference_temperature === nothing
    input, _ = ut_thermal(Dict("Thermal Model" => "HETVAL", "File" => "h.so",
                               "Property_1" => 2.0))
    @test input.thermals["Th"].model.number_of_state_variables == 1
end

@testset "thermal input errors" begin
    _, ctx = ut_thermal(Dict("Thermal Model" => "Thermal Flow", "Type" => "Bond"))
    @test haskey(ut_category_messages(ctx), "$TH_PATH.Type")
    _, ctx = ut_thermal(Dict("Thermal Model" => "Heat Transfer",
                             "Heat Transfer Coefficient" => 1.0,
                             "Environmental Temperature" => 1.0,
                             "Bed Temperature" => 1.0,
                             "Bed Heat Transfer Coefficient" => 1.0,
                             "Bed Thermal Conductivity" => 1.0))
    @test ut_category_messages(ctx)["$TH_PATH.\"Bed Thermal Conductivity\""] ==
          "give either Bed Heat Transfer Coefficient or Bed Thermal Conductivity"
    _, ctx = ut_thermal(Dict("Thermal Model" => "Heat Transfer",
                             "Heat Transfer Coefficient" => 1.0,
                             "Environmental Temperature" => 1.0,
                             "Bed Thermal Conductivity" => 1.0))
    @test ut_category_messages(ctx)["$TH_PATH.\"Bed Temperature\""] ==
          "required for the heat exchange with the build plate"
    _, ctx = ut_thermal(Dict("Thermal Model" => "HETVAL", "File" => "h.so",
                             "HETVAL Material Name" => repeat("x", 81)))
    @test ut_category_messages(ctx)["$TH_PATH.\"HETVAL Material Name\""] ==
          "at most 80 characters (Fortran)"
    _, ctx = ut_thermal(Dict("Thermal Model" => "Heat Transfer",
                             "Heat Transfer Coefficient" => 1.0,
                             "Environmental Temperature" => 30, "Type" => "Bond based"))
    @test startswith(ut_category_messages(ctx)["$TH_PATH.Type"], "unknown key")
    _, ctx = ut_thermal(Dict("Thermal Model" => "Thermal Expansion",
                             "Thermal Expansion Coefficient" => 1e-4,
                             "Melt Viscosity" => 1e-3))
    @test any(e -> e.message == "needs a Solidification Temperature (Tg)", ctx.errors)
    _, ctx = ut_thermal(Dict("Thermal Model" => "Thermal Expansion",
                             "Thermal Expansion Coefficient" => 1e-4,
                             "Solidification Temperature" => 353.15,
                             "Melt Viscosity" => 1e-3))
    @test any(e -> e.message == "needs a Viscosity at Solidification", ctx.errors)
    @test any(e -> e.message == "needs a Melt Temperature", ctx.errors)
    _, ctx = ut_thermal(Dict("Thermal Model" => "Thermal Expansion",
                             "Thermal Expansion Coefficient" => 1e-4,
                             "Solidification Temperature" => 353.15,
                             "Viscosity at Solidification" => 1e6,
                             "Melt Viscosity" => 1e-3, "Melt Temperature" => 508.15,
                             "WLF C1" => 8.0))
    @test startswith(ut_category_messages(ctx)["$TH_PATH.\"WLF C1\""], "must be larger")
end

@testset "pre-calculation switches" begin
    global_switches = Dict("Deformed Bond Geometry" => true, "Shape Tensor" => false,
                           "Bond Associated Deformation Gradient" => false)
    input, ctx = CMID.read_input(ut_category_deck(Dict("Pre Calculation Global" =>
                                                           global_switches,
                                                       "Pre Calculation Models" =>
                                                           Dict("Pre" =>
                                                                    Dict("Deformation Gradient" =>
                                                                             true)))))
    @test isempty(ctx.errors)
    @test input.pre_calculation_global ==
          Dict("Deformed Bond Geometry" => true, "Shape Tensor" => false)
    @test input.pre_calculations["Pre"] == Dict("Deformation Gradient" => true)
    _, ctx = CMID.read_input(ut_category_deck(Dict("Pre Calculation Global" =>
                                                       Dict("Bond Associated Deformation Gradient" =>
                                                                true))))
    @test ut_category_messages(ctx)["Models.\"Pre Calculation Global\".\"Bond Associated Deformation Gradient\""] ==
          "no longer supported; use \"Bond Associated Correspondence\""
    _, ctx = CMID.read_input(ut_category_deck(Dict("Pre Calculation Global" =>
                                                       Dict("Shape Tenser" => true))))
    @test ut_category_messages(ctx)["Models.\"Pre Calculation Global\".\"Shape Tenser\""] ==
          "unknown key — did you mean \"Shape Tensor\"?"
    input, _ = CMID.read_input(ut_category_deck(Dict{String,Any}()))
    @test input.pre_calculation_global === nothing
    @test isempty(input.pre_calculations)
end

@testset "unknown Models sections" begin
    _, ctx = CMID.read_input(ut_category_deck(Dict("Thermal Modells" => Dict())))
    @test ut_category_messages(ctx)["Models.\"Thermal Modells\""] ==
          "unknown key — did you mean \"Thermal Models\"?"
    input, ctx = CMID.read_input(ut_category_deck(Dict("Pre Calculation Globals" =>
                                                           Dict("Shape Tensor" => true)));
                                 strict = false)
    @test input !== nothing
    @test any(e -> e.severity == :warning &&
                   e.path == "Models.\"Pre Calculation Globals\"", ctx.errors)
end

@testset "rotational symmetry input" begin
    function rs_deck(rs)
        d = ut_category_deck(Dict())
        d["Discretization"]["Rotational Symmetry"] = rs
        return d
    end
    input, ctx = CMID.read_input(rs_deck(Dict("Axis" => "z", "Axis Origin X" => 1.0,
                                              "Sector Angle" => 2pi / 2750)))
    @test isempty(ctx.errors)
    rs = input.sections.discretization.rotational_symmetry
    @test rs.axis == "z"
    @test rs.axis_origin_x == 1.0 && rs.axis_origin_y == 0.0
    @test rs.sector_angle ≈ 2pi / 2750
    @test CMID.read_input(ut_category_deck(Dict()))[1].sections.discretization.rotational_symmetry ===
          nothing
    path = "Discretization.\"Rotational Symmetry\""
    _, ctx = CMID.read_input(rs_deck(Dict("Axis" => "z", "Sector Angle" => 0.1)))
    @test ut_category_messages(ctx)["$path.\"Sector Angle\""] ==
          "2π / Sector Angle must be an integer (a full ring of slices)"
    _, ctx = CMID.read_input(rs_deck(Dict("Axis" => "w", "Sector Angle" => 2pi / 100)))
    @test haskey(ut_category_messages(ctx), "$path.Axis")
    _, ctx = CMID.read_input(rs_deck(Dict("Axis" => "z", "Sector Angle" => -1.0)))
    @test haskey(ut_category_messages(ctx), "$path.\"Sector Angle\"")
end
