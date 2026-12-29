# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

const BMAT = PeriLab.Solver_Manager.Model_Factory.Material
const BBASIS = PeriLab.Solver_Manager.Material_Basis
const LEGACY = isdefined(@__MODULE__, :LegacyMaterialOracle) ? LegacyMaterialOracle :
               (include(joinpath(@__DIR__, "legacy_material_oracle.jl"));
                LegacyMaterialOracle)

function ut_reset(dof; nnodes = 3)
    PeriLab.Data_Manager.initialize_data()
    PeriLab.Data_Manager.set_num_controller(nnodes)
    PeriLab.Data_Manager.set_dof(dof)
end

# legacy completion and typed completion on the same raw block, each on a fresh Data_Manager
function ut_both(raw; dof = 3, setup = () -> nothing)
    ut_reset(dof)
    setup()
    legacy = Dict{String,Any}(raw)
    LEGACY.get_all_elastic_moduli(legacy)
    legacy_values = Dict(k => copy(legacy[k])
                         for k in ("Bulk Modulus", "Young's Modulus", "Shear Modulus",
                             "Poisson's Ratio"))
    ut_reset(dof)
    setup()
    typed = typed_block_material(raw; dof = dof)
    return legacy_values, typed
end

function ut_same(legacy, m::BMAT.ElasticModuli)
    return isapprox(legacy["Bulk Modulus"], m.bulk_modulus) &&
           isapprox(legacy["Young's Modulus"], m.youngs_modulus) &&
           isapprox(legacy["Shear Modulus"], m.shear_modulus) &&
           isapprox(legacy["Poisson's Ratio"], m.poissons_ratio)
end

@testset "isotropic completion matches the legacy completion" begin
    for raw in [
            Dict("Material Model" => "PD Solid Elastic", "Bulk Modulus" => 10.0,
                 "Shear Modulus" => 10.0),
            Dict("Material Model" => "PD Solid Elastic", "Bulk Modulus" => 5.0,
                 "Young's Modulus" => 1.25),
            Dict("Material Model" => "PD Solid Elastic", "Poisson's Ratio" => 0.45,
                 "Shear Modulus" => 1.25),
            Dict("Material Model" => "PD Solid Elastic", "Young's Modulus" => 5.0,
                 "Poisson's Ratio" => 0.125, "Symmetry" => "isotropic"),
            Dict("Material Model" => "PD Solid Elastic", "Bulk Modulus" => 1.0,
                 "Shear Modulus" => 10.0, "Poisson's Ratio" => 0.2),
            Dict("Material Model" => "Unified Bond-based Elastic",
                 "Young's Modulus" => 5.0, "Poisson's Ratio" => 0.125,
                 "Symmetry" => "isotropic plane strain")]
        legacy, typed = ut_both(raw)
        @test typed isa BMAT.BlockMaterial
        @test ut_same(legacy, typed.moduli)
    end
end

@testset "bond-based fixed Poisson's ratio" begin
    for (dof, nu) in ((2, 1 / 3), (3, 1 / 4))
        legacy, typed = ut_both(Dict("Material Model" => "Bond-based Elastic",
                                     "Young's Modulus" => 5.0, "Poisson's Ratio" => 0.125,
                                     "Symmetry" =>
                                         dof == 2 ? "isotropic plane stress" :
                                         "isotropic"); dof = dof)
        @test typed.moduli.poissons_ratio == nu
        @test typed.moduli.youngs_modulus == 5.0
        @test ut_same(legacy, typed.moduli)
    end
end

@testset "moduli from a mesh field" begin
    setup = () -> PeriLab.Data_Manager.create_constant_node_scalar_field("Bulk_Modulus",
                                                                         Float64;
                                                                         default_value = 10)
    legacy, typed = ut_both(Dict("Material Model" => "PD Solid Elastic",
                                 "Shear Modulus" => 10.0); setup = setup)
    @test typed.moduli.youngs_modulus == [22.5, 22.5, 22.5]
    @test ut_same(legacy, typed.moduli)
    @test PeriLab.Data_Manager.get_field("Young's_Modulus") == [22.5, 22.5, 22.5]
    @test BMAT.modulus(typed.moduli.youngs_modulus, 2) == 22.5
    @test BMAT.modulus(5.0, 2) == 5.0
end

@testset "Hooke-matrix symmetries have no isotropic moduli" begin
    ut_reset(3)
    m = typed_block_material(Dict("Material Model" => "Correspondence Elastic",
                                  "Symmetry" => "orthotropic",
                                  "Young's Modulus X" => 1.0, "Young's Modulus Y" => 1.0,
                                  "Young's Modulus Z" => 1.0, "Poisson's Ratio XY" => 0.3,
                                  "Poisson's Ratio YZ" => 0.3, "Poisson's Ratio XZ" => 0.3,
                                  "Shear Modulus XY" => 1.0, "Shear Modulus YZ" => 1.0,
                                  "Shear Modulus XZ" => 1.0))
    @test m.moduli === nothing
end

@testset "too few isotropic constants" begin
    ut_reset(3)
    @test_logs (:error,
                "Minimum of two parameters are needed for isotropic material") @test_throws PeriLab.PeriLabError begin
        typed_block_material(Dict("Material Model" => "PD Solid Elastic",
                                  "Bulk Modulus" => 10.0))
    end
end

@testset "material_symmetry follows the legacy symmetry rules" begin
    for (sym, dof) in (("isotropic plane strain", 2), ("isotropic plane stress", 2),
        ("isotropic plane strain", 3), ("Isotropic Plane Stress", 2),
        ("isotropic", 3), (nothing, 2), (nothing, 3),
        ("iso Plane Strain", 3))
        legacy = sym === nothing ? Dict{String,Any}() : Dict{String,Any}("Symmetry" => sym)
        if dof == 3 && haskey(legacy, "Symmetry")
            legacy["Symmetry"] = replace(replace(legacy["Symmetry"],
                                                 r"plane strain$" => ""),
                                         r"plane stress$" => "")
        end
        @test BMAT.material_symmetry(sym, dof) == LEGACY.get_symmetry(legacy)
    end
end

@testset "Symmetry is matched case-insensitively" begin
    raw = Dict("Material Model" => "PD Solid Elastic",
               "Symmetry" => "Isotropic Plane Strain",
               "Bulk Modulus" => 10.0, "Shear Modulus" => 5.0)
    m = typed_block_material(raw; dof = 3)
    @test m.base.symmetry == "isotropic plane strain"
    @test m.symmetry == "3D"
    @test m.hooke_symmetry == "isotropic "
    @test typed_block_material(raw; dof = 2).symmetry == "plane strain"
end

@testset "model_parts of a single model" begin
    ut_reset(3)
    m = typed_block_material(Dict("Material Model" => "PD Solid Elastic",
                                  "Bulk Modulus" => 10.0, "Shear Modulus" => 10.0))
    @test BMAT.model_parts(m.model) == (m.model,)
end

@testset "model_function resolves the module function statically" begin
    ut_reset(3)
    m = typed_block_material(Dict("Material Model" => "Bond-based Elastic",
                                  "Young's Modulus" => 1.0))
    f(part) = PeriLab.ParameterSpec.model_function(part, Val(:compute_model))
    @test f(m.model) === BMAT.Bondbased_Elastic.compute_model
    # a constant return type means the call is dispatched at compile time
    @test Base.return_types(f, (typeof(m.model),)) ==
          [typeof(BMAT.Bondbased_Elastic.compute_model)]
    @test PeriLab.ParameterSpec.model_label(m.model) == "Bondbased_Elastic"
end

@testset "factory dispatches typed parts to their modules" begin
    ut_reset(3; nnodes = 2)
    m = typed_block_material(Dict("Material Model" => "Bond-based Elastic",
                                  "Young's Modulus" => 1.0))
    @test parentmodule(typeof(m.model)) === BMAT.Bondbased_Elastic
    @test hasmethod(BMAT.Bondbased_Elastic.compute_model,
                    Tuple{Vector{Int64},typeof(m.model),typeof(m),Int64,Float64,Float64})
    @test hasmethod(BMAT.Rigid.init_model,
                    Tuple{Vector{Int64},BMAT.Rigid.RigidParams,Any,Int64})
end

@testset "table follows the NP1 switch" begin
    ut_reset(3; nnodes = 2)
    dir = mktempdir()
    write(joinpath(dir, "ys.txt"), "header: Temperature Yield_Stress\n0 10\n100 20\n")
    N, NP1 = PeriLab.Data_Manager.create_node_scalar_field("Temperature", Float64)
    NP1 .= [0.0, 100.0]
    ctx = PeriLab.ParameterSpec.ParseContext(directory = dir)
    wb = PeriLab.ParameterSpec.parse_model(:material,
                                           Dict{String,Any}("Material Model" => "PD Solid Plastic",
                                                            "Bulk Modulus" => 1.0,
                                                            "Shear Modulus" => 1.0,
                                                            "Yield Stress" => "ys.txt"),
                                           "M", ctx; name_key = "Material Model")
    @test isempty(ctx.errors)
    m = BMAT.block_material(wb, 3)
    BMAT.bind_material!(m)
    @test PeriLab.ParameterSpec.value(m.model.yield_stress, 2) ≈ 20.0
    PeriLab.Data_Manager.create_constant_node_scalar_field("Active", Bool;
                                                           default_value = true)
    PeriLab.Data_Manager.switch_NP1_to_N()
    PeriLab.Data_Manager.get_field("Temperature", "NP1") .= [100.0, 0.0]
    BMAT.bind_material!(m)
    @test PeriLab.ParameterSpec.value(m.model.yield_stress, 1) ≈ 20.0
    @test PeriLab.ParameterSpec.value(m.model.yield_stress, 2) ≈ 10.0
end

@testset "composite parts in order" begin
    ut_reset(3; nnodes = 2)
    m = typed_block_material(Dict("Material Model" => "PD Solid Elastic + PD Solid Plastic",
                                  "Bulk Modulus" => 1.0, "Shear Modulus" => 1.0,
                                  "Yield Stress" => 2.0))
    @test parentmodule.(typeof.(BMAT.model_parts(m.model))) ==
          (BMAT.PD_Solid_Elastic, BMAT.PD_Solid_Plastic)
end

@testset "binding is cheap when a material has no tables" begin
    ut_reset(3; nnodes = 2)
    m = typed_block_material(Dict("Material Model" => "PD Solid Elastic",
                                  "Bulk Modulus" => 1.0, "Shear Modulus" => 1.0))
    BMAT.bind_material!(m)
    @test (@allocated BMAT.bind_material!(m)) < 1000
end

@testset "block materials are not written to checkpoints" begin
    ut_reset(3; nnodes = 2)
    m = typed_block_material(Dict("Material Model" => "PD Solid Elastic",
                                  "Bulk Modulus" => 1.0, "Shear Modulus" => 1.0))
    PeriLab.Data_Manager.set_block_models(1, PeriLab.Data_Manager.BlockModels(material = m))
    dir = mktempdir()
    PeriLab.Data_Manager.write_checkpoint(dir, 0)
    PeriLab.Data_Manager.set_block_models(1, PeriLab.Data_Manager.BlockModels())
    PeriLab.Data_Manager.read_checkpoint!(dir, 0)
    # rebuilt from the input by read_properties, never restored from a checkpoint
    @test PeriLab.Data_Manager.get_block_models(1).material === nothing
end

function ut_legacy_dict(raw; dof)
    ut_reset(dof)
    legacy = Dict{String,Any}(raw)
    LEGACY.get_all_elastic_moduli(legacy)
    return legacy
end

@testset "typed Hooke matrix equals legacy" begin
    ortho = Dict("Young's Modulus X" => 2.0, "Young's Modulus Y" => 1.5,
                 "Young's Modulus Z" => 1.0, "Poisson's Ratio XY" => 0.3,
                 "Poisson's Ratio YZ" => 0.25, "Poisson's Ratio XZ" => 0.2,
                 "Shear Modulus XY" => 0.7, "Shear Modulus YZ" => 0.6,
                 "Shear Modulus XZ" => 0.5)
    aniso = Dict("C$i$j" => (i == j ? 100.0 * i : 1.0 * i + j) for i in 1:6 for j in i:6)
    cases = [
        (3,
         Dict("Symmetry" => "isotropic", "Bulk Modulus" => 10.0, "Shear Modulus" => 4.0)),
        (2,
         Dict("Symmetry" => "isotropic plane strain", "Bulk Modulus" => 10.0,
              "Shear Modulus" => 4.0)),
        (2,
         Dict("Symmetry" => "isotropic plane stress", "Young's Modulus" => 10.0,
              "Poisson's Ratio" => 0.3)),
        (2,
         Dict("Symmetry" => "something else", "Young's Modulus" => 10.0,
              "Poisson's Ratio" => 0.3)),
        (3, merge(Dict("Symmetry" => "orthotropic"), ortho)),
        (2, merge(Dict("Symmetry" => "orthotropic plane strain"), ortho)),
        (3, merge(Dict("Symmetry" => "transverse isotropic"), ortho)),
        (2, merge(Dict("Symmetry" => "transverse isotropic plane strain"), ortho)),
        (2, merge(Dict("Symmetry" => "transverse isotropic plane stress"), ortho)),
        (3, merge(Dict{String,Any}("Symmetry" => "anisotropic"), aniso)),
        (2, merge(Dict{String,Any}("Symmetry" => "anisotropic plane strain"), aniso))]
    for (dof, raw) in cases
        raw = merge(Dict{String,Any}("Material Model" => "Correspondence Elastic"), raw)
        legacy = ut_legacy_dict(raw; dof = dof)
        ut_reset(dof)
        m = typed_block_material(raw; dof = dof)
        @test Matrix(BBASIS.hooke_matrix(m, dof, 2)) ≈
              Matrix(LEGACY.get_Hooke_matrix(legacy, legacy["Symmetry"], dof, 2))
    end
end

@testset "hooke_symmetry follows the dict the legacy path used" begin
    @test BMAT.hooke_symmetry(nothing, 3) == "isotropic"
    @test BMAT.hooke_symmetry("isotropic plane strain", 3) == "isotropic "
    @test BMAT.hooke_symmetry("isotropic plane strain", 2) == "isotropic plane strain"
    @test BMAT.hooke_symmetry("orthotropic", 3) == "orthotropic"
end

@testset "Hooke matrix from a table" begin
    ut_reset(3; nnodes = 2)
    dir = mktempdir()
    write(joinpath(dir, "ex.txt"),
          "header: Temperature Young's_Modulus_X\n0 1000\n100 3000\n")
    N, NP1 = PeriLab.Data_Manager.create_node_scalar_field("Temperature", Float64)
    NP1 .= [0.0, 100.0]
    raw = Dict{String,Any}("Material Model" => "Correspondence Elastic",
                           "Symmetry" => "orthotropic", "Young's Modulus X" => "ex.txt",
                           "Young's Modulus Y" => 1.5e3, "Young's Modulus Z" => 1.0e3,
                           "Poisson's Ratio XY" => 0.3, "Poisson's Ratio YZ" => 0.25,
                           "Poisson's Ratio XZ" => 0.2, "Shear Modulus XY" => 700.0,
                           "Shear Modulus YZ" => 600.0, "Shear Modulus XZ" => 500.0)
    ctx = PeriLab.ParameterSpec.ParseContext(directory = dir)
    wb = PeriLab.ParameterSpec.parse_model(:material, raw, "M", ctx;
                                           name_key = "Material Model")
    @test isempty(ctx.errors)
    m = BMAT.block_material(wb, 3)
    BMAT.bind_material!(m)
    constant_x(E) = begin
        r = copy(raw)
        r["Young's Modulus X"] = E
        ut_reset(3; nnodes = 2)
        BBASIS.hooke_matrix(typed_block_material(r; dof = 3), 3, 1)
    end
    @test Matrix(BBASIS.hooke_matrix(m, 3, 1)) ≈ Matrix(constant_x(1000.0))
    @test Matrix(BBASIS.hooke_matrix(m, 3, 2)) ≈ Matrix(constant_x(3000.0))
end

@testset "typed flaw function" begin
    ut_reset(3)
    flaw = Dict("Active" => true, "Function" => "Pre-defined", "Flaw Size" => 0.2,
                "Flaw Magnitude" => 0.5, "Flaw Location X" => 1.0, "Flaw Location Y" => 0.5)
    m = typed_block_material(Dict("Material Model" => "PD Solid Elastic",
                                  "Bulk Modulus" => 1.0, "Shear Modulus" => 1.0,
                                  "Flaw Function" => flaw))
    for coor in ([1.0, 0.5], [1.1, 0.4, 0.2], [3.0, 3.0])
        @test BBASIS.flaw_function(m.base.flaw_function, coor, 10.0) ≈
              LEGACY.flaw_function(Dict("Flaw Function" => flaw), coor, 10.0)
    end
    @test BBASIS.flaw_function(nothing, [0.0, 0.0], 10.0) == 10.0
    inactive = typed_block_material(Dict("Material Model" => "PD Solid Elastic",
                                         "Bulk Modulus" => 1.0, "Shear Modulus" => 1.0,
                                         "Flaw Function" => Dict("Active" => false,
                                              "Function" => "Pre-defined")))
    @test BBASIS.flaw_function(inactive.base.flaw_function, [0.0, 0.0], 10.0) == 10.0
    # an incomplete active flaw function is an input error
    @test_throws PeriLab.PeriLabError typed_block_material(Dict("Material Model" => "PD Solid Elastic",
                                                                "Bulk Modulus" => 1.0,
                                                                "Shear Modulus" => 1.0,
                                                                "Flaw Function" =>
                                                                    Dict("Active" => true,
                                                                         "Function" => "Pre-defined")))
end

@testset "extras reach the block material" begin
    ut_reset(3)
    m = typed_block_material(Dict("Material Model" => "Correspondence UMAT",
                                  "File" => "x.so",
                                  "Number of Properties" => 2, "Property_1" => 3.0,
                                  "Young's Modulus" => 1.0, "Poisson's Ratio" => 0.3))
    @test m.extras == Dict{String,Any}("Property_1" => 3.0)
    @test m.hooke_symmetry == "isotropic"
end

const BCORR = BMAT.Correspondence

@testset "Correspondence Elastic typed init equals legacy" begin
    for (dof, raw) in ((3,
                        Dict("Symmetry" => "isotropic", "Bulk Modulus" => 10.0,
                             "Shear Modulus" => 4.0)),
                       (2,
                        Dict("Symmetry" => "isotropic plane strain",
                             "Young's Modulus" => 10.0, "Poisson's Ratio" => 0.3)))
        raw = merge(Dict{String,Any}("Material Model" => "Correspondence Elastic"), raw)
        legacy = ut_legacy_dict(raw; dof = dof)
        ut_reset(dof; nnodes = 2)
        m = typed_block_material(raw; dof = dof)
        BCORR.Correspondence_Elastic.init_model([1, 2], m.model, m, 1)
        C = PeriLab.Data_Manager.get_field("Material Gradient")
        for iID in 1:2
            @test C[iID, :, :] ≈ Matrix(LEGACY.get_Hooke_matrix(legacy, legacy["Symmetry"],
                                                 dof, iID))
        end
        @test hasmethod(BCORR.Correspondence_Elastic.compute_stresses,
                        Tuple{Vector{Int64},Int64,typeof(m.model),typeof(m),Float64,Float64,
                              Array{Float64,3},Array{Float64,3},Array{Float64,3}})
    end
end

# Radial return of the trial stress diag(0.5, 0, 0) to the yield stress 0.01: the
# deviator diag(1/3, -1/6, -1/6) is scaled by 0.01 / 0.5, the pressure 1/6 is kept.
# (The legacy reference had the deviator scaled to 2/3 of the yield stress and no pressure.)
const UT_PLASTIC_REFERENCE = let s = [1 / 3, -1 / 6, -1 / 6] .* (0.01 / 0.5) .+ 1 / 6
    r = zeros(2, 3, 3)
    for i in 1:3
        r[:, i, i] .= s[i]
    end
    r
end

@testset "Correspondence Plastic typed compute radial return" begin
    dof = 3
    nnodes = 2
    raw = Dict{String,Any}("Material Model" => "Correspondence Elastic + Correspondence Plastic",
                           "Symmetry" => "isotropic", "Bulk Modulus" => 10.0,
                           "Shear Modulus" => 4.0, "Yield Stress" => 0.01)
    ut_reset(dof; nnodes = nnodes)
    coor = PeriLab.Data_Manager.create_constant_node_vector_field("Coordinates", Float64,
                                                                  dof)
    coor .= [0.0 0.0 0.0; 1.0 0.0 0.0]
    m = typed_block_material(raw; dof = dof)
    p = m.model.parts[2]
    BCORR.Correspondence_Plastic.init_model(collect(1:nnodes), p, m, 1)
    strain_inc = zeros(nnodes, dof, dof)
    strain_inc[:, 1, 1] .= 0.02
    strain_inc[:, 1, 2] .= 0.01
    strain_inc[:, 2, 1] .= 0.01
    stress_N = zeros(nnodes, dof, dof)
    stress_NP1 = zeros(nnodes, dof, dof)
    stress_NP1[:, 1, 1] .= 0.5
    BCORR.Correspondence_Plastic.compute_stresses(collect(1:nnodes), dof, p, m, 0.0, 1.0,
                                                  strain_inc, stress_N, stress_NP1)
    @test stress_NP1 ≈ UT_PLASTIC_REFERENCE
end

@testset "zero energy control skips UMAT" begin
    ut_reset(3; nnodes = 2)
    elastic = typed_block_material(Dict("Material Model" => "Correspondence Elastic",
                                        "Bulk Modulus" => 1.0, "Shear Modulus" => 1.0))
    umat = typed_block_material(Dict("Material Model" => "Correspondence UMAT",
                                     "File" => "x.so", "Number of Properties" => 1,
                                     "Young's Modulus" => 1.0, "Poisson's Ratio" => 0.3))
    vumat = typed_block_material(Dict("Material Model" => "Correspondence VUMAT",
                                      "File" => "x.so", "Number of Properties" => 1,
                                      "Young's Modulus" => 1.0, "Poisson's Ratio" => 0.3))
    GZEC = PeriLab.Solver_Manager.Zero_Energy_Control.Global_Zero_Energy_Control
    @test !GZEC.is_umat(elastic)
    @test GZEC.is_umat(umat)
    @test !GZEC.is_umat(vumat)
end

@testset "typed zero energy control init" begin
    ut_reset(3; nnodes = 2)
    m = typed_block_material(Dict("Material Model" => "Correspondence Elastic",
                                  "Bulk Modulus" => 10.0, "Shear Modulus" => 4.0,
                                  "Zero Energy Control" => "Global"))
    ZEC = PeriLab.Solver_Manager.Zero_Energy_Control
    ZEC.init_model([1, 2], m, 1)
    @test PeriLab.Data_Manager.get_analysis_model("Zero Energy Control Model", 1) ==
          ["Global"]
    @test PeriLab.Data_Manager.get_field("Material Gradient")[2, :, :] ≈
          Matrix(BBASIS.hooke_matrix(m, 3, 2))
    ut_reset(3; nnodes = 2)
    plain = typed_block_material(Dict("Material Model" => "Correspondence Elastic",
                                      "Bulk Modulus" => 10.0, "Shear Modulus" => 4.0))
    ZEC.init_model([1, 2], plain, 1)
    @test PeriLab.Data_Manager.get_analysis_model("Zero Energy Control Model", 1) == [""]
end

function ut_umat_file()
    file = "./src/Models/Material/UMATs/libperuser.so"
    isfile(file) || (file = "../src/Models/Material/UMATs/libperuser.so")
    return file
end

@testset "UMAT properties from extras" begin
    ut_reset(3; nnodes = 2)
    UMAT = BCORR.Correspondence_UMAT
    file = ut_umat_file()
    m = typed_block_material(Dict("Material Model" => "Correspondence UMAT", "File" => file,
                                  "Number of Properties" => 3, "Property_1" => 2,
                                  "Property_3" => 2.4, "Young's Modulus" => 2.0,
                                  "Poisson's Ratio" => 0.1))
    UMAT.init_model([1, 2], m.model, m, 1)
    props = PeriLab.Data_Manager.get_field("Properties")
    @test props[1] == 2.0 && props[2] == 0.0 && props[3] == 2.4
    @test PeriLab.Data_Manager.get_field("Material Gradient")[1, :, :] ≈
          Matrix(BBASIS.hooke_matrix(m, 3, 1))
    @test UMAT.umat_file_path == joinpath(pwd(), PeriLab.Data_Manager.get_directory(), file)
end

@testset "UMAT gets the stress and the deformation gradient of the last step" begin
    ut_reset(3; nnodes = 3)
    DM = PeriLab.Data_Manager
    UMAT = BCORR.Correspondence_UMAT
    file = replace(ut_umat_file(), "libperuser" => "libusertest")
    m = typed_block_material(Dict("Material Model" => "Correspondence UMAT", "File" => file,
                                  "Number of Properties" => 1, "Property_1" => 2.0,
                                  "Symmetry" => "isotropic",
                                  "Young's Modulus" => 2.0, "Poisson's Ratio" => 0.1))
    DM.create_constant_node_vector_field("Coordinates", Float64, 3)
    DM.create_node_tensor_field("Strain", Float64, 3)
    DM.create_constant_node_tensor_field("Inverse Shape Tensor", Float64, 3)
    F = DM.create_constant_node_tensor_field("Deformation Gradient", Float64, 3)
    UMAT.init_model([1, 2, 3], m.model, m, 1)
    F0 = DM.get_field("DFGRD0")
    @test F0[3, :, :] == [1.0 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 1.0]
    for iID in 1:3
        F[iID, :, :] = [1.0+iID 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 1.0]
    end
    # usertest.f (3D only) multiplies STRESS by Property_1: every node has to start from its
    # own stress
    stress_N = zeros(3, 3, 3)
    for iID in 1:3
        stress_N[iID, :, :] = iID .* [1.0 6.0 5.0; 6.0 2.0 4.0; 5.0 4.0 3.0]
    end
    stress_NP1 = zeros(3, 3, 3)
    UMAT.compute_stresses([1, 2, 3], 3, m.model, m, 0.0, 1.0, zeros(3, 3, 3), stress_N,
                          stress_NP1)
    @test stress_NP1 == 2 .* stress_N
    @test F0 == F
    # the next step does not see later changes of the deformation gradient
    F[1, 1, 1] = 7.0
    @test F0[1, 1, 1] == 2.0
end

@testset "UMAT and VUMAT typed init errors" begin
    for (UM, name_key, model) in ((BCORR.Correspondence_UMAT, "UMAT Material Name",
                                   "Correspondence UMAT"),
                                  (BCORR.Correspondence_VUMAT, "VUMAT Material Name",
                                   "Correspondence VUMAT"))
        ut_reset(3; nnodes = 2)
        file = ut_umat_file()
        missing_file = typed_block_material(Dict("Material Model" => model,
                                                 "File" => file * "_not_there",
                                                 "Number of Properties" => 1,
                                                 "Young's Modulus" => 2.0,
                                                 "Poisson's Ratio" => 0.1))
        @test_logs (:error,
                    "File $(joinpath(pwd(), PeriLab.Data_Manager.get_directory(), file * "_not_there")) does not exist, please check name and directory.") @test_throws PeriLab.PeriLabError begin
            UM.init_model([1, 2], missing_file.model, missing_file, 1)
        end
        long_name = typed_block_material(Dict("Material Model" => model, "File" => file,
                                              "Number of Properties" => 1,
                                              name_key => "a"^81,
                                              "Young's Modulus" => 2.0,
                                              "Poisson's Ratio" => 0.1))
        @test_logs (:error,
                    "Due to old Fortran standards only a name length of 80 is supported") @test_throws PeriLab.PeriLabError begin
            UM.init_model([1, 2], long_name.model, long_name, 1)
        end
    end
end

@testset "UMAT predefined fields (typed)" begin
    ut_reset(3; nnodes = 2)
    t2 = PeriLab.Data_Manager.create_constant_node_scalar_field("test_field_2", Float64)
    t2[1] = 7.3
    t3 = PeriLab.Data_Manager.create_constant_node_scalar_field("test_field_3", Float64)
    t3 .= 3
    m = typed_block_material(Dict("Material Model" => "Correspondence UMAT",
                                  "File" => ut_umat_file(), "Number of Properties" => 1,
                                  "Predefined Field Names" => "test_field_2 test_field_3",
                                  "Young's Modulus" => 2.0, "Poisson's Ratio" => 0.1))
    BCORR.Correspondence_UMAT.init_model([1, 2], m.model, m, 1)
    fields = PeriLab.Data_Manager.get_field("Predefined Fields")
    @test fields[1, 1] == 7.3 && fields[2, 2] == 3.0
end

@testset "typed correspondence dispatcher" begin
    ut_reset(3; nnodes = 2)
    PeriLab.Data_Manager.set_rotation(false)
    m = typed_block_material(Dict("Material Model" => "Correspondence Elastic",
                                  "Symmetry" => "isotropic", "Bulk Modulus" => 10.0,
                                  "Shear Modulus" => 4.0))
    @test m.correspondence
    BCORR.init_model([1, 2], m, 1)
    @test PeriLab.Data_Manager.get_field("Material Gradient")[1, :, :] ≈
          Matrix(BBASIS.hooke_matrix(m, 3, 1))
    ut_reset(3; nnodes = 2)
    nosym = typed_block_material(Dict("Material Model" => "Correspondence Elastic",
                                      "Bulk Modulus" => 10.0, "Shear Modulus" => 4.0))
    # as before (the dict got "isotropic" when Symmetry was missing): 3D runs isotropic
    BCORR.init_model([1, 2], nosym, 1)
    @test PeriLab.Data_Manager.get_field("Material Gradient")[1, :, :] ≈
          Matrix(BBASIS.hooke_matrix(nosym, 3, 1))
    @test nosym.hooke_symmetry == "isotropic"
    @test hasmethod(BCORR.compute_model,
                    Tuple{Vector{Int64},typeof(m),Int64,Float64,Float64})
    @test hasmethod(BCORR.Bond_Associated_Correspondence.compute_model,
                    Tuple{Vector{Int64},typeof(m),Int64,Float64,Float64})
end

@testset "UMAT state factor scales the moduli once" begin
    ut_reset(3; nnodes = 3)
    sv = PeriLab.Data_Manager.create_constant_node_scalar_field("State Variables", Float64)
    sv .= 2.0
    m = typed_block_material(Dict("Material Model" => "Correspondence UMAT",
                                  "File" => ut_umat_file(), "Number of Properties" => 1,
                                  "State Factor ID" => 1, "Young's Modulus" => 10.0,
                                  "Poisson's Ratio" => 0.25))
    @test m.moduli.youngs_modulus ≈ fill(20.0, 3)
    # the fields keep the unscaled moduli
    @test PeriLab.Data_Manager.get_field("Young's_Modulus") ≈ fill(10.0, 3)
    BCORR.Correspondence_UMAT.init_model([1, 2, 3], m.model, m, 1)
    @test PeriLab.Data_Manager.get_field("Young's_Modulus") ≈ fill(10.0, 3)
    @test PeriLab.Data_Manager.get_field("Material Gradient")[1, :, :] ≈
          Matrix(BBASIS.hooke_matrix(m, 3, 1))
end

@testset "state factor is not compounded over solver steps" begin
    ut_reset(3; nnodes = 3)
    sv = PeriLab.Data_Manager.create_constant_node_scalar_field("State Variables", Float64)
    sv .= 2.0
    raw = Dict("Material Model" => "PD Solid Elastic", "State Factor ID" => 1,
               "Young's Modulus" => 10.0, "Poisson's Ratio" => 0.25)
    # read_properties builds the block material again in every solver step
    for _ in 1:3
        @test typed_block_material(raw).moduli.youngs_modulus ≈ fill(20.0, 3)
    end
end

@testset "UMAT init with a state factor grows linearly with the node count" begin
    function umat_init_allocations(nnodes)
        ut_reset(3; nnodes = nnodes)
        m = typed_block_material(Dict("Material Model" => "Correspondence UMAT",
                                      "File" => ut_umat_file(), "Number of Properties" => 1,
                                      "State Factor ID" => 1, "Young's Modulus" => 10.0,
                                      "Poisson's Ratio" => 0.25))
        nodes = collect(1:nnodes)
        return @allocated BCORR.Correspondence_UMAT.init_model(nodes, m.model, m, 1)
    end
    umat_init_allocations(50)
    a1 = umat_init_allocations(500)
    a2 = umat_init_allocations(1000)
    @test a2 < 3 * a1
end

@testset "correspondence flag" begin
    ut_reset(3)
    @test typed_block_material(Dict("Material Model" => "Correspondence Elastic",
                                    "Bulk Modulus" => 1.0, "Shear Modulus" => 1.0)).correspondence
    @test !typed_block_material(Dict("Material Model" => "PD Solid Elastic",
                                     "Bulk Modulus" => 1.0, "Shear Modulus" => 1.0)).correspondence
    # the type decides, not the name
    elastic = BMAT.Correspondence.Correspondence_Elastic.CorrespondenceElasticParams()
    @test BMAT.correspondence_model(elastic, "My Model")
    plastic = typed_block_material(Dict("Material Model" => "Correspondence Elastic + Correspondence Plastic",
                                        "Bulk Modulus" => 1.0, "Shear Modulus" => 1.0,
                                        "Yield Stress" => 1.0))
    @test plastic.correspondence
    @test_logs (:error,
                "Material Model \"Correspondence Elastic + PD Solid Elastic\": correspondence models cannot be combined with other material models.") @test_throws PeriLab.PeriLabError typed_block_material(Dict("Material Model" => "Correspondence Elastic + PD Solid Elastic",
                                                                                                                                                                                                                  "Bulk Modulus" =>
                                                                                                                                                                                                                      1.0,
                                                                                                                                                                                                                  "Shear Modulus" =>
                                                                                                                                                                                                                      1.0))
end

@testset "a stiffness-matrix symmetry needs a correspondence model" begin
    ut_reset(3)
    raw = Dict{String,Any}("Material Model" => "PD Solid Elastic",
                           "Symmetry" => "anisotropic")
    for i in 1:6, j in i:6
        raw["C$i$j"] = 1.0
    end
    @test_logs (:error,
                "Material Model \"PD Solid Elastic\": Symmetry \"anisotropic\" defines a stiffness matrix, which only correspondence models support.") match_mode=:any @test_throws PeriLab.PeriLabError typed_block_material(raw)
    raw["Material Model"] = "Correspondence Elastic"
    @test typed_block_material(raw).moduli === nothing
end

@testset "critical bulk modulus" begin
    ut_reset(3)
    iso = typed_block_material(Dict("Material Model" => "PD Solid Elastic",
                                    "Bulk Modulus" => 7.0, "Shear Modulus" => 2.0))
    @test BMAT.critical_bulk_modulus(iso) == 7.0
    # an isotropic stiffness matrix (lambda = 4, mu = 3) gives K = lambda + 2mu/3
    lambda, mu = 4.0, 3.0
    c(i, j) = i <= 3 && j <= 3 ? (i == j ? lambda + 2mu : lambda) : (i == j ? mu : 0.0)
    aniso = typed_block_material(merge(Dict{String,Any}("Material Model" => "Correspondence Elastic",
                                                        "Symmetry" => "anisotropic"),
                                       Dict("C$i$j" => c(i, j) for i in 1:6 for j in i:6)))
    @test BMAT.critical_bulk_modulus(aniso) ≈ 6.0
    ortho = typed_block_material(Dict("Material Model" => "Correspondence Elastic",
                                      "Symmetry" => "orthotropic",
                                      "Young's Modulus X" => 2.5,
                                      "Young's Modulus Y" => 2.5,
                                      "Young's Modulus Z" => 2.5,
                                      "Poisson's Ratio XY" => 0.3,
                                      "Poisson's Ratio YZ" => 0.3,
                                      "Poisson's Ratio XZ" => 0.3,
                                      "Shear Modulus XY" => 2.5 / 2.6,
                                      "Shear Modulus YZ" => 2.5 / 2.6,
                                      "Shear Modulus XZ" => 2.5 / 2.6))
    @test BMAT.critical_bulk_modulus(ortho) ≈ 2.5 / (3 * (1 - 2 * 0.3))
    # the stiff fibre direction sets it, not the shear modulus (DIN6034: G_xy / 2 was
    # 30 times too soft, the time step too large)
    ut_reset(2)
    transverse = typed_block_material(Dict("Material Model" => "Correspondence Elastic",
                                           "Symmetry" => "transverse isotropic plane stress",
                                           "Young's Modulus X" => 135800.0,
                                           "Young's Modulus Y" => 11700.0,
                                           "Poisson's Ratio XY" => 0.31,
                                           "Shear Modulus XY" => 7900.0))
    nu_yx = 0.31 * 11700 / 135800
    q = 1 - 0.31 * nu_yx
    a, d, b = 135800 / q, 11700 / q, nu_yx * 135800 / q
    @test BMAT.critical_bulk_modulus(transverse) ≈
          ((a + d) / 2 + sqrt(((a - d) / 2)^2 + b^2)) / 2
    @test BMAT.critical_bulk_modulus(transverse) > 135800 / 2
end

@testset "pre-calculation dependencies" begin
    function ut_dependencies(raw)
        ut_reset(3; nnodes = 2)
        PeriLab.Data_Manager.set_block_id_list([1])
        PeriLab.Data_Manager.set_block_models(1,
                                              PeriLab.Data_Manager.BlockModels(material = typed_block_material(raw)))
        PeriLab.Solver_Manager.Model_Factory.Pre_Calculation.check_dependencies([1],
                                                                                ["Material"])
        return PeriLab.Data_Manager.get_block_models(1).pre_calculation
    end
    corr = Dict{String,Any}("Material Model" => "Correspondence Elastic",
                            "Symmetry" => "isotropic", "Bulk Modulus" => 1.0,
                            "Shear Modulus" => 1.0)
    p = ut_dependencies(merge(corr, Dict{String,Any}("Bond Associated" => true)))
    @test p == ["Deformed Bond Geometry", "Bond Associated Correspondence"]
    p = ut_dependencies(corr)
    @test p == ["Deformed Bond Geometry", "Shape Tensor", "Deformation Gradient"]
    p = ut_dependencies(Dict{String,Any}("Material Model" => "PD Solid Elastic",
                                         "Bulk Modulus" => 1.0, "Shear Modulus" => 1.0))
    @test p == ["Deformed Bond Geometry"]
end

@testset "strain Hooke matrix" begin
    ut_reset(2)
    m = typed_block_material(Dict("Material Model" => "PD Solid Elastic",
                                  "Symmetry" => "isotropic plane strain",
                                  "Bulk Modulus" => 10.0, "Shear Modulus" => 4.0))
    legacy = ut_legacy_dict(Dict{String,Any}("Material Model" => "PD Solid Elastic",
                                             "Symmetry" => "isotropic plane strain",
                                             "Bulk Modulus" => 10.0,
                                             "Shear Modulus" => 4.0); dof = 2)
    @test Matrix(BBASIS.hooke_matrix(m, 2)) ≈
          Matrix(LEGACY.get_Hooke_matrix(legacy, legacy["Symmetry"], 2))
end

@testset "matrix-based correspondence init takes the block material" begin
    MB = PeriLab.Solver_Manager.Correspondence_matrix_based
    ut_reset(3; nnodes = 2)
    m = typed_block_material(Dict("Material Model" => "Correspondence Elastic",
                                  "Symmetry" => "isotropic", "Bulk Modulus" => 1.0,
                                  "Shear Modulus" => 1.0,
                                  "Zero Energy Control" => "Global"))
    @test hasmethod(MB.init_model, Tuple{Vector{Int64},typeof(m),Int64})
    @test length(methods(MB.init_model)) == 1   # the Dict method is gone
end

@testset "dispatch without the material dict" begin
    MF = PeriLab.Solver_Manager.Model_Factory
    ut_reset(3; nnodes = 2)
    PeriLab.Data_Manager.set_block_id_list([1, 2])
    m = typed_block_material(Dict("Material Model" => "PD Solid Elastic",
                                  "Bulk Modulus" => 1.0, "Shear Modulus" => 1.0))
    PeriLab.Data_Manager.set_block_models(1, PeriLab.Data_Manager.BlockModels(material = m))
    @test MF.has_block_model(1, "Material Model")
    @test !MF.has_block_model(2, "Material Model")
    @test MF.block_model_parameters(1, "Material Model") === m
    @test !MF.has_block_model(1, "Damage Model")
    @test_logs (:error, "Block 2 has no material model defined.") @test_throws PeriLab.PeriLabError begin
        BMAT.init_model([1, 2], 2)
    end
    @test hasmethod(BMAT.compute_model,
                    Tuple{Vector{Int64},typeof(m),Int64,Float64,Float64})
end

@testset "2D symmetry check" begin
    ut_reset(2)
    m = typed_block_material(Dict("Material Model" => "PD Solid Elastic",
                                  "Symmetry" => "isotropic", "Bulk Modulus" => 1.0,
                                  "Shear Modulus" => 1.0); dof = 2)
    @test_logs (:error,
                "Model definition is missing; plane stress or plane strain has to be defined for 2D") @test_throws PeriLab.PeriLabError begin
        BMAT.check_material_symmetry(m, 2)
    end
    ok = typed_block_material(Dict("Material Model" => "PD Solid Elastic",
                                   "Symmetry" => "isotropic plane strain",
                                   "Bulk Modulus" => 1.0, "Shear Modulus" => 1.0); dof = 2)
    @test isnothing(BMAT.check_material_symmetry(ok, 2))
end

@testset "Young's modulus table over crystallinity" begin
    dir = mktempdir()
    write(joinpath(dir, "E_over_X.txt"),
          "header: Crystallinity Young's_Modulus\n" *
          join(("$x $(2100 + 51.1 * 100 * x)" for x in 0:0.05:0.5), "\n"))
    raw = Dict{String,Any}("Material Model" => "Correspondence Elastic",
                           "Symmetry" => "isotropic", "Young's Modulus" => "E_over_X.txt",
                           "Poisson's Ratio" => 0.33)
    function table_material()
        ctx = PeriLab.ParameterSpec.ParseContext(directory = dir)
        wb = PeriLab.ParameterSpec.parse_model(:material, raw, "PEEK", ctx;
                                               name_key = "Material Model")
        @test isempty(ctx.errors)
        return BMAT.block_material(wb, 3)
    end
    E(x) = 2100 + 5110 * x

    ut_reset(3; nnodes = 7)
    _, X = PeriLab.Data_Manager.create_node_scalar_field("Crystallinity", Float64)
    X .= [0.0, 0.18, 0.5, 0.7, -0.1, NaN, 0.3]
    active = PeriLab.Data_Manager.create_constant_node_scalar_field("Active", Bool;
                                                                    default_value = true)
    active[7] = false
    m = table_material()
    expected = [E(0.0), E(0.18), E(0.5), E(0.5), E(0.0), E(0.0), E(0.0)]
    @test m.moduli.youngs_modulus ≈ expected
    @test m.moduli.poissons_ratio == 0.33
    @test m.moduli.bulk_modulus ≈ expected ./ (3 - 6 * 0.33)
    # C_i = E_i / E_0 * C_0
    for i in 1:7
        @test BBASIS.hooke_matrix(m, 3, i) ≈
              expected[i] / E(0.0) * BBASIS.hooke_matrix(m, 3, 1)
    end
    # the table is evaluated once per step, the force models see constant moduli
    @test isempty(m.tables)
    # no compounding: every solver step builds the material again from the field
    for _ in 1:3
        @test table_material().moduli.youngs_modulus ≈ expected
    end
    # the shared modulus fields of mesh columns are neither read nor written
    @test !PeriLab.Data_Manager.has_key("Young's_Modulus")

    # field missing (e.g. a step before the crystallization model ran): value at X = 0
    ut_reset(3; nnodes = 2)
    m = table_material()
    @test m.moduli.youngs_modulus ≈ fill(E(0.0), 2)

    # a numeric Young's modulus is unchanged
    ut_reset(3; nnodes = 2)
    m = typed_block_material(Dict("Material Model" => "Correspondence Elastic",
                                  "Symmetry" => "isotropic", "Young's Modulus" => 2100.0,
                                  "Poisson's Ratio" => 0.33))
    @test m.moduli.youngs_modulus === 2100.0

    # invalid tables
    for (content, message) in [
            ("header: Crystallinity Young's_Modulus\n0 1\n", "at least 2"),
            ("header: Crystallinity Young's_Modulus\n0 1\n0.5 2\n0.2 3\n",
             "strictly increasing")]
        write(joinpath(dir, "bad.txt"), content)
        ctx = PeriLab.ParameterSpec.ParseContext(directory = dir)
        PeriLab.ParameterSpec.parse_model(:material,
                                          merge(raw, Dict("Young's Modulus" => "bad.txt")),
                                          "PEEK", ctx; name_key = "Material Model")
        @test any(e -> occursin(message, string(e)), ctx.errors)
    end
end

@testset "Young's modulus table refreshed from the current temperature" begin
    ut_reset(2; nnodes = 1)
    dir = mktempdir()
    write(joinpath(dir, "e.txt"), "header: Temperature Young's_Modulus\n20 3000\n80 300\n")
    write(joinpath(dir, "e_neg.txt"),
          "header: Temperature Young's_Modulus\n20 100\n80 0\n")
    N, NP1 = PeriLab.Data_Manager.create_node_scalar_field("Temperature", Float64)
    NP1 .= 20.0
    material(file) = begin
        raw = Dict{String,Any}("Material Model" => "Correspondence Elastic",
                               "Symmetry" => "isotropic plane stress",
                               "Young's Modulus" => file, "Poisson's Ratio" => 0.3)
        ctx = PeriLab.ParameterSpec.ParseContext(directory = dir)
        wb = PeriLab.ParameterSpec.parse_model(:material, raw, "M", ctx;
                                               name_key = "Material Model")
        @test isempty(ctx.errors)
        BMAT.block_material(wb, 2)
    end
    m = material("e.txt")
    hooke = zeros(1, 3, 3)
    NP1 .= 50.0
    @test BMAT.refresh_youngs_modulus!(m, [1], hooke, 2)
    @test hooke[1, 1, 1] ≈ 1650 / (1 - 0.3^2)
    @test hooke[1, :, :] ≈ Matrix(BBASIS.hooke_matrix(m, 2, 1))
    m_neg = material("e_neg.txt")
    NP1 .= 80.0
    @test_throws PeriLab.PeriLabExceptions.PeriLabError BMAT.refresh_youngs_modulus!(m_neg,
                                                                                     [1],
                                                                                     hooke,
                                                                                     2)
    constant = typed_block_material(Dict("Material Model" => "Correspondence Elastic",
                                         "Symmetry" => "isotropic plane stress",
                                         "Young's Modulus" => 1000.0,
                                         "Poisson's Ratio" => 0.3); dof = 2)
    @test !BMAT.refresh_youngs_modulus!(constant, [1], hooke, 2)
end
