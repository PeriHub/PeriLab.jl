# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

module Material

include("Material_Models/Ordinary/Ordinary.jl")

using TimerOutputs: @timeit, @timeit_debug
using ....Data_Manager
using ....PeriLabExceptions: @abort
using ....ModuleLoader: find_registered_modules, licensed_modules
using ....Helpers: each_call, with_dof
using .....ParameterSpec: @params, Dependent, register_base!, WithBase, Composite,
                          ParseContext, add_error!, join_path, Table1D, Constant,
                          bind_table!, dependent_tables,
                          value, model_parts, model_module,
                          model_function, parameter_spec
import .....ParameterSpec: check!, derive, schema_choices, conditional_required,
                           required_groups
using .....ParameterSpec: required_group, registered_names

@params "Lowers the yield stress around a point to seed localization (Correspondence Plastic)" struct FlawFunctionParams
    "Switches the flaw on"
    active::Bool = req("Active")
    "Shape of the flaw: a Gaussian dip of the yield stress"
    function_name::String = req("Function"; allowed = ["Pre-defined"])
    "Width of the Gaussian dip around the flaw location"
    flaw_size::Union{Nothing,Float64} = opt("Flaw Size"; default = nothing, min = 0,
                                            quantity = :length)
    "Relative reduction of the yield stress at the flaw location"
    flaw_magnitude::Union{Nothing,Float64} = opt("Flaw Magnitude"; default = nothing,
                                                 min = 0,
                                                 max = 1)
    "x coordinate of the flaw center"
    flaw_location_x::Union{Nothing,Float64} = opt("Flaw Location X"; default = nothing)
    "y coordinate of the flaw center"
    flaw_location_y::Union{Nothing,Float64} = opt("Flaw Location Y"; default = nothing)
    "z coordinate of the flaw center (3D); 0 if not given"
    flaw_location_z::Union{Nothing,Float64} = opt("Flaw Location Z"; default = nothing)
end

# an active flaw function needs its size, magnitude and location (Z is 0 if missing)
const _FLAW_KEYS = ["Flaw Size", "Flaw Magnitude", "Flaw Location X", "Flaw Location Y"]

function conditional_required(::Type{FlawFunctionParams})
    return [Dict("Active" => Any[true]) => _FLAW_KEYS]
end

function check!(p::FlawFunctionParams, path::String, ctx::ParseContext)
    p.active || return nothing
    value = Dict(fs.alias => getfield(p, fs.name)
                 for fs in parameter_spec(FlawFunctionParams))
    missing_keys = [alias for alias in _FLAW_KEYS if value[alias] === nothing]
    if !isempty(missing_keys)
        add_error!(ctx, path, "an active Flaw Function needs $(join(missing_keys, ", "))")
        return nothing
    end
    for alias in ("Flaw Size", "Flaw Magnitude")
        value[alias] > 0 || add_error!(ctx, join_path(path, alias), "must be positive")
    end
    return nothing
end

# every Symmetry value PeriLab distinguishes; it matches them case-insensitively by substring
const SYMMETRIES = [base * plane
                    for base in ("isotropic", "orthotropic", "transverse isotropic",
                        "anisotropic")
                    for plane in ("", " plane stress", " plane strain")]

const _ISOTROPIC_KEYS = [
    "Young's Modulus",
    "Poisson's Ratio",
    "Bulk Modulus",
    "Shear Modulus"
]

"""
    symmetry_keys(symmetry)

YAML keys of the stiffness-matrix constants `symmetry` requires; empty for an
isotropic material (two of the isotropic constants).
"""
function symmetry_keys(symmetry::AbstractString)
    s = lowercase(symmetry)
    occursin("anisotropic", s) && return ["C$i$j" for i in 1:6 for j in i:6]
    plane = occursin("plane stress", s) || occursin("plane strain", s)
    if occursin("transverse isotropic", s)
        keys = ["Young's Modulus X", "Young's Modulus Y", "Poisson's Ratio XY"]
        occursin("plane stress", s) || push!(keys, "Poisson's Ratio YZ")
        push!(keys, "Shear Modulus XY")
        plane || push!(keys, "Shear Modulus YZ")
        return keys
    end
    occursin("orthotropic", s) &&
        return ["Young's Modulus X", "Young's Modulus Y", "Young's Modulus Z",
            "Poisson's Ratio XY", "Poisson's Ratio YZ", "Poisson's Ratio XZ",
            "Shear Modulus XY", "Shear Modulus YZ", "Shear Modulus XZ"]
    return String[]
end

# `when` of an elastic constant: the Symmetry values that read it
function _read_by(key::String)
    return Dict("Symmetry" =>
                    key in _ISOTROPIC_KEYS ?
                    filter(s -> isempty(symmetry_keys(s)), SYMMETRIES) :
                    filter(s -> key in symmetry_keys(s), SYMMETRIES))
end

"""
    MaterialBaseParams

Keys every material model may use (read from the same YAML block as the model's
own keys): symmetry, elastic constants, and options shared by the material
framework. Which elastic constants are needed depends on the model and the
symmetry; they are completed at initialisation.
"""
@params "Material model of the blocks that use this entry: elastic constants, symmetry and options shared by all material models" struct MaterialBaseParams
    "Material symmetry and 2D assumption (plane stress or plane strain); selects which elastic constants are needed. Isotropic if not given"
    symmetry::Union{Nothing,String} = opt("Symmetry"; default = nothing)
    "[Young's modulus](https://en.wikipedia.org/wiki/Young%27s_modulus), isotropic elastic constant; give two of Young's modulus, Poisson's ratio, bulk modulus and shear modulus, the others are computed (bond-based models fix Poisson's ratio and need one of the others); a text mesh column (e.g. Bulk_Modulus) gives it per node; a data file gives it as a table over a node field (e.g. Crystallinity), evaluated per node at the start of every solver step and written to the output field Young's Modulus"
    youngs_modulus::Union{Nothing,Dependent} = opt("Young's Modulus"; default = nothing,
                                                   min = 0, quantity = :stress,
                                                   when = _read_by("Young's Modulus"))
    "[Poisson's ratio](https://en.wikipedia.org/wiki/Poisson%27s_ratio), isotropic elastic constant; give two of Young's modulus, Poisson's ratio, bulk modulus and shear modulus, the others are computed (bond-based models fix Poisson's ratio and need one of the others); a text mesh column (e.g. Bulk_Modulus) gives it per node"
    poissons_ratio::Union{Nothing,Float64} = opt("Poisson's Ratio"; default = nothing,
                                                 min = -1, max = 0.5,
                                                 when = _read_by("Poisson's Ratio"))
    "[Bulk modulus](https://en.wikipedia.org/wiki/Bulk_modulus), isotropic elastic constant; give two of Young's modulus, Poisson's ratio, bulk modulus and shear modulus, the others are computed (bond-based models fix Poisson's ratio and need one of the others); a text mesh column (e.g. Bulk_Modulus) gives it per node"
    bulk_modulus::Union{Nothing,Float64} = opt("Bulk Modulus"; default = nothing, min = 0,
                                               quantity = :stress,
                                               when = _read_by("Bulk Modulus"))
    "[Shear modulus](https://en.wikipedia.org/wiki/Shear_modulus), isotropic elastic constant; give two of Young's modulus, Poisson's ratio, bulk modulus and shear modulus, the others are computed (bond-based models fix Poisson's ratio and need one of the others); a text mesh column (e.g. Bulk_Modulus) gives it per node"
    shear_modulus::Union{Nothing,Float64} = opt("Shear Modulus"; default = nothing, min = 0,
                                                quantity = :stress,
                                                when = _read_by("Shear Modulus"))
    "Young's modulus along the material x axis; a number or a table over a node field"
    youngs_modulus_x::Union{Nothing,Dependent} = opt("Young's Modulus X"; default = nothing,
                                                     min = 0, quantity = :stress,
                                                     when = _read_by("Young's Modulus X"))
    "Young's modulus along the material y axis; a number or a table over a node field"
    youngs_modulus_y::Union{Nothing,Dependent} = opt("Young's Modulus Y"; default = nothing,
                                                     min = 0, quantity = :stress,
                                                     when = _read_by("Young's Modulus Y"))
    "Young's modulus along the material z axis; a number or a table over a node field"
    youngs_modulus_z::Union{Nothing,Dependent} = opt("Young's Modulus Z"; default = nothing,
                                                     min = 0, quantity = :stress,
                                                     when = _read_by("Young's Modulus Z"))
    "Poisson's ratio in the material xy plane; a number or a table over a node field"
    poissons_ratio_xy::Union{Nothing,Dependent} = opt("Poisson's Ratio XY";
                                                      default = nothing,
                                                      when = _read_by("Poisson's Ratio XY"))
    "Poisson's ratio in the material yz plane; a number or a table over a node field"
    poissons_ratio_yz::Union{Nothing,Dependent} = opt("Poisson's Ratio YZ";
                                                      default = nothing,
                                                      when = _read_by("Poisson's Ratio YZ"))
    "Poisson's ratio in the material xz plane; a number or a table over a node field"
    poissons_ratio_xz::Union{Nothing,Dependent} = opt("Poisson's Ratio XZ";
                                                      default = nothing,
                                                      when = _read_by("Poisson's Ratio XZ"))
    "Shear modulus in the material xy plane; a number or a table over a node field"
    shear_modulus_xy::Union{Nothing,Dependent} = opt("Shear Modulus XY"; default = nothing,
                                                     min = 0, quantity = :stress,
                                                     when = _read_by("Shear Modulus XY"))
    "Shear modulus in the material yz plane; a number or a table over a node field"
    shear_modulus_yz::Union{Nothing,Dependent} = opt("Shear Modulus YZ"; default = nothing,
                                                     min = 0, quantity = :stress,
                                                     when = _read_by("Shear Modulus YZ"))
    "Shear modulus in the material xz plane; a number or a table over a node field"
    shear_modulus_xz::Union{Nothing,Dependent} = opt("Shear Modulus XZ"; default = nothing,
                                                     min = 0, quantity = :stress,
                                                     when = _read_by("Shear Modulus XZ"))
    "Entry 11 of the stiffness matrix in Voigt notation"
    c11::Union{Nothing,Float64} = opt("C11"; default = nothing, quantity = :stress,
                                      when = _read_by("C11"))
    "Entry 12 of the stiffness matrix in Voigt notation"
    c12::Union{Nothing,Float64} = opt("C12"; default = nothing, quantity = :stress,
                                      when = _read_by("C12"))
    "Entry 13 of the stiffness matrix in Voigt notation"
    c13::Union{Nothing,Float64} = opt("C13"; default = nothing, quantity = :stress,
                                      when = _read_by("C13"))
    "Entry 14 of the stiffness matrix in Voigt notation"
    c14::Union{Nothing,Float64} = opt("C14"; default = nothing, quantity = :stress,
                                      when = _read_by("C14"))
    "Entry 15 of the stiffness matrix in Voigt notation"
    c15::Union{Nothing,Float64} = opt("C15"; default = nothing, quantity = :stress,
                                      when = _read_by("C15"))
    "Entry 16 of the stiffness matrix in Voigt notation"
    c16::Union{Nothing,Float64} = opt("C16"; default = nothing, quantity = :stress,
                                      when = _read_by("C16"))
    "Entry 22 of the stiffness matrix in Voigt notation"
    c22::Union{Nothing,Float64} = opt("C22"; default = nothing, quantity = :stress,
                                      when = _read_by("C22"))
    "Entry 23 of the stiffness matrix in Voigt notation"
    c23::Union{Nothing,Float64} = opt("C23"; default = nothing, quantity = :stress,
                                      when = _read_by("C23"))
    "Entry 24 of the stiffness matrix in Voigt notation"
    c24::Union{Nothing,Float64} = opt("C24"; default = nothing, quantity = :stress,
                                      when = _read_by("C24"))
    "Entry 25 of the stiffness matrix in Voigt notation"
    c25::Union{Nothing,Float64} = opt("C25"; default = nothing, quantity = :stress,
                                      when = _read_by("C25"))
    "Entry 26 of the stiffness matrix in Voigt notation"
    c26::Union{Nothing,Float64} = opt("C26"; default = nothing, quantity = :stress,
                                      when = _read_by("C26"))
    "Entry 33 of the stiffness matrix in Voigt notation"
    c33::Union{Nothing,Float64} = opt("C33"; default = nothing, quantity = :stress,
                                      when = _read_by("C33"))
    "Entry 34 of the stiffness matrix in Voigt notation"
    c34::Union{Nothing,Float64} = opt("C34"; default = nothing, quantity = :stress,
                                      when = _read_by("C34"))
    "Entry 35 of the stiffness matrix in Voigt notation"
    c35::Union{Nothing,Float64} = opt("C35"; default = nothing, quantity = :stress,
                                      when = _read_by("C35"))
    "Entry 36 of the stiffness matrix in Voigt notation"
    c36::Union{Nothing,Float64} = opt("C36"; default = nothing, quantity = :stress,
                                      when = _read_by("C36"))
    "Entry 44 of the stiffness matrix in Voigt notation"
    c44::Union{Nothing,Float64} = opt("C44"; default = nothing, quantity = :stress,
                                      when = _read_by("C44"))
    "Entry 45 of the stiffness matrix in Voigt notation"
    c45::Union{Nothing,Float64} = opt("C45"; default = nothing, quantity = :stress,
                                      when = _read_by("C45"))
    "Entry 46 of the stiffness matrix in Voigt notation"
    c46::Union{Nothing,Float64} = opt("C46"; default = nothing, quantity = :stress,
                                      when = _read_by("C46"))
    "Entry 55 of the stiffness matrix in Voigt notation"
    c55::Union{Nothing,Float64} = opt("C55"; default = nothing, quantity = :stress,
                                      when = _read_by("C55"))
    "Entry 56 of the stiffness matrix in Voigt notation"
    c56::Union{Nothing,Float64} = opt("C56"; default = nothing, quantity = :stress,
                                      when = _read_by("C56"))
    "Entry 66 of the stiffness matrix in Voigt notation"
    c66::Union{Nothing,Float64} = opt("C66"; default = nothing, quantity = :stress,
                                      when = _read_by("C66"))
    "Column of the state variables that scales the isotropic elastic constants node by node, e.g. for a degradation computed in a UMAT"
    state_factor_id::Union{Nothing,Int64} = opt("State Factor ID"; default = nothing,
                                                min = 1)
    "Polynomial order of the bond-associated correspondence formulation"
    accuracy_order::Union{Nothing,Int64} = opt("Accuracy Order"; default = nothing, min = 1)
    "Stabilization against zero-energy modes of correspondence materials, e.g. \"Global\""
    zero_energy_control::Union{Nothing,String} = opt("Zero Energy Control";
                                                     default = nothing)
    "Correspondence materials: nodes whose damage index (broken bond volume fraction) is at least this value get an inverse shape tensor of zero, so they carry no correspondence and zero energy forces and move as detached fragments; 1 switches it off. For strongly anisotropic bond criteria that break whole bond directions, where the few remaining bonds no longer determine the deformation gradient. Keep it off for additive manufacturing: inactive neighbors count as broken bonds, so freshly activated nodes would be detached at once"
    detach_damage::Float64 = opt("Detach Damage"; default = 1.0, min = 0, max = 1)
    "Uses the bond-associated correspondence formulation, which evaluates the deformation gradient per bond instead of per node"
    bond_associated::Bool = opt("Bond Associated"; default = false)
    "Number of partitions of the horizon of the horizon-partition correspondence formulation (HPPD, licensed feature 'correspondence'): one deformation gradient per partition instead of per node, no zero energy control needed; 2D: sectors of equal angle, 3D: 1 or 8 (octants)"
    horizon_partitions::Union{Nothing,Int64} = opt("Horizon Partitions"; default = nothing,
                                                   min = 1, max = 8)
    "Uses the small-strain tensor instead of the Green-Lagrange strain in correspondence materials"
    linear_strain::Bool = opt("Linear Strain"; default = false)
    flaw_function::Union{Nothing,FlawFunctionParams} = opt("Flaw Function";
                                                           default = nothing)
end

# stiffness-matrix materials must define all their constants
function check!(p::MaterialBaseParams, path::String, ctx::ParseContext)
    p.detach_damage > 0 ||
        add_error!(ctx, join_path(path, "Detach Damage"), "must be greater than 0")
    p.horizon_partitions !== nothing && p.bond_associated &&
        add_error!(ctx, join_path(path, "Horizon Partitions"),
                   "cannot be combined with \"Bond Associated\"")
    p.symmetry === nothing && return nothing
    field = Dict(fs.alias => fs.name for fs in parameter_spec(MaterialBaseParams))
    missing_keys = [key
                    for key in symmetry_keys(p.symmetry)
                    if getfield(p, field[key]) === nothing]
    isempty(missing_keys) ||
        add_error!(ctx, join_path(path, "Symmetry"),
                   "\"$(p.symmetry)\" requires $(join(missing_keys, ", "))")
    return nothing
end

# Symmetry is matched by substring; stored lowercase so no consumer has to care about case
function derive(p::MaterialBaseParams)
    p.symmetry === nothing && return p
    return MaterialBaseParams((f === :symmetry ? lowercase(p.symmetry) : getfield(p, f)
                               for f in fieldnames(MaterialBaseParams))...)
end

schema_choices(::Type{<:MaterialBaseParams}) = Dict("Symmetry" => SYMMETRIES)

function conditional_required(::Type{<:MaterialBaseParams})
    cases = Pair{Dict{String,Vector{Any}},Vector{String}}[]
    for keys in unique(symmetry_keys.(SYMMETRIES))
        isempty(keys) && continue
        values = Any[s for s in SYMMETRIES if symmetry_keys(s) == keys]
        push!(cases, Dict("Symmetry" => values) => keys)
    end
    return cases
end

"Bond-based models (not Unified Bond-based) fix Poisson's ratio."
function is_bond_based(name::AbstractString)
    occursin("Bond-based", name) &&
        !occursin("Unified Bond-based", name)
end

# isotropic materials (Symmetry isotropic or not given) of a single registered model
# need two elastic constants, bond-based ones one besides Poisson's ratio; composite
# model names match neither and are checked by elastic_moduli
function required_groups(::Type{<:MaterialBaseParams})
    isotropic = Any[nothing; _read_by("Young's Modulus")["Symmetry"]]
    names = registered_names(:material)
    when(models) = Dict{String,Vector{Any}}("Symmetry" => isotropic,
                                            "Material Model" => Any[models...])
    return [
        required_group(_ISOTROPIC_KEYS; min = 2,
                       when = when(filter(!is_bond_based, names)),
                       note = "isotropic, not bond-based", from_mesh = true),
        required_group(filter(!=("Poisson's Ratio"), _ISOTROPIC_KEYS);
                       when = when(filter(is_bond_based, names)),
                       note = "isotropic, bond-based", from_mesh = true)]
end

# registration runs at load time, never during precompilation
__init__() = register_base!(:material, MaterialBaseParams)

# the correspondence models register as materials too; they live in Correspondence
const CORRESPONDENCE_DIR = joinpath(@__DIR__, "Material_Models", "Correspondence")
const CORRESPONDENCE_TEMPLATE = joinpath(@__DIR__, "Material_Models", "Material_template",
                                         "correspondence_template.jl")
for file in find_registered_modules(@__DIR__, "register_material";
                                    exclude = [CORRESPONDENCE_DIR, CORRESPONDENCE_TEMPLATE])
    include(file)
end
include("Material_Models/Correspondence/Correspondence.jl")

using ...Material_Basis:
                         distribute_forces!,
                         contact_forces!,
                         bond_based_constant,
                         youngs_modulus_along,
                         hooke_matrix,
                         init_local_damping_due_to_damage,
                         local_damping_due_to_damage
using LinearAlgebra: dot, eigmax, Symmetric, norm
using StaticArrays
"""
    ElasticModuli

Completed isotropic elastic constants of a block. Each entry is a `Float64`, or
a node field (`Vector{Float64}`) when moduli are given per node (mesh columns
`Bulk_Modulus`, …) or scaled by a state variable. Read one with `modulus(x, iID)`.
"""
struct ElasticModuli{K,E,G,N}
    bulk_modulus::K
    youngs_modulus::E
    shear_modulus::G
    poissons_ratio::N
end

@inline modulus(x::Real, ::Int64) = x
@inline modulus(x::AbstractVector, iID::Int64) = x[iID]

"""
    BlockMaterial

Typed material of one block: the shared base parameters, the model struct (or
`Composite`), the symmetry used by the force models (`"plane strain"`,
`"plane stress"` or `"3D"`), and the completed elastic moduli (`nothing` for
materials defined by a stiffness matrix).
"""
# mutable only for heap identity (never mutated): passing it through dynamic calls
# then shares the object instead of copying the struct
mutable struct BlockMaterial{B,M,E}
    base::B
    model::M
    symmetry::String          # used by the force models: "plane strain", "plane stress" or "3D"
    hooke_symmetry::String    # used by the Hooke matrix (see hooke_symmetry)
    moduli::E
    tables::Vector{Table1D}   # dependent tables of base and model, re-bound every step
    extras::Dict{String,Any}  # values of indexed keys, e.g. Property_1
    correspondence::Bool      # the model parts are correspondence models
    table_keys::Vector{Tuple{String,Table1D}} # parameters given as tables (output fields)
end

"""
    material_symmetry(symmetry, dof)

The symmetry the force models use. Plane strain / plane stress are ignored in 3D;
every other symmetry gives `"3D"`.
"""
function material_symmetry(symmetry::Union{Nothing,String}, dof::Int64)
    symmetry === nothing && return "3D"
    s = symmetry
    if dof == 3
        s = replace(replace(s, r"plane strain$" => ""), r"plane stress$" => "")
    end
    s = lowercase(s)
    occursin("plane strain", s) && return "plane strain"
    occursin("plane stress", s) && return "plane stress"
    return "3D"
end

"""
    hooke_symmetry(symmetry, dof)

The symmetry string the Hooke matrix uses: as given, with a trailing plane strain /
plane stress removed in 3D, `"isotropic"` if missing.
"""
function hooke_symmetry(symmetry::Union{Nothing,String}, dof::Int64)
    symmetry === nothing && return "isotropic"
    dof == 3 || return symmetry
    return replace(replace(symmetry, r"plane strain$" => ""), r"plane stress$" => "")
end

const _MODULI = (("Bulk Modulus", :bulk_modulus), ("Young's Modulus", :youngs_modulus),
                 ("Shear Modulus", :shear_modulus), ("Poisson's Ratio", :poissons_ratio))

_modulus_field(key::String) = replace(key, " " => "_")

# value of one modulus: the node field if it exists, a new node field if any
# modulus is per node, otherwise the given constant (0.0 if not given)
function _modulus_value(given, field_allocated::Bool, any_field_allocated::Bool,
                        key::String)
    field_allocated && return Data_Manager.get_field(_modulus_field(key))
    if any_field_allocated
        return given === nothing ?
               Data_Manager.create_constant_node_scalar_field(_modulus_field(key),
                                                              Float64) :
               Data_Manager.create_constant_node_scalar_field(_modulus_field(key), Float64;
                                                              default_value = given)
    end
    return given === nothing ? 0.0 : given
end

"""
    elastic_moduli(base, bond_based, dof)

Completes the isotropic elastic constants from any two of bulk modulus, Young's
modulus, shear modulus and Poisson's ratio (bond-based models: Poisson's ratio
is fixed). Moduli given per node (fields `Bulk_Modulus`, …) or a `State Factor
ID` make the result per node, and the node fields are updated with the unscaled
moduli (the state factor only scales the result). A Young's modulus table gives
per node vectors of the block (see `youngs_modulus_from_table!`). Returns `nothing`
for anisotropic, orthotropic and transverse isotropic materials (stiffness
matrix; completeness is checked when the input is read).
"""
function elastic_moduli(base::MaterialBaseParams, bond_based::Bool, dof::Int64)
    state_factor_defined = base.state_factor_id !== nothing
    table = base.youngs_modulus isa Table1D ? base.youngs_modulus : nothing
    # a Young's modulus table gives the block its own node vectors, computed from the
    # table and the given constants; the shared modulus fields (mesh columns, other
    # blocks, previous steps) are not read
    allocated = Dict(key => table === nothing &&
                            Data_Manager.has_key(_modulus_field(key))
                     for (key, _) in _MODULI)
    any_field_allocated = any(values(allocated)) || state_factor_defined
    given = Dict(key => _constant(getfield(base, name)) for (key, name) in _MODULI)
    has = Dict(key => given[key] !== nothing || allocated[key] for (key, _) in _MODULI)
    table === nothing || (has["Young's Modulus"] = true)

    K = _modulus_value(given["Bulk Modulus"], allocated["Bulk Modulus"],
                       any_field_allocated, "Bulk Modulus")
    E = _modulus_value(given["Young's Modulus"], allocated["Young's Modulus"],
                       any_field_allocated, "Young's Modulus")
    G = _modulus_value(given["Shear Modulus"], allocated["Shear Modulus"],
                       any_field_allocated, "Shear Modulus")
    nu = _modulus_value(given["Poisson's Ratio"], allocated["Poisson's Ratio"],
                        any_field_allocated, "Poisson's Ratio")
    if table !== nothing
        E isa AbstractVector ||
            (E = zeros(Data_Manager.get_nnodes() + Data_Manager.get_num_responder()))
        youngs_modulus_from_table!(E, table)
    end
    bulk, youngs, shear, poissons = has["Bulk Modulus"], has["Young's Modulus"],
                                    has["Shear Modulus"], has["Poisson's Ratio"]

    if bond_based
        nu_fixed = dof == 2 ? 1 / 3 : 1 / 4
        if nu != 0.0 && nu != nu_fixed
            @warn "Chosen Bond-based model only supports a fixed Poisson's ratio of " *
                  string(nu_fixed)
        end
        nu = nu_fixed
        poissons = true
    end
    if base.symmetry !== nothing
        if occursin("anisotropic", base.symmetry) ||
           occursin("transverse isotropic", base.symmetry) ||
           occursin("orthotropic", base.symmetry)
            return nothing
        end
    else
        @warn "Material symmetry is not defined, assuming isotropic material"
    end

    if bulk + youngs + shear + poissons < 2
        @abort "Minimum of two parameters are needed for isotropic material"
    elseif bulk + youngs + shear + poissons > 2
        @warn "Only two parameters are needed for isotropic material, ignoring additional parameters"
    end

    if bulk && poissons
        E = 3 .* K .* (1 .- 2 .* nu)
        G = 3 .* K .* (1 .- 2 .* nu) ./ (2 .+ 2 .* nu)
    end
    if shear && poissons
        E = 2 .* G .* (1 .+ nu)
        K = 2 .* G .* (1 .+ nu) ./ (3 .- 6 .* nu)
    end
    if bulk && shear
        E = 9 .* K .* G ./ (3 .* K .+ G)
        nu = (3 .* K .- 2 .* G) ./ (6 .* K .+ 2 .* G)
    end
    if youngs && shear
        K = E .* G ./ (9 .* G .- 3 .* E)
        nu = E ./ (2 .* G) .- 1
    end
    if youngs && bulk
        G = 3 .* K .* E ./ (9 .* K .- E)
        nu = (3 .* K .- E) ./ (6 .* K)
    end
    if youngs && poissons
        K = E ./ (3 .- 6 .* nu)
        G = E ./ (2 .+ 2 .* nu)
    end

    if any_field_allocated
        Data_Manager.get_field("Bulk_Modulus") .= K
        Data_Manager.get_field("Young's_Modulus") .= E
        Data_Manager.get_field("Shear_Modulus") .= G
        Data_Manager.get_field("Poisson's_Ratio") .= nu
    end
    # the fields keep the unscaled moduli: init runs in every solver step and reads them
    # back, scaling them in place would apply the factor again
    if state_factor_defined && Data_Manager.has_key("State Variables")
        state_factor = Data_Manager.get_field("State Variables")[:, base.state_factor_id]
        K = K .* state_factor
        E = E .* state_factor
        G = G .* state_factor
    end
    return ElasticModuli(K, E, G, nu)
end

_constant(::Nothing) = nothing
_constant(x::Real) = x
_constant(c::Constant) = c.value
_constant(::Table1D) = nothing

"""
    youngs_modulus_from_table!(E, table)

Fills the node field `E` from the Young's modulus `table` over a node field (e.g.
`Crystallinity`), clamped to the table range. Nodes without a defined value (field
missing, inactive node, NaN) get the value at 0, with one warning.
"""
function youngs_modulus_from_table!(E::AbstractVector{Float64}, table::Table1D)
    name = table.field_name
    field = Data_Manager._dependent_field(name)
    if field === nothing
        @warn "Young's Modulus from $(table.source): field \"$name\" does not exist (yet), using the value at $name = 0 for all nodes."
        x = zeros(length(E))
    else
        x = Vector{Float64}(field)
        undefined = isnan.(x)
        Data_Manager.has_key("Active") &&
            (undefined .|= .!Data_Manager.get_field("Active"))
        if any(undefined)
            x[undefined] .= 0.0
            @warn "Young's Modulus from $(table.source): $(count(undefined)) nodes are inactive or have no $name, using the value at $name = 0."
        end
    end
    bind_table!(table, x)
    for iID in eachindex(E)
        E[iID] = value(table, iID)
    end
    return E
end

"""
    refresh_youngs_modulus!(material, nodes, hooke, dof)

Re-evaluates a Young's modulus table of `material` (e.g. over `Temperature`) for `nodes`,
updates the block's moduli (bulk and shear modulus from the new E and Poisson's ratio) and
refills their Hooke matrices `hooke` (field `Material Gradient`). For solvers that keep
the moduli between steps (Linear Static Matrix Based); `elastic_moduli` evaluates the
table only once per solver step. Returns `false` if the modulus is no table. Aborts on
E ≤ 0 (the stiffness matrix would be singular). A State Factor is not applied.
"""
function refresh_youngs_modulus!(material, nodes::AbstractVector{Int64},
                                 hooke::AbstractArray{Float64,3}, dof::Int64)
    table = material.base.youngs_modulus
    table isa Table1D || return false
    moduli = material.moduli
    field = Data_Manager._dependent_field(table.field_name)
    field === nothing &&
        @abort "Young's Modulus from $(table.source): field \"$(table.field_name)\" does not exist."
    bind_table!(table, field)
    E, K, G, nu = moduli.youngs_modulus, moduli.bulk_modulus, moduli.shear_modulus,
                  moduli.poissons_ratio
    for i in nodes
        E[i] = value(table, i)
        E[i] > 0 ||
            @abort "Young's Modulus from $(table.source) gives E = $(E[i]) ≤ 0 at node $i ($(table.field_name) = $(field[i])); the table needs a positive floor."
        nu_i = nu isa AbstractVector ? nu[i] : nu
        K[i] = E[i] / (3 - 6 * nu_i)
        G[i] = E[i] / (2 + 2 * nu_i)
        @views hooke[i, :, :] = hooke_matrix(material, dof, i)
    end
    return true
end

"""
    block_material(wb, dof)

The `BlockMaterial` of a parsed material block (bond-based models fix Poisson's
ratio).
"""
function block_material(wb::WithBase, dof::Int64)
    model_name = wb.name
    bond_based = is_bond_based(model_name)
    correspondence = correspondence_model(wb.model, model_name)
    moduli = elastic_moduli(wb.base, bond_based, dof)
    if moduli === nothing && !correspondence &&
       !all(uses_stiffness_matrix, model_parts(wb.model))
        @abort "Material Model \"$model_name\": Symmetry \"$(wb.base.symmetry)\" defines a stiffness matrix, which this material model does not support."
    end
    return BlockMaterial(wb.base, wb.model, material_symmetry(wb.base.symmetry, dof),
                         hooke_symmetry(wb.base.symmetry, dof), moduli,
                         # a Young's modulus table is evaluated once per step by
                         # elastic_moduli, the force models see the node field
                         filter(t -> t !== wb.base.youngs_modulus,
                                vcat(dependent_tables(wb.base),
                                     dependent_tables(wb.model))),
                         wb.extras,
                         correspondence, table_parameters(wb))
end

"""
    uses_stiffness_matrix(part)

`true` if the module of the model evaluates orthotropic or anisotropic constants itself; it
then defines `uses_stiffness_matrix() = true` (see `material_template.jl`).
"""
function uses_stiffness_matrix(part)
    mod = model_module(part)
    return isdefined(mod, :uses_stiffness_matrix) &&
           Base.invokelatest(mod.uses_stiffness_matrix)
end

"""
    static_start!(block_nodes, free_dof, tolerance)

Start values of a static step: a material module may define
`static_start!(nodes, part, material, block, free_dof, tolerance)`, which writes the
displacements of the free dof with force densities below `tolerance` into
`Displacements` NP1. Returns whether one did.
"""
function static_start!(block_nodes, free_dof::Vector{Int64}, tolerance::Float64)
    found = false
    for (block, nodes) in pairs(block_nodes)
        material = Data_Manager.get_block_models(block).material
        material === nothing && continue
        for part in model_parts(material.model)
            mod = model_module(part)
            isdefined(mod, :static_start!) || continue
            Base.@invokelatest mod.static_start!(nodes, part, material, block, free_dof,
                                                 tolerance)
            found = true
        end
    end
    return found
end

"A model struct defined in the Correspondence module (a correspondence formulation)."
is_correspondence(part) = parentmodule(model_module(part)) === Correspondence

############################################################################################
# licensed material models

global licensed = Any[]

"""
    load_licensed_models()

Includes the licensed material models (license type `MaterialModel`) once; they register
themselves with `register_material`. They provide the interface of
`Material_template/material_template.jl`.
"""
function load_licensed_models()
    isempty(licensed) || return licensed
    global licensed = licensed_modules(@__MODULE__, "MaterialModel")
    return licensed
end

"""
    load_licensed_models(raw_deck)

Loads the licensed material models only if the raw input deck names a material model that
is not registered, so that other runs never contact the license server.
"""
function load_licensed_models(raw_deck::AbstractDict)
    models = get(get(raw_deck, "PeriLab", Dict()), "Models", nothing)
    models isa AbstractDict || return Any[]
    materials = get(models, "Material Models", nothing)
    materials isa AbstractDict || return Any[]
    known = registered_names(:material)
    for material in values(materials)
        name = material isa AbstractDict ? get(material, "Material Model", nothing) :
               nothing
        name isa AbstractString || continue
        all(in(known), strip.(split(name, "+"))) || return load_licensed_models()
    end
    return Any[]
end

# not a deck (empty file, a list): the input validation reports it
load_licensed_models(raw_deck) = Any[]

"""
    correspondence_model(model, name)

`true` if the parts of `model` are correspondence models. Correspondence and other
material models cannot be combined with `+`.
"""
function correspondence_model(model, name::AbstractString)
    parts = model_parts(model)
    correspondence = any(is_correspondence, parts)
    if correspondence && !all(is_correspondence, parts)
        @abort "Material Model \"$name\": correspondence models cannot be combined with other material models."
    end
    return correspondence
end

"""
    critical_bulk_modulus(material)

Bulk modulus used for the critical time step: the isotropic bulk modulus; for
materials defined by a stiffness matrix the largest eigenvalue of the Hooke matrix
divided by the dimension (the bulk modulus of an isotropic material in 3D, its 2D
bulk modulus in plane stress / plane strain), so the stiffest direction sets the
time step.
"""
function critical_bulk_modulus(material::BlockMaterial)
    material.moduli === nothing || return material.moduli.bulk_modulus
    dof = Data_Manager.get_dof()
    return eigmax(Symmetric(Matrix(hooke_matrix(material, dof)))) / dof
end

export init_model
export compute_model
export distribute_force_densities
export init_fields
export fields_for_local_synchronization
export compute_local_damping
export init_local_damping

function compute_local_damping(nodes, params, dt)
    return local_damping_due_to_damage(nodes, params, dt)
end
function init_local_damping(nodes, symmetry::String, local_damping)
    return init_local_damping_due_to_damage(nodes, symmetry, local_damping)
end

"""
    init_fields()

Initialize material model fields
"""
function init_fields()
    dof = Data_Manager.get_dof()
    Data_Manager.create_node_vector_field("Forces", Float64, dof) #-> only if it is an output
    # tbd later in the compute class
    Data_Manager.create_constant_node_vector_field("External Forces", Float64, dof)
    Data_Manager.create_node_vector_field("Force Densities", Float64, dof)
    Data_Manager.create_constant_node_vector_field("External Force Densities", Float64, dof)
    Data_Manager.create_node_vector_field("Acceleration", Float64, dof)
    Data_Manager.create_node_vector_field("Velocity", Float64, dof)
    Data_Manager.create_constant_bond_vector_state("Bond Forces", Float64, dof)
    Data_Manager.create_constant_bond_scalar_state("Temporary Bond Field", Float64)
    Data_Manager.create_node_vector_field("Displacements", Float64, dof)
    Data_Manager.create_deformed_bond_states(dof)
    # Data_Manager.set_synch("Bond Forces", false, true)
    Data_Manager.set_synch("Force Densities", true, false)
    Data_Manager.set_synch("Velocity", false, true)
    Data_Manager.set_synch("Displacements", false, true)
    Data_Manager.set_synch("Acceleration", false, true)
    Data_Manager.set_synch("Deformed Coordinates", false, true)
end

"""
    init_model(nodes::Union{SubArray,Vector{Int64}, block::Int64)

Initializes the material model.

# Arguments
- `nodes::AbstractVector{Int64}`: The nodes.
- `block::Int64`: Block.
"""
function init_model(nodes::AbstractVector{Int64}, block::Int64)
    material = Data_Manager.get_block_models(block).material
    if material === nothing
        @abort "Block " * string(block) * " has no material model defined."
        return
    end

    bind_material!(material)
    write_table_output_fields!(nodes, material)
    init_contact_stiffness(nodes, material)
    if !material.correspondence && material.base.zero_energy_control !== nothing
        @warn "Block $block: Zero Energy Control is applied only by correspondence materials and is ignored for this material."
    end
    if !material.correspondence && any(!=(1.0), Data_Manager.get_horizon_mesh_scaling())
        @warn "Block $block: Horizon Mesh Scaling gives an elliptic neighborhood, but non-correspondence materials are calibrated for a spherical one. The material becomes anisotropic (stiffer along the long axis, much softer across it). Use a correspondence material with Zero Energy Control."
    end
    if material.correspondence
        return Correspondence.init_model(nodes, material, block)
    end

    for part in model_parts(material.model)
        model_module(part).init_model(nodes, part, material, block)
    end
end

"""
    table_parameters(wb)

`(key, table)` of every material parameter of `wb` (base and model parts) given as a
table over a node field, e.g. `("Young's Modulus", table over Crystallinity)`.
"""
function table_parameters(wb)
    return Tuple{String,Table1D}[(fs.alias, getfield(part, fs.name))
                                 for x in (wb.base, wb.model)
                                 for part in model_parts(x) if part !== nothing
                                 for fs in parameter_spec(typeof(part))
                                 if getfield(part, fs.name) isa Table1D]
end

"""
    init_table_output_fields(materials)

Creates an output field (named by the key) for every material parameter given as a table,
at the first solver step, also for materials used only in later steps: the output files
are set up with the fields that exist then.
"""
function init_table_output_fields(materials)
    for wb in values(materials), (key, _) in table_parameters(wb)
        Data_Manager.create_constant_node_scalar_field(key, Float64)
    end
end

"""
    write_table_output_fields!(nodes, material)

Writes the per-node values of the block's table parameters to their output fields; the
Young's modulus as evaluated for the solver step (`elastic_moduli`), the others at the
current field values. The tables must be bound (`bind_material!`).
"""
function write_table_output_fields!(nodes::AbstractVector{Int64}, material::BlockMaterial)
    for (key, table) in material.table_keys
        Data_Manager.has_key(key) ||
            Data_Manager.create_constant_node_scalar_field(key, Float64)
        out = Data_Manager.get_field(key)
        if table === material.base.youngs_modulus
            out[nodes] .= material.moduli.youngs_modulus[nodes]
        else
            for iID in nodes
                out[iID] = value(table, iID)
            end
        end
    end
end

"""
    init_contact_stiffness(nodes::AbstractVector{Int64}, material)

Stiffness of the contact bonds of a bond filter with `Allow Contact` (see
`contact_forces!`): the bond-based elastic micromodulus of the block with the Young's
modulus along the filter normal, times the `Contact Stiffness Factor` (the length of
"Bond Norm"). Halved like the bond-based force, because both bond directions act.
"""
function init_contact_stiffness(nodes::AbstractVector{Int64}, material)
    nlist_filtered_ids = Data_Manager.get_filtered_nlist()
    isnothing(nlist_filtered_ids) && return
    stiffness = Data_Manager.create_field!("Contact Stiffness",
                                           [zeros(length(bonds))
                                            for bonds in nlist_filtered_ids],
                                           "Contact Stiffness")
    bond_norm = Data_Manager.get_field("Bond Norm")
    horizon = Data_Manager.get_field("Horizon")
    dof = Data_Manager.get_dof()
    for iID in nodes
        constant = bond_based_constant(material.symmetry, horizon[iID])
        for (k, jID) in enumerate(nlist_filtered_ids[iID])
            factor = norm(bond_norm[iID][jID])
            stiffness[iID][k] = 0.5 * constant * factor *
                                youngs_modulus_along(material, bond_norm[iID][jID] / factor,
                                                     dof, iID)
        end
    end
end

"""
    fields_for_local_synchronization(model, block)

Defines all synchronization fields for local synchronization

# Arguments
- `model::String`: Model class.
- `block::Int64`: block id
"""
function fields_for_local_synchronization(model, block)
    material = Data_Manager.get_block_models(block).material
    if material.correspondence
        return Correspondence.fields_for_local_synchronization(model, material)
    end

    for part in model_parts(material.model)
        model_module(part).fields_for_local_synchronization(model)
    end
end

"""
    compute_model(nodes::AbstractVector{Int64}, material, block::Int64, time::Float64, dt::Float64)

Computes the material models

# Arguments
- `nodes::AbstractVector{Int64}`: The nodes
- `material::BlockMaterial`: The typed block material
- `block::Int64`: The block
- `time::Float64`: The current time
- `dt::Float64`: The time step
"""
function compute_model(nodes::AbstractVector{Int64},
                       material,
                       block::Int64,
                       time::Float64,
                       dt::Float64)
    isempty(material.table_keys) ||
        write_table_output_fields!(nodes, bind_material!(material))
    @timeit_debug "all" begin
        if material.correspondence
            @timeit_debug "corresponcence" begin
                Correspondence.compute_model(nodes, bind_material!(material), block, time,
                                             dt)
                return
            end
        end
        @timeit_debug "material" compute_block_material(nodes, material, block, time, dt)
    end
end

"""
    bind_material!(material)

Binds the dependent tables of a block material to the current node fields. Call
it before every evaluation, because the N/NP1 field arrays are swapped every step.
"""
function bind_material!(material::BlockMaterial)
    Data_Manager.bind_dependent_tables!(material.tables)
    return material
end

# function barrier: `material` has a concrete type here
function compute_block_material(nodes::AbstractVector{Int64}, material::BlockMaterial,
                                block::Int64, time::Float64, dt::Float64)
    bind_material!(material)
    # the parts of a composite have different types: a loop would box them
    each_call(compute_part!, model_parts(material.model), nodes, material, block, time, dt)
    return nothing
end

function compute_part!(part, nodes::AbstractVector{Int64}, material::BlockMaterial,
                       block::Int64, time::Float64, dt::Float64)
    model_function(part, Val(:compute_model))(nodes, part, material, block, time, dt)
    return nothing
end

"""
    check_material_symmetry(material, dof)

2D needs plane strain or plane stress in `Symmetry`; in 3D these are ignored
(with a warning). A missing Symmetry is not checked here (isotropic).
"""
function check_material_symmetry(material::BlockMaterial, dof::Int64)
    symmetry = material.base.symmetry
    symmetry === nothing && return nothing
    if dof == 2 && !occursin("plane strain", symmetry) &&
       !occursin("plane stress", symmetry)
        @abort "Model definition is missing; plane stress or plane strain has to be defined for 2D"
        return
    end
    if dof == 3 && occursin("plane strain", symmetry)
        @warn "Plane strain symmetry is not supported for 3D, going to ignore it"
    end
    if dof == 3 && occursin("plane stress", symmetry)
        @warn "Plane stress symmetry is not supported for 3D, going to ignore it"
    end
    return nothing
end

"""
    distribute_force_densities(nodes::AbstractVector{Int64})

Distribute the force densities.

# Arguments
- `nodes::AbstractVector{Int64}`: The nodes.
"""
function distribute_force_densities(nodes::AbstractVector{Int64})
    @timeit "load data" begin
        nlist::BondScalarState{Int64} = Data_Manager.get_nlist()
        nlist_filtered_ids = Data_Manager.get_filtered_nlist()
        bond_force::BondVectorField{Float64} = Data_Manager.get_field("Bond Forces")
        force_densities::NodeVectorField{Float64} = Data_Manager.get_field("Force Densities",
                                                                           "NP1")
        volume::NodeScalarField{Float64} = Data_Manager.get_field("Volume")
        bond_damage::BondScalarState{Float64} = Data_Manager.get_bond_damage("NP1")
    end
    @timeit "local dist" distribute_forces!(force_densities, nodes, nlist,
                                            bond_force, volume, bond_damage)
    isnothing(nlist_filtered_ids) && return
    @timeit "contact bonds" contact_bonds!(force_densities, nodes, nlist,
                                           nlist_filtered_ids::NestedNeighborhoodList,
                                           volume)
end

# function barrier: the fields are typed and the dof is a compile time constant, so the
# kernel is called statically (the closure captures only the typed arguments)
function contact_bonds!(force_densities::NodeVectorField{Float64},
                        nodes::AbstractVector{Int64}, nlist::BondScalarState{Int64},
                        filtered_ids::NestedNeighborhoodList,
                        volume::NodeScalarField{Float64})
    with_dof(D -> contact_bonds!(force_densities, nodes, nlist, filtered_ids, volume, D))
end
function contact_bonds!(force_densities::NodeVectorField{Float64},
                        nodes::AbstractVector{Int64}, nlist::BondScalarState{Int64},
                        filtered_ids::NestedNeighborhoodList,
                        volume::NodeScalarField{Float64}, ::Val{D}) where {D}
    contact_forces!(force_densities, nodes, nlist, filtered_ids, volume,
                    Data_Manager.get_field("Bond Geometry")::BondVectorState{Float64,D},
                    Data_Manager.get_field("Deformed Bond Geometry",
                                           "NP1")::BondVectorState{Float64,D},
                    Data_Manager.get_field("Bond Length")::BondScalarState{Float64},
                    Data_Manager.get_field("Bond Norm")::BondVectorState{Float64,D},
                    Data_Manager.get_field("Contact Stiffness")::Vector{Vector{Float64}})
    return nothing
end

function compute_correspondence_bond_forces(nodes::AbstractVector{Int64}, material,
                                            block::Int64, time::Float64, dt::Float64)
    Correspondence.compute_correspondence_model(nodes, bind_material!(material), block,
                                                time, dt)
end

end
