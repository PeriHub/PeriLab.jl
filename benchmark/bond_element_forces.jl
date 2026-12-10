# SPDX-FileCopyrightText: 2023 Christian Willberg <christian.willberg@dlr.de>, Jan-Timo Hesse <jan-timo.hesse@dlr.de>
#
# SPDX-License-Identifier: BSD-3-Clause

# Time and allocated bytes of compute_model of Bond-based Elastic, PD Solid Elastic,
# Correspondence Elastic and Correspondence Elastic + Plastic (global zero energy control,
# yielding everywhere) on a 3D lattice
# (horizon 3.015 dx, 122 bonds per inner point). Runs against any PeriLab version with the
# same compute_model signature:
#
#   julia --project=<PeriLab checkout> -t 1 benchmark/bond_element_forces.jl [points per edge]

using MPI
using LinearAlgebra: norm, inv
using StaticArrays: SVector
import PeriLab
MPI.Init()

const DM = PeriLab.Data_Manager
const MAT = PeriLab.Solver_Manager.Model_Factory.Material

include(joinpath(pkgdir(PeriLab), "test", "helper.jl"))

function lattice(points_per_edge::Int64, horizon::Float64)
    coordinates = [SVector{3,Float64}(x, y, z)
                   for z in 1:points_per_edge for y in 1:points_per_edge
                   for x in 1:points_per_edge]
    reach = floor(Int64, horizon)
    offsets = [SVector{3,Float64}(a, b, c)
               for a in (-reach):reach for b in (-reach):reach
               for c in (-reach):reach
               if 0 < norm(SVector(a, b, c)) <= horizon]
    index(p) = Int64(p[1] + (p[2] - 1) * points_per_edge +
                     (p[3] - 1) * points_per_edge^2)
    inside(p) = all(1 .<= p .<= points_per_edge)
    nlist = [[index(c + o) for o in offsets if inside(c + o)] for c in coordinates]
    return coordinates, nlist
end

function setup(points_per_edge::Int64)
    horizon = 3.015
    coordinates, neighbor_lists = lattice(points_per_edge, horizon)
    nnodes = length(coordinates)
    DM.initialize_data()
    DM.set_num_controller(nnodes)
    DM.set_dof(3)
    number_of_neighbors = DM.create_constant_node_scalar_field("Number of Neighbors", Int64)
    number_of_neighbors .= length.(neighbor_lists)
    nlist = DM.create_constant_bond_scalar_state("Neighborhoodlist", Int64)
    DM.create_constant_node_scalar_field("Horizon", Float64) .= horizon
    DM.create_constant_node_scalar_field("Volume", Float64) .= 1.0
    DM.create_constant_bond_vector_state("Bond Forces", Float64, 3)
    DM.create_constant_bond_scalar_state("Temporary Bond Field", Float64)
    DM.create_bond_scalar_state("Bond Damage", Float64; default_value = 1)
    _, deformed_bond = DM.create_bond_vector_state("Deformed Bond Geometry", Float64, 3)
    _, deformed_length = DM.create_bond_scalar_state("Deformed Bond Length", Float64)
    DM.create_constant_bond_scalar_state("Influence Function", Float64; default_value = 1)
    bond = DM.create_constant_bond_vector_state("Bond Geometry", Float64, 3)
    bond_length = DM.create_constant_bond_scalar_state("Bond Length", Float64)
    coordinate_field = DM.create_constant_node_vector_field("Coordinates", Float64, 3)
    for i in 1:nnodes
        coordinate_field[i, :] = coordinates[i]
        nlist[i] .= neighbor_lists[i]
        for (q, j) in enumerate(neighbor_lists[i])
            bond[i][q] = coordinates[j] - coordinates[i]
            bond_length[i][q] = norm(bond[i][q])
            deformed_bond[i][q] = 1.001 * bond[i][q] + SVector(1e-4 * q, 0.0, -2e-4)
            deformed_length[i][q] = norm(deformed_bond[i][q])
        end
    end
    return nnodes, sum(length, neighbor_lists)
end

function time_model(name::String, parameters::Dict, nodes::Vector{Int64}; repeats = 20)
    material = typed_block_material(merge(Dict("Material Model" => name), parameters))
    model_module = parentmodule(PeriLab.ParameterSpec.lookup_model(:material, name))
    model_module.init_model(nodes, material.model, material, 1)
    compute() = model_module.compute_model(nodes, material.model, material, 1, 0.0, 1.0)
    return timing(compute, repeats)
end

"Minimum time of `repeats` calls of `compute` and the bytes allocated by one call."
function timing(compute, repeats::Int64)
    compute()
    allocated = @allocated compute()
    return minimum(@elapsed(compute()) for _ in 1:repeats), allocated
end

"""
Correspondence Elastic with the global zero energy control: deformation gradient (as the
pre-calculation computes it) and inverse shape tensor are set up once, the timing covers
`Correspondence.compute_model` (strain, stress, bond forces, zero energy control).
"""
function time_correspondence(nodes::Vector{Int64}, name::String, parameters::Dict = Dict();
                             repeats = 20)
    material = typed_block_material(merge(Dict("Material Model" => name,
                                               "Young's Modulus" => 210e3,
                                               "Poisson's Ratio" => 0.3,
                                               "Zero Energy Control" => "Global"),
                                          parameters))
    nlist = DM.get_nlist()
    volume = DM.get_field("Volume")
    omega = DM.get_field("Influence Function")
    damage = DM.get_bond_damage("NP1")
    bond = DM.get_field("Bond Geometry")
    inverse_shape_tensor = DM.create_constant_node_tensor_field("Inverse Shape Tensor",
                                                                Float64, 3)
    deformation_gradient = DM.create_constant_node_tensor_field("Deformation Gradient",
                                                                Float64, 3)
    for i in nodes
        shape_tensor = sum(omega[i][q] * damage[i][q] * volume[nlist[i][q]] *
                           (bond[i][q] * bond[i][q]') for q in eachindex(bond[i]))
        inverse_shape_tensor[i, :, :] = inv(shape_tensor)
    end
    PeriLab.Geometry.compute_deformation_gradients!(deformation_gradient, nodes, 3, nlist,
                                                    volume, omega, damage,
                                                    DM.get_field("Deformed Bond Geometry",
                                                                 "NP1"), bond,
                                                    inverse_shape_tensor)
    material.base.bond_associated &&
        bond_associated_fields(nodes, deformation_gradient, inverse_shape_tensor)
    MAT.Correspondence.init_model(nodes, material, 1)
    compute() = MAT.Correspondence.compute_model(nodes, material, 1, 0.0, 1.0)
    return timing(compute, repeats)
end

"Fields of the bond-associated pre-calculation: weighted deformation gradient and gradient weights."
function bond_associated_fields(nodes, deformation_gradient, inverse_shape_tensor)
    nlist = DM.get_nlist()
    volume = DM.get_field("Volume")
    omega = DM.get_field("Influence Function")
    bond = DM.get_field("Bond Geometry")
    DM.create_constant_node_tensor_field("Weighted Deformation Gradient", Float64,
                                         3) .= deformation_gradient
    DM.create_constant_bond_tensor_state("Bond Associated Deformation Gradient", Float64, 3)
    weights = DM.create_constant_bond_vector_state("Lagrangian Gradient Weights", Float64,
                                                   3)
    for i in nodes, q in eachindex(bond[i])
        weights[i][q] = omega[i][q] * volume[nlist[i][q]] *
                        (inverse_shape_tensor[i, :, :] * bond[i][q])
    end
end

points_per_edge = isempty(ARGS) ? 40 : parse(Int64, ARGS[1])
nnodes, nbonds = setup(points_per_edge)
nodes = collect(1:nnodes)
bond_based = time_model("Bond-based Elastic", Dict("Young's Modulus" => 210e3), nodes)
pd_solid = time_model("PD Solid Elastic",
                      Dict("Bulk Modulus" => 175e3, "Shear Modulus" => 80e3), nodes)
correspondence = time_correspondence(nodes, "Correspondence Elastic")
plastic = time_correspondence(nodes, "Correspondence Elastic+Correspondence Plastic",
                              Dict("Shear Modulus" => 80e3, "Yield Stress" => 100.0))
bond_associated = time_correspondence(nodes, "Correspondence Elastic",
                                      Dict("Bond Associated" => true))
println("threads=$(Threads.nthreads()) nodes=$nnodes bonds=$nbonds")
for (name, (time, allocated)) in (("Bond-based Elastic", bond_based),
    ("PD Solid Elastic", pd_solid),
    ("Correspondence", correspondence),
    ("Correspondence Plastic", plastic),
    ("Bond-associated", bond_associated))
    println(rpad(name, 24), lpad(round(1e3 * time; digits = 3), 9), " ms ",
            lpad(allocated, 9), " bytes")
end
