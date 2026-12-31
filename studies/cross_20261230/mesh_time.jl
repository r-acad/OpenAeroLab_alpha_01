# mesh_time.jl : how long the hydrofoil solver's mesh takes for option C's point file
using Printf
include(joinpath(@__DIR__, "..", "cav_newton_20261122", "cav_adjoint.jl"))
f = joinpath(@__DIR__, "..", "ac75_angle_20261226", "sections", "c25bf", "p3.dat"); @time "read" g = foil_geometry(f); println(typeof(g))
println(filter(m -> true, methods(CMeshGen.marched_airfoil_mesh)))
