# mesh_family.jl <output.jls> : the finest mesh of the family, 3072 x 256 cells, by the repository's mesh maker. The solver makes the coarser two from it by leaving out every second and every fourth line.
using Serialization, Printf
const ROOT = normpath(joinpath(@__DIR__, "..", "..", "..", "..")); include(joinpath(ROOT, "src", "cmesh", "cmesh_gen.jl"))
foil = CMeshGen.read_airfoil_dat(joinpath(ROOT, "apps", "airfoil_web", "data", "references", "rae2822_agard.dat")); nose = 2.32e-4      # chords, length of a cell at the nose
smooth = CMeshGen.condition_airfoil(foil); x = smooth.airfoil.x; bend = maximum(abs(smooth.curvature[i]) for i in eachindex(smooth.curvature) if x[i] <= minimum(x) + 0.02)
made = CMeshGen.marched_airfoil_mesh(foil; n_foil=2304, n_wake=384, n_normal=256, dn1=1.41e-6, alpha_deg=2.79, far=30.0, wake_aspect=200.0, g1=1.057, cap=0.004, g3=1.057, te_ds=2.5e-4, le_ds_factor=nose*max(bend, 1.0))
m = made.mesh; @printf("%d x %d cells, nose cells of %.3g chords\n", m.NI, m.NJ, made.info.le_ds)
serialize(ARGS[1], (X=m.X, Y=m.Y, NIW=m.NIW, NIF=m.NIF, NI=m.NI, NJ=m.NJ))
