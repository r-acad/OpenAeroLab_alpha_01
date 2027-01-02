# Rule S13f: the flat box 1 x 1 x 0.25 m in thin air (after reviewer R's check i2_flip_pressure.jl), one and two levels, 400 steps:
# how far the wall pressure coefficient of a picture lies from the mean of its two neighbours in time.
#   julia --startup-file=no -t 1 --project=<copy>/src/octree_q19 flip_pressure.jl
using OctreeQ19, Printf
const G = OctreeQ19
include(joinpath(@__DIR__, "../reviews_20270101/R/shapes.jl"))
density(l, S, s) = (k = G.slot_k(Int(s)); o = G.slot_oct(Int(s)); isdefined(G, :wall_density) ? G.wall_density(l, S.rho[k, o], S.rhob[k, o]) : S.rho[k, o])
for levels in (1, 2)
    spec = G.MeshSpec(domain=(32.0, 24.0, 24.0), levels=levels, dx_finest=1.0, band_fine=3, band=3, faces=(:inlet, :outlet, :freestream, :freestream, :freestream, :freestream)); U = 0.05
    tri = shift(boxtri((-4.0, -4.0, -1.0), (4.0, 4.0, 1.0)), (12.0, 12.0, 12.0)); st = G.State(G.generate(tri, spec), G.test_case_config(spec; nu_lattice=4e-4, u_lattice=U, hrr_sigma=0.98, sgs=:wale), Float64)
    G.initialise_uniform!(st, 1.0, U, 0.0, 0.0); p = Vector{Float64}[]
    for s in 1:400
        G.advance!(st; collect=true); push!(p, [(Float64(density(l, S, c)) - 1) / 3 / (0.5U^2) for (l, (L, S)) in enumerate(zip(st.mesh.levels, st.levels)) for c in L.cut_slot])
    end
    d = [abs.(p[i] .- (p[i-1] .+ p[i+1]) ./ 2) for i in 380:399]
    @printf("levels %d: largest coefficient %.3f; from the mean of its neighbours in time on average %.5f, at most %.5f\n", levels, maximum(maximum(abs, x) for x in p[380:399]), sum(sum(x) / length(x) for x in d) / length(d), maximum(maximum, d))
end
