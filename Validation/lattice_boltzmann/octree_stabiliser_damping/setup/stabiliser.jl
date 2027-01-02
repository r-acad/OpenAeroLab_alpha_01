# stabiliser.jl <output folder> : viscosity of the processor octree solver, read from the decay of a shear wave, with the collision's stabiliser off (1), at the solver's default (0.98) and strong (0.8)
#   from the repository's folder:  julia --project=src/octree_q19 --threads=4 Validation/lattice_boltzmann/octree_stabiliser_damping/setup/stabiliser.jl my_results
using OctreeQ19, Printf; const G = OctreeQ19; const OUT = ARGS[1]; mkpath(OUT)
function box(n, nu, sigma); spec = G.MeshSpec(domain=(Float64(n), Float64(n), Float64(n)), periodic=(true, true, true), levels=1, dx_finest=1.); m = G.generate(G.Tri[], spec); G.State(m, G.test_case_config(spec; nu_lattice=nu, hrr_sigma=sigma, precision=Float64), Float64); end
energy(st) = (L = st.mesh.levels[1]; S = st.levels[1]; sum(Float64(S.u[k, 1, o])^2 for o in 1:L.nocts, k in 1:8 if L.kind[k, o] == G.K_FLUID))
open(joinpath(OUT, "viscosity.csv"), "w") do io; open(joinpath(OUT, "decay.csv"), "w") do id; println(io, "viscosity,cells,stabiliser,ratio"); println(id, "viscosity,cells,stabiliser,time,height")
    for (nu, N) in ((.01, (16, 32, 64)), (.005/3, (16, 32)), (.0003, (16,))), n in N, sg in (1., .98, .8); k = 2pi/n; every = round(Int, 1.5/(nu*k^2)) ÷ 30; st = box(n, nu, sg); G.initialise!(st, p -> (1., .01sin(k*p[3]), 0., 0.)); e0 = energy(st); h = [(0, 1.)]
        for s in 1:30; for _ in 1:every; G.advance!(st); end; push!(h, (s*every, sqrt(energy(st)/e0))); end; for (s, a) in h; @printf(id, "%g,%d,%g,%.5f,%.7f\n", nu, n, sg, s*nu*k^2, a); end; a, b = h[7], h[end]
        q = -log(b[2]/a[2])/(b[1] - a[1])/k^2/nu; for o in (stdout, io); @printf(o, "%g,%d,%g,%.6f\n", nu, n, sg, q); flush(o); end; end; end; end
