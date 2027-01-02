# Rules S1b, S1c, S1d: drag of a sphere at Reynolds number 50, 12 cells in the diameter, 64 bit: whole model, half model with a
# symmetry plane, half model with only the half of the surface given. Usage: s1_sphere.jl <levels> [whole|half|open ...]
# (after o1b_half_sphere.jl of review O). With 2 levels the finer cells are a box around the sphere that crosses the plane.
using OctreeQ19, Printf
const G = OctreeQ19
const HELP = joinpath(pkgdir(OctreeQ19), "..", "..", "tools", "tests", "q19_octree_geometry_helpers.jl")
include(HELP)
function run(what, levels; D=12, steps=1400, U=0.06, Re=50, sigma=0.98, sgs=:wale)
    half = what != "whole"; dxc = 2.0^(levels - 1)
    Lx = 6.0D; Ly = half ? 2.0D : 4.0D; c = (2.0D, half ? 0.0 : 2.0D, 2.0D)
    tri = sphere_tris(24, 48; r=D / 2, c)
    what == "open" && (tri = filter(t -> sum(p[2] for p in t) / 3 > 0, tri))
    spec = G.MeshSpec(domain=(Lx, Ly, 4.0D), levels=levels, dx_finest=1.0, faces=(:inlet, :outlet, half ? :symmetry : :freestream, :freestream, :freestream, :freestream))
    mesh = G.generate(tri, spec)
    cfg = G.test_case_config(spec; nu_lattice=U * D / Re, u_lattice=U, precision=Float64, hrr_sigma=sigma, sgs=sgs)
    st = G.State(mesh, cfg, Float64); G.initialise_uniform!(st, 1.0, U, 0.0, 0.0)
    n = steps ÷ 2^(levels - 1)
    for s in 1:n; G.advance!(st; collect=s == n); end
    F = G.forces_newton(st); M = G.moments_newton(st); q = 0.5 * cfg.flow.density * cfg.flow.velocity^2 * pi * D^2 / 4
    @printf("%-6s %d level(s): %7d triangles, %7d cells, %6d cut links: drag coefficient %.9f, lift %.2e, pitching moment %.2e\n", what, levels, length(tri), mesh.counts["fluid_total"],
        sum(length(Lv.cut_dir) for Lv in mesh.levels), F[1] / q, F[3] / q, M[2] / (q * D)); flush(stdout)
    F[1] / q
end
levels = parse(Int, ARGS[1]); cases = length(ARGS) > 1 ? ARGS[2:end] : ["whole", "half", "open"]
r = Dict(w => run(w, levels) for w in cases)
haskey(r, "whole") && for w in ("half", "open"); haskey(r, w) && @printf("%s against whole: %+.3e %%\n", w, 100 * (r[w] / r["whole"] - 1)); end
