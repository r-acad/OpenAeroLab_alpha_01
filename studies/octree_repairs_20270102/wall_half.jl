# wall_half.jl : why a half sphere with the wall function is 8e-8 off the whole one. Compares the wall direction that the model uses in matching cells, then the drag,
# for the sphere as the test has it and for the same sphere turned by 7.3 degrees about the axis across the plane (no link then meets an edge between two triangles)
using OctreeQ19, Printf; const G = OctreeQ19; include(joinpath(ARGS[1], "tools", "tests", "q19_octree_geometry_helpers.jl"))
for turn in (0.0, 7.3), nu in (0.02, 0.002)
    D = 8.0; U = 0.06; wall = G.WallSpec(wall_function=true, sampling=:cell, filter_steps=5)
    function go(half; walls=wall)
        c = (2D, half ? 0.0 : 2D, 2D); tri = [ntuple(i -> G.vadd(G.rotate_alpha_beta(G.vsub(t[i], c), turn, 0.0), c), 3) for t in sphere_tris(12, 24; r=D / 2, c=c)]
        half && (tri = filter(t -> sum(p[2] for p in t) > 0, tri))
        spec = G.MeshSpec(domain=(5D, half ? 2D : 4D, 4D), levels=2, dx_finest=1.0, band_fine=3, band=3, faces=(:inlet, :outlet, half ? :symmetry : :freestream, :freestream, :freestream, :freestream))
        st = G.State(G.generate(tri, spec), G.test_case_config(spec; nu_lattice=nu, u_lattice=U, precision=Float64, hrr_sigma=0.98, sgs=:wale, walls=walls), Float64); G.initialise_uniform!(st, 1.0, U, 0.0, 0.0)
        for s in 1:60; G.advance!(st; collect=s == 60); end
        st
    end
    h, w = go(true), go(false); Lh, Lw = h.mesh.levels[2], w.mesh.levels[2]; Sh, Sw = h.levels[2], w.levels[2]
    at = Dict(G.slot_centre(Lw, Int(s)) => i for (i, s) in enumerate(Lw.cut_slot)); worst = 0.0; n = 0; off = 0
    for (i, s) in enumerate(Lh.cut_slot); p = G.slot_centre(Lh, Int(s)); j = get(at, (p[1], p[2] + 2D, p[3]), 0); j == 0 && continue; n += 1
        d = maximum(abs(Sh.wm_n[a, i] - Sw.wm_n[a, j]) for a in 1:3); worst = max(worst, d); off += d > 1e-6; end
    Fh, Fw = G.forces_newton(h), G.forces_newton(w); free = G.forces_newton(go(false; walls=G.WallSpec()))[1]
    @printf("turned %.1f deg, viscosity %.3f: %d matching wall cells, %d with another wall direction (largest difference %.1e); drag of the half off by %.1e; the wall function changes the drag by %.1e\n", turn, nu, n, off, worst, abs(Fh[1] - Fw[1]) / Fw[1], abs(Fw[1] - free) / free)
end
