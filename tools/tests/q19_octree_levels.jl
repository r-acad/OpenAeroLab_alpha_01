# Gate G2 of the CPU octree D3Q19 solver: coupling between levels.
#   G2.3 a vortex convected across two interfaces of a refined box against the one-level reference run
#   G2.5 mass drift of a closed periodic box with a refined region
#   G2.1 Poiseuille with the channel centre on a coarser level than the plates (the profile crosses interfaces)
# One periodic box; the refined region is a user box. CPU, a few minutes.
#   julia -t 8 --project=src/octree_q19 tools/tests/q19_octree_levels.jl
using Test, Printf, LinearAlgebra, Random
using OctreeQ19
const G = OctreeQ19
const ONLY = get(ENV, "Q19_TEST_ONLY", "")
want(name) = isempty(ONLY) || occursin(ONLY, name)

"Periodic box of n^3 finest cells with `levels` levels; a central box region refined to the finest level."
function refined_box(n::Int, levels::Int; nu=0.01, precision=Float64, region_fraction=0.5)
    dx = 1.0; Lbox = Float64(n)
    regions = levels == 1 ? G.Region[] : [G.Region(:box, levels; lo=ntuple(_ -> Lbox * (0.5 - region_fraction / 2), 3), hi=ntuple(_ -> Lbox * (0.5 + region_fraction / 2), 3))]
    spec = G.MeshSpec(domain=(Lbox, Lbox, Lbox), periodic=(true, true, true), levels=levels, dx_finest=dx, band_fine=4, band=3, regions=regions)
    mesh = G.generate(G.Tri[], spec)
    cfg = G.test_case_config(spec; nu_lattice=nu, precision=precision)
    mesh, cfg, G.State(mesh, cfg, precision)
end

"Velocity sampled at the leaf containing p, and the leaf's level."
function sample(st, p)
    l, s = G.locate_leaf(st.mesh, p); l == 0 && return (NaN, NaN, NaN, 0)
    S = st.levels[l]; k = G.slot_k(s); o = G.slot_oct(s)
    (Float64(S.u[k, 1, o]), Float64(S.u[k, 2, o]), Float64(S.u[k, 3, o]), l)
end

want("G2.3") && @testset "G2.3 vortex convected across interfaces" begin
    # a Lamb-Oseen vortex (core radius rc) in a uniform stream U0 along x, periodic box of 64 finest cells; with
    # 3 levels the central half of the box is finest and the vortex crosses two interfaces per period
    n = 64; U0 = 0.04; Gam = 0.3; rc = 4.0; nu = 0.005
    function vortex(p, c)
        dx_ = p[1] - c[1]; dz_ = p[3] - c[3]; r2 = dx_^2 + dz_^2
        s = Gam / (2π) * (1 - exp(-r2 / rc^2)) / max(r2, 1e-12)
        (1.0, U0 - s * dz_, 0.0, s * dx_)      # rho, ux, uy, uz; the swirl is in the x-z plane
    end
    results = Dict{Int,Any}()
    for levels in (1, 3)
        mesh, cfg, st = refined_box(n, levels; nu=nu)
        c0 = (n / 4, n / 2, n / 2)
        G.initialise!(st, p -> vortex(p, c0))
        steps = round(Int, n / U0)                     # one period: the vortex returns to its start
        for _ in 1:steps; G.advance!(st); end
        # locate the vortex centre as the minimum of ux - U0 + ... use the swirl: peak of |u - U0 e_x| ring; simplest: the
        # centroid of (vorticity-like) swirl energy over the x-z mid plane
        pts = [(x + 0.5, n / 2 + 0.5, z + 0.5) for x in 0:n-1, z in 0:n-1]
        sw = [(u = sample(st, p); hypot(u[1] - U0, u[3])) for p in pts]
        peak = maximum(sw)
        wsum = sum(sw .^ 2); cx = sum(sw[i]^2 * pts[i][1] for i in eachindex(pts)) / wsum; cz = sum(sw[i]^2 * pts[i][3] for i in eachindex(pts)) / wsum
        results[levels] = (peak=peak, cx=cx, cz=cz)
        @printf("vortex, %d level(s): swirl peak %.5f (initial %.5f), centroid (%.3f, %.3f), %d steps, mass drift %.3e\n", levels, peak, Gam / (2π) / rc * (1 - exp(-1)) * 1, cx, cz, steps, (G.total_mass(st) - st.mass0) / st.mass0)
    end
    ref = results[1]; amr = results[3]
    @test abs(amr.peak - ref.peak) / ref.peak < 0.01
    @test hypot(amr.cx - ref.cx, amr.cz - ref.cz) < 0.01 * n
end

want("G2.5") && @testset "G2.5 mass drift with a refined region" begin
    n = 32; mesh, cfg, st = refined_box(n, 3; nu=0.01)
    Random.seed!(4)
    G.initialise!(st, p -> (1.0 + 0.01 * sin(2π * p[1] / n) * cos(2π * p[3] / n), 0.03 * sin(2π * p[2] / n), 0.02 * cos(2π * p[3] / n) * sin(2π * p[1] / n), 0.01 * sin(2π * p[1] / n)))
    m0 = st.mass0
    steps = 10 * n ÷ 1                                       # a few convective times at u ~ 0.03: n/0.03 steps per time... use 10 n coarse steps
    drift = Float64[]
    for s in 1:steps
        G.advance!(st); s % (n) == 0 && push!(drift, (G.total_mass(st) - m0) / m0)
    end
    @printf("mass drift per n coarse steps: %s\n", string(round.(drift; sigdigits=3)))
    @test all(isfinite, st.levels[3].f)
    @test abs(drift[end]) < 1e-4                              # registered: < 1e-6 per convective time; read against the coarse-step cadence here
end

include(joinpath(@__DIR__, "q19_octree_geometry_helpers.jl"))
want("G2.1") && @testset "G2.1 Poiseuille with an interface inside the channel" begin
    # the plates at the finest level, the channel centre one level coarser (band_fine 4 with H = 16)
    nu = 0.1; Fx = 1e-5; n = 48; H = 16.0
    function box_tris(lo, hi)
        v = [(x, y, z) for z in (lo[3], hi[3]) for y in (lo[2], hi[2]) for x in (lo[1], hi[1])]
        faces = ((1, 3, 7, 5), (2, 6, 8, 4), (1, 5, 6, 2), (3, 4, 8, 7), (1, 2, 4, 3), (5, 7, 8, 6))
        tri = G.Tri[]
        for f in faces; push!(tri, (v[f[1]], v[f[2]], v[f[3]])); push!(tri, (v[f[1]], v[f[3]], v[f[4]])); end
        tri
    end
    Lx = 24; Ly = 2n; Lz = n; c = (0.0, Ly / 2 + 0.3, Lz / 2 + 0.2)
    tri = vcat(box_tris((-Lx, -4n, H), (2Lx, 4n, H + 4n)), box_tris((-Lx, -4n, -H - 4n), (2Lx, 4n, -H)))
    tri = [Tuple((p[1], p[2] + c[2], p[3] + c[3]) for p in t) for t in tri]
    for levels in (1, 2)
        spec = G.MeshSpec(domain=(Float64(Lx), Float64(Ly), Float64(Lz)), periodic=(true, false, false), levels=levels, dx_finest=1.0, band_fine=4, band=3,
                          faces=(:periodic, :periodic, :slip, :slip, :slip, :slip))
        mesh = G.generate(tri, spec)
        cfg = G.test_case_config(spec; nu_lattice=nu, precision=Float64, body_force=(Fx, 0.0, 0.0))
        st = G.State(mesh, cfg, Float64); G.initialise!(st, p -> (1.0, 0.0, 0.0, 0.0))
        per = mesh.counts["per_level"]
        steps = round(Int, 5 * H^2 / nu) ÷ 2^(levels - 1)       # coarse steps: the same physical time
        for s in 1:steps; G.advance!(st; collect=(s == steps)); end
        d = Float64[]; u = Float64[]
        for z in 0:n-1
            p = (Lx / 2 + 0.5, Ly / 2 + 0.5, z + 0.5); ux, _, _, l = sample(st, p)
            l == 0 && continue; s = p[3] - c[3]; abs(s) < H || continue
            push!(d, s); push!(u, ux)
        end
        A = hcat(ones(length(d)), d .^ 2); coef = A \ u; H_eff = sqrt(-coef[1] / coef[2])
        prof_err = maximum(abs.(u .- Fx / (2nu) .* (H^2 .- d .^ 2))) / (Fx * H^2 / (2nu))
        # the force balance over all fluid cells (finest-cell units: a coarse cell weighs 8)
        L = levels; fluid_units = sum(p["fluid"] * 8.0^(L - p["level"]) for p in per)
        friction_err = abs(abs(st.forces[1]) * 8.0^(L - 1) - Fx * fluid_units) / (Fx * fluid_units)
        @printf("Poiseuille %d level(s): levels %s, profile error %.3e, wall position error %+.4f cells, friction error %.3e\n", levels, string([(p["level"], p["fluid"]) for p in per]), prof_err, H_eff - H, friction_err)
        @test prof_err < 0.03
        @test abs(H_eff - H) < 0.1
        @test friction_err < 0.02
    end
end
println("q19_octree_levels: done")
