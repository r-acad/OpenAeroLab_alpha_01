# The outer faces of the CPU octree D3Q19 solver: the mirror (symmetry plane and slip wall), the standing wall and the ground,
# the free stream and the absorbing layer in front of it.
#   julia -t 4 --project=src/octree_q19 tools/tests/q19_outer_faces.jl
using Test
using OctreeQ19
const G = OctreeQ19
include(joinpath(@__DIR__, "q19_octree_geometry_helpers.jl"))

"Every fluid leaf as level, oct and slot."
leaves(st) = [(l, Int(o), c) for (l, Lv) in enumerate(st.mesh.levels) for o in st.levels[l].real_octs for c in 1:8 if Lv.kind[c, o] == G.K_FLUID]
place(st, (l, o, c)) = (Lv = st.mesh.levels[l]; G.slot_centre(Lv, G.slot_id(c, o)))
speed(st, (l, o, c)) = ntuple(a -> Float64(st.levels[l].u[c, a, o]), 3)

@testset "half a box with mirror faces is half of the full box" begin
    # Taylor-Green vortices: y = 0 and y = N are exact mirror planes of the flow, and the flow varies along them
    function vortices(half, face; N=8, U=0.02)
        faces = half ? (:periodic, :periodic, face, face, :periodic, :periodic) : ntuple(_ -> :periodic, 6)
        spec = G.MeshSpec(domain=(2.0N, half ? 1.0N : 2.0N, 4.0), periodic=(true, !half, true), levels=1, dx_finest=1.0, faces=faces)
        st = G.State(G.generate(G.Tri[], spec), G.test_case_config(spec; nu_lattice=0.05, precision=Float64, hrr_sigma=0.98, sgs=:wale), Float64); k = pi / N
        G.initialise!(st, p -> (1 + 0.75U^2 * (cos(2k * p[1]) + cos(2k * p[2])), U * sin(k * p[1]) * cos(k * p[2]), -U * cos(k * p[1]) * sin(k * p[2]), 0.0))
        for _ in 1:20; G.advance!(st); end
        Dict(place(st, s) => speed(st, s) for s in leaves(st))
    end
    full = vortices(false, :periodic)
    for face in (:symmetry, :slip)
        half = vortices(true, face)
        @test 2length(half) == length(full)
        @test maximum(maximum(abs, half[p] .- full[p]) for p in keys(half)) < 1e-14          # of a speed of 0.02
    end
end

@testset "slopes of the velocity are exact in the cells beside every kind of face" begin
    g = [0.011 0.002 -0.003; 0.004 -0.006 0.005; -0.007 0.001 -0.005]
    open = (:inlet, :outlet, :freestream, :freestream, :freestream, :freestream); at(f, c) = ntuple(i -> i == f ? c : open[i], 6)
    for (faces, field) in ((open, p -> ntuple(b -> 0.01b + sum(g[a, b] * p[a] for a in 1:3), 3)),
                           (at(3, :symmetry), p -> (0.01 + g[1, 1] * p[1] + g[3, 1] * p[3], g[2, 2] * p[2], 0.02 + g[1, 3] * p[1] + g[3, 3] * p[3])),
                           (at(6, :slip), p -> (0.01 + g[1, 1] * p[1] + g[2, 1] * p[2], g[2, 2] * p[2], g[3, 3] * (p[3] - 6))),
                           (at(5, :noslip), p -> (0.01 * p[3], 0.004 * p[3], 0.002 * p[3])), (at(3, :ground), p -> (0.01 * p[2], 0.004 * p[2], 0.002 * p[2])))
        spec = G.MeshSpec(domain=(8.0, 6.0, 6.0), levels=1, dx_finest=1.0, faces=faces)
        st = G.State(G.generate(G.Tri[], spec), G.test_case_config(spec; precision=Float64), Float64); G.initialise!(st, p -> (1.0, field(p)...))
        zero3 = field((0.0, 0.0, 0.0)); exact = ntuple(i -> field(ntuple(c -> c == (i - 1) ÷ 3 + 1 ? 1.0 : 0.0, 3))[(i - 1) % 3 + 1] - zero3[(i - 1) % 3 + 1], 9)
        @test maximum(maximum(abs, G.velocity_gradient(st.mesh.levels[1], G.mirror_faces(faces), G.wall_faces(faces), st.levels[1].u, c, o) .- exact) for (_, o, c) in leaves(st)) < 1e-14
    end
end

@testset "a half sphere carries the load of the whole one, with the change of cell size across the plane" begin
    # wall function: read in the wall cell, which has its mirror image; a sampling point further out stops at the plane. The sphere is then turned a little: where a link meets the edge
    # between two triangles, half and whole can take the direction of the wall from different ones (8e-8 of the drag)
    function load(half, face=:symmetry; D=8.0, U=0.06, walls=G.WallSpec(), steps=40, turn=0.0, nu=0.02)
        centre = (2D, half ? 0.0 : 2D, 2D); tri = [ntuple(i -> G.vadd(G.rotate_alpha_beta(G.vsub(t[i], centre), turn, 0.0), centre), 3) for t in sphere_tris(12, 24; r=D / 2, c=centre)]
        half && (tri = filter(t -> sum(p[2] for p in t) > 0, tri))                              # only the half of the surface, open at the plane
        spec = G.MeshSpec(domain=(5D, half ? 2D : 4D, 4D), levels=2, dx_finest=1.0, band_fine=3, band=3, faces=(:inlet, :outlet, half ? face : :freestream, :freestream, :freestream, :freestream))
        st = G.State(G.generate(tri, spec), G.test_case_config(spec; nu_lattice=nu, u_lattice=U, precision=Float64, hrr_sigma=0.98, sgs=:wale, walls=walls), Float64)
        G.initialise_uniform!(st, 1.0, U, 0.0, 0.0)
        for s in 1:steps; G.advance!(st; collect=s == steps); end
        G.forces_newton(st), G.moments_newton(st), st.mesh.counts["fluid_total"]
    end
    F, M, n = load(false); Fh, Mh, nh = load(true)
    @test 2nh == n
    @test F[1] > 0
    @test maximum(abs, Fh .- F) < 1e-9 * F[1]
    @test maximum(abs, Mh .- M) < 1e-9 * F[1] * 8
    # a slip wall is the same mirror, also along its edges with the inlet, the outlet and the free stream; its loads are those of the half drawn
    wall = G.WallSpec(wall_function=true, sampling=:cell, filter_steps=5); thin = (; steps=60, turn=7.3, nu=0.002); W, MW, = load(false; walls=wall, thin...)
    @test abs(W[1] - load(false; thin...)[1][1]) > 1e-3 * W[1]                                        # the wall function does act
    for (face, walls, whole, moment, as) in ((:slip, G.WallSpec(), load(false; steps=60)[1:2]..., (; steps=60)), (:slip, wall, W, MW, thin), (:symmetry, wall, W, MW, thin))
        Fh, Mh, = load(true, face; walls, as...); n = face == :slip ? 2 : 1
        println("   half sphere, ", face, walls.wall_function ? ", wall function" : "", ": drag off by ", abs(n * Fh[1] - whole[1]) / whole[1])
        @test maximum(abs, n .* Fh[[1, 3]] .- whole[[1, 3]]) < 1e-9 * whole[1]
        @test abs(n * Mh[2] - moment[2]) < 1e-9 * whole[1] * 8
    end
end

@testset "what is handed over at the old time comes from the old flow alone" begin
    # relaxation time 1 in the coarse cells, so the stress comes from the slopes; two shear flows, one put in the place of the other's past
    spec = G.MeshSpec(domain=(16.0, 16.0, 32.0), periodic=(true, true, false), levels=2, dx_finest=1.0, band_fine=4, band=3,
                      faces=(:periodic, :periodic, :periodic, :periodic, :noslip, :freestream), regions=[G.Region(:box, 2; lo=(0.0, 0.0, 8.0), hi=(16.0, 16.0, 24.0))])
    mesh = G.generate(G.Tri[], spec); cfg = G.test_case_config(spec; nu_lattice=1 / 3, u_lattice=0.05, precision=Float64)
    shear(s) = (st = G.State(mesh, cfg, Float64); G.initialise!(st, p -> (1.0, s * p[3], 0.0, 0.0)); st)
    a, b = shear(1e-3), shear(-2e-3); ghosts = mesh.levels[2].ghost_slot; at(st) = [st.levels[2].f[G.slot_k(s), i, G.slot_oct(s)] for s in ghosts, i in 1:19]
    a.levels[1].g .= b.levels[1].f; a.levels[1].v .= b.levels[1].u
    G.fill_ghosts!(a, 2; weight=0.0); G.fill_ghosts!(b, 2; weight=1.0)
    @test length(ghosts) > 0 && at(a) == at(b)
    G.fill_ghosts!(a, 2; weight=1.0); @test at(a) != at(b)
    # between two coarse steps every giving cell hands over the blend of both, in all ten moments, or, where finer cells cover it, the new ones alone
    given(w) = (G.fill_ghosts!(a, 2; weight=w); m = copy(a.levels[2].donor_m); size(m, 1) == 10 ? permutedims(m) : m); old, new, mid = given(0.0), given(1.0), given(0.25)
    blended = [maximum(abs, mid[q, :] .- (0.75 .* old[q, :] .+ 0.25 .* new[q, :])) < 1e-15 for q in axes(mid, 1)]; moved = [maximum(abs, old[q, :] .- new[q, :]) > 1e-5 for q in axes(mid, 1)]
    println("   giving cells: ", count(moved), " that the two flows tell apart, ", count(blended .& moved), " of them blended")
    @test all(q -> blended[q] || mid[q, :] == new[q, :], axes(mid, 1)) && count(blended .& moved) > count(moved) ÷ 3
end

@testset "shear flow along a wall and along the ground, finer cells standing on it" begin
    for (axis, faces) in ((3, (:periodic, :periodic, :periodic, :periodic, :noslip, :freestream)), (2, (:periodic, :periodic, :ground, :freestream, :periodic, :periodic)))
        H = 16.0; U = 0.02; across(v, w) = ntuple(a -> a == 1 ? v[1] : a == axis ? v[2] : w, 3)
        spec = G.MeshSpec(domain=across((24.0, H), 8.0), periodic=ntuple(a -> a != axis, 3), levels=2, dx_finest=1.0, band_fine=3, band=3, faces=faces,
                          regions=[G.Region(:box, 2; lo=across((6.0, 0.0), 0.0), hi=across((16.0, 6.0), 8.0))])
        st = G.State(G.generate(G.Tri[], spec), G.test_case_config(spec; nu_lattice=0.05, u_lattice=U, precision=Float64, hrr_sigma=0.98), Float64)
        exact(p) = U * p[axis] / (H + 1)                      # the free stream acts half a cell, here 1, outside its face
        G.initialise!(st, p -> (1.0, exact(p), 0.0, 0.0))
        for _ in 1:300; G.advance!(st); end
        @test count(s -> s[1] == 2 && place(st, s)[axis] == 0.5, leaves(st)) > 0           # the finer cells do stand on the wall
        @test maximum(maximum(abs, speed(st, s) .- (exact(place(st, s)), 0.0, 0.0)) for s in leaves(st)) < 1e-3U
    end
end

@testset "the gap between a body and the ground keeps the cells asked for" begin
    box(lo, hi) = (v = [(x, y, z) for z in (lo[3], hi[3]) for y in (lo[2], hi[2]) for x in (lo[1], hi[1])];
        [(v[a], v[b], v[c]) for f in ((1, 3, 7, 5), (2, 6, 8, 4), (1, 5, 6, 2), (3, 4, 8, 7), (1, 2, 4, 3), (5, 7, 8, 6)) for (a, b, c) in ((f[1], f[2], f[3]), (f[1], f[3], f[4]))])
    for face in (:ground, :symmetry)
        spec = G.MeshSpec(domain=(3.2, 1.6, 1.6), levels=4, dx_finest=0.05, band_fine=4, band=3, faces=(:inlet, :outlet, face, :freestream, :freestream, :freestream))
        mesh = G.generate(box((1.2, 0.2, 0.4), (2.0, 0.6, 1.2)), spec)
        cells = [(l, mesh.levels[l].kind[G.slot_k(s), G.slot_oct(s)]) for x in 1.225:0.05:1.975, y in 0.025:0.05:0.175, z in 0.425:0.05:1.175 for (l, s) in (G.locate_leaf(mesh, (x, y, z)),)]
        @test all(==((4, G.K_FLUID)), cells)                  # four rows of the finest cells, all of them air
    end
end

@testset "the absorbing layer pulls towards the free stream" begin
    open = (:inlet, :outlet, :freestream, :freestream, :freestream, :freestream)
    spec = G.MeshSpec(domain=(16.0, 16.0, 16.0), levels=1, dx_finest=1.0, faces=open); U = 0.05
    function corner_speed(strength, at=(8.5, 8.5, 2.5))
        c0 = G.test_case_config(spec; nu_lattice=0.02, u_lattice=U, precision=Float64)
        cfg = G.CaseConfig((n == :sponge_strength ? strength : n == :sponge_thickness ? 0.25 : getfield(c0, n) for n in fieldnames(G.CaseConfig))...)
        st = G.State(G.generate(G.Tri[], spec), cfg, Float64); st.u_inlet = U
        G.initialise!(st, p -> (1.0, 0.5U, 0.0, 0.0)); G.advance!(st); G.advance!(st)
        s = only(s for s in leaves(st) if place(st, s) == at); speed(st, s)[1]      # inside the layer, out of reach of the face in two steps
    end
    @test corner_speed(0.0) ≈ 0.5U atol = 1e-12
    @test 0.5U + 1e-3U < corner_speed(0.1) < U
    for a in 1:3, x in (2.5, 13.5)                                                                # in front of all six faces
        @test corner_speed(0.1, ntuple(i -> i == a ? x : 8.5, 3)) - 0.5U > 0.5 * (corner_speed(0.1) - 0.5U)
    end
end
