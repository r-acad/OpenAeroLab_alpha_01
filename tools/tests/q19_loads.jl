# Loads of the CPU octree D3Q19 solver: the force in all three directions, its sign and its size in newtons, the moments, the
# turning of the body by alpha and beta, and the mass control.
#   julia -t 4 --project=src/octree_q19 tools/tests/q19_loads.jl
using Test
using OctreeQ19
const G = OctreeQ19
const PRIVATE = get(ENV, "LUDWIG_PRIVATE_ROOT", normpath(joinpath(@__DIR__, "..", "..", "..", "02_PRIVATE_PROJECT_DEVELOPMENT")))
const SCRATCH = mktempdir(mkpath(joinpath(PRIVATE, "TEMP_DELETEABLE", "q19_tests")); prefix="loads_")

"A flat box of sizes L about the origin, every side cut into 2 n^2 triangles."
function box(L, n=1)
    tri = G.Tri[]
    for a in 1:3, s in (-1, 1), i in 0:n-1, j in 0:n-1
        b, c = a % 3 + 1, (a + 1) % 3 + 1
        q(x, y) = ntuple(d -> L[d] * (d == a ? 0.5s : d == b ? x / n - 0.5 : y / n - 0.5), 3)
        v = (q(i, j), q(i + 1, j), q(i + 1, j + 1), q(i, j + 1)); s > 0 || (v = reverse(v))
        push!(tri, (v[1], v[2], v[3]), (v[1], v[3], v[4]))
    end
    tri
end
moved(tri, c; alpha=0.0, beta=0.0) = [ntuple(i -> G.vadd(G.rotate_alpha_beta(t[i], alpha, beta), c), 3) for t in tri]

@testset "the force on a body is the momentum that the air loses, in three directions and in newtons" begin
    # closed periodic box, one cell size, the stream at a slant, a body at a slant: nothing else can take the momentum
    spec = G.MeshSpec(domain=(32.0, 32.0, 32.0), periodic=(true, true, true), levels=1, dx_finest=1.0, band_fine=3, band=3)
    mesh = G.generate(moved(box((13.0, 9.0, 5.0)), (16.2, 16.4, 15.7); alpha=20.0, beta=15.0), spec)
    cfg = G.test_case_config(spec; nu_lattice=0.01, precision=Float64, hrr_sigma=0.98, sgs=:wale)
    st = G.State(mesh, cfg, Float64); G.initialise!(st, p -> (1.0, 0.04, 0.02, -0.03))
    for _ in 1:5; G.advance!(st); end
    lost = zeros(3); newton = zeros(3)
    for _ in 1:20
        p = collect(G.total_momentum(st)); G.advance!(st; collect=true); lost .+= p .- collect(G.total_momentum(st)); newton .+= G.forces_newton(st)
    end
    # one unit of lattice momentum per step: density dx^3 times one cell per step, per step
    dt = st.scaling.dt_finest; unit = cfg.flow.density * 1.0^3 * (1.0 / dt) / dt
    @test all(abs.(newton) .> 0.1 * maximum(abs, newton))
    @test newton ≈ lost .* unit rtol = 1e-7
end

@testset "moments do not depend on how the surface is cut into triangles" begin
    function moments(n)
        spec = G.MeshSpec(domain=(48.0, 32.0, 32.0), levels=1, dx_finest=1.0, faces=(:inlet, :outlet, :freestream, :freestream, :freestream, :freestream))
        st = G.State(G.generate(moved(box((16.0, 8.0, 3.0), n), (16.0, 16.0, 16.0); alpha=12.0), spec), G.test_case_config(spec; nu_lattice=0.02, precision=Float64), Float64)
        G.initialise_uniform!(st, 1.0, 0.08, 0.0, 0.0)
        for s in 1:30; G.advance!(st; collect=s == 30); end
        G.forces_newton(st), G.moments_newton(st)
    end
    F, M = moments(1); Ff, Mf = moments(8); chord = 48.0                            # of the test configuration
    @test Ff ≈ F rtol = 1e-10
    @test maximum(abs, Mf .- M) < 1e-10 * maximum(abs, F) * chord
    @test abs(M[2]) > 1e-3 * maximum(abs, F) * 16                                   # there is a pitching moment to speak of
end

@testset "signs and sizes of a case read from a file: nose up lifts, nose to one side pushes to that side" begin
    dir = mktempdir(SCRATCH)
    "The coefficients, the force and the placed triangles of a flat box of sizes L, turned by the angles of the case file."
    function loads(L, angles; tris=box(L), more="", center="[0.25, 0.0, 0.0]")
        open(joinpath(dir, "model.stl"), "w") do io
            println(io, "solid plate")
            for t in tris; println(io, "facet normal 0 0 0\nouter loop"); for v in t; println(io, "vertex ", join(v, " ")); end; println(io, "endloop\nendfacet"); end
            println(io, "endsolid plate")
        end
        write(joinpath(dir, "config.yaml"), """
        basic:
          stl_file: [model.stl]
          reference_chord: 1.0
          reference_length_for_meshing: 1.0
          reference_area_of_full_model: 2.0
          $angles
          fluid: {density: 1.25, kinematic_viscosity: 0.01}
          flow: {velocity: 10.0}
        advanced:
          domain: {upstream: 1.0, downstream: 1.5, lateral: 1.0, height: 1.0}
          boundary: {transverse_freestream: true}
          forces: {moment_center: $center}
          $more
        octree_q19:
          precision: f64
          mesh: {levels: 1, finest_dx_m: 0.125, band_fine: 3, band: 3, wake: {length: 0.0}}
        """)
        cfg = G.load_case(dir); tri, = G.placed_triangles(cfg)
        st = G.State(G.generate(tri, cfg.mesh; offset=cfg.offset), cfg, Float64); G.initialise_uniform!(st, 1.0, st.scaling.u_lattice, 0.0, 0.0)
        F = zeros(3); M = zeros(3)                                                   # the mean of 50 steps: the force of one step alone flips on a mesh of one level
        for s in 1:200; G.advance!(st; collect=s > 150); s > 150 && (F .+= G.forces_newton(st) ./ 50; M .+= G.moments_newton(st) ./ 50); end
        (drag, lift, side), F, tri = G.coefficients(st, F, G.moments_newton(st))[1:3], F, tri
        q = 0.5 * 1.25 * 10.0^2 * 2.0                                                # dynamic pressure times the reference area
        ground = cfg.mesh.faces[3] == :ground                                        # there the solver's y is up, and its z points to the other side
        @test (drag, lift, side) == (ground ? (F[1] / q, F[2] / q, -F[3] / q) : (F[1] / q, F[3] / q, F[2] / q))
        p = [v for t in tri for v in t]; x0, x1 = extrema(v[1] for v in p); mean(w) = [sum(v[a] for v in w) / length(w) for a in 2:3]
        nose = mean(filter(v -> v[1] < x0 + 0.3, p)) .- mean(filter(v -> v[1] > x1 - 0.3, p))       # the nose against the tail, along y and z
        (; drag, lift, side, nose, F, M)
    end
    flat = (1.0, 1.0, 0.25); standing = (1.0, 0.25, 1.0)
    a = loads(flat, "alpha: 0.0"); @test a.drag > 0 && abs(a.lift) < 1e-9a.drag && abs(a.side) < 1e-9a.drag
    a = loads(flat, "alpha: 12.0"); @test a.nose[2] > 0.1 && 0.1 < a.lift < a.drag && abs(a.side) < 1e-6a.lift
    a = loads(standing, "beta: 12.0"); @test a.nose[1] < -0.1 && 0.1 < -a.side < a.drag && abs(a.lift) < 1e-6abs(a.side)
    # the sign of a moment: about a point moved by d it is less by d x F
    b = loads(standing, "beta: 12.0"; center="[1.25, 0.5, -0.5]"); d = (1.0, 0.5, -0.5); F = a.F
    @test b.F == F
    @test b.M ≈ a.M .- [d[2] * F[3] - d[3] * F[2], d[3] * F[1] - d[1] * F[3], d[1] * F[2] - d[2] * F[1]] rtol = 1e-9
    # a ground case drawn with z up, the body turned in the drawing: it lifts and pushes to the same side as the same drawing away from the ground
    turned(L, alpha, beta) = moved(box(L), (0.0, 0.0, 0.0); alpha, beta); on = "refinement: {symmetric_analysis: ground}"; up = "ground_up_axis: z"
    a = loads(flat, "alpha: 0.0"; tris=turned(flat, 12.0, 0.0)); g = loads(flat, up; tris=turned(flat, 12.0, 0.0), more=on)
    println("   nose up: lift ", a.lift, ", above the ground ", g.lift); @test a.lift > 0.1 && g.lift > 0.1
    a = loads(standing, "beta: 0.0"; tris=turned(standing, 0.0, 12.0)); g = loads(standing, up; tris=turned(standing, 0.0, 12.0), more=on)
    println("   nose to one side: side force ", a.side, ", above the ground ", g.side); @test a.side < -0.1 && g.side < -0.1
end

@testset "the mean of two steps is that of the force, of the moment and of the pull on every triangle" begin
    spec = G.MeshSpec(domain=(32.0, 24.0, 24.0), levels=1, dx_finest=1.0, faces=(:inlet, :outlet, :freestream, :freestream, :freestream, :freestream))
    mesh = G.generate(moved(box((8.0, 8.0, 3.0)), (12.0, 12.0, 12.0); alpha=12.0), spec); cfg = G.test_case_config(spec; nu_lattice=0.02, precision=Float64)
    function run(mean)
        st = G.State(mesh, cfg, Float64); G.initialise_uniform!(st, 1.0, 0.08, 0.0, 0.0); all_ = []
        for s in 1:12; G.advance!(st; collect=true); mean && G.mean_of_two_steps!(st); push!(all_, (copy(st.forces), copy(st.moment), copy(st.tri_force))); end
        return all_
    end
    own, mean = run(false), run(true)
    for i in 1:3; @test mean[12][i] ≈ 0.5 .* (own[11][i] .+ own[12][i]) rtol = 1e-12; @test !isapprox(own[11][i], own[12][i]; rtol=1e-4); end
end

@testset "mass control brings the mass back to its first value" begin
    spec = G.MeshSpec(domain=(16.0, 16.0, 16.0), periodic=(true, true, true), levels=1, dx_finest=1.0)
    st = G.State(G.generate(G.Tri[], spec), G.test_case_config(spec; precision=Float64), Float64)
    G.initialise!(st, p -> (1 + 0.01 * sin(2pi * p[1] / 16), 0.02, 0.01, 0.0)); m = G.total_mass(st); st.mass0 = 1.001m
    u = copy(st.levels[1].u); G.mass_control!(st)
    @test G.total_mass(st) ≈ 1.001m rtol = 1e-12
    G.advance!(st)
    @test G.total_mass(st) ≈ 1.001m rtol = 1e-12
end
rm(SCRATCH; recursive=true, force=true)
