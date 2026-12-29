using Test
# Several elements: outlines, the mixed mesh, its pressure solver, the sweep of angles (mesh_triangles.jl, mesh_elements.jl, mesh_hybrid.jl, linsolve_amg.jl, elements.jl). CPU, about three minutes with 8 threads:
# the sweep takes 60 steps an angle; with FULL=1 it goes on to the steady rule (about seven minutes more).
#   julia --startup-file=no --threads=8 --project=solvers/pbcav_s1030/src/pbcav tools/tests/pbcav_elements.jl
using LinearAlgebra
const SOLVER = get(ENV, "SOLVER", normpath(joinpath(@__DIR__, "..", "..", "solvers", "pbcav_s1030")))
include(joinpath(SOLVER, "src", "pbcav", "PBCav.jl"))
using .PBCav
const P = PBCav
const E = P.ElementMesh
const T = P.Triangles
area(X, Y) = sum(X[i]*Y[mod1(i + 1, end)] - X[mod1(i + 1, end)]*Y[i] for i in eachindex(X))/2
"A NACA four-digit section of chord c, from the lower corner of its thick trailing edge round the nose to the upper one."
function naca(m, p, t, c; n=60)
    x = [(1 - cospi(k/n))/2 for k in 0:n]; yt = [5t*(0.2969sqrt(s) - 0.1260s - 0.3516s^2 + 0.2843s^3 - 0.1015s^4) for s in x]
    yc = [m == 0 ? 0.0 : s < p ? m/p^2*(2p*s - s^2) : m/(1 - p)^2*(1 - 2p + 2p*s - s^2) for s in x]
    c .* [reverse(x); x[2:end]], c .* [reverse(yc .- yt); (yc .+ yt)[2:end]]
end
const MAIN = P.element_outline(naca(0.02, 0.4, 0.12, 1.0)...; tol=2e-5)
const FLAP = P.element_outline(naca(0.0, 0.4, 0.12, 0.3)...; tol=2e-5)
two(deg; gap=0.02, overlap=0.01) = [MAIN, P.in_slot(FLAP, P.trailing_edge(MAIN), deg, gap, overlap)]
const SLAT = P.element_outline(naca(0.08, 0.4, 0.12, 0.15)...; tol=2e-5)
three(turn; gap=0.015, overlap=0.01) = [P.ahead_of(SLAT, MAIN, turn, gap, overlap); two(30.0)]

@testset "several elements: triangles" begin
    ring(n, r, s) = [(r*cos(s*2pi*k/n), r*sin(s*2pi*k/n)) for k in 0:n-1]; loops = [ring(40, 1.0, -1), ring(24, 6.0, 1)]; h(x, y) = 0.15 + 0.25(hypot(x, y) - 1)
    x, y, tri, nb, ids = T.triangle_mesh(loops, h)
    @test all(T.orient(x[a], y[a], x[b], y[b], x[c], y[c]) > 0 for (a, b, c) in tri)
    P0 = reduce(vcat, loops); @test all(x[ids[k]] == P0[k][1] && y[ids[k]] == P0[k][2] for k in eachindex(P0))
    @test isapprox(sum(T.orient(x[a], y[a], x[b], y[b], x[c], y[c]) for (a, b, c) in tri)/2, sum(area(first.(l), last.(l)) for l in loops); rtol=1e-12)
    n = Dict{NTuple{2,Int},Int}(); for t in tri, s in 1:3; e = T.ek(t[s], t[mod1(s + 1, 3)]); n[e] = get(n, e, 0) + 1; end
    rim = Set{NTuple{2,Int}}(); o = 0; for l in loops; for k in eachindex(l); push!(rim, T.ek(ids[o+k], ids[o+mod1(k + 1, length(l))])); end; o += length(l); end
    @test all(v == (e in rim ? 1 : 2) for (e, v) in n) && all(e -> haskey(n, e), rim)                                       # conforming, the boundary's edges kept
    ang(a, b, c) = acosd(clamp(((x[b] - x[a])*(x[c] - x[a]) + (y[b] - y[a])*(y[c] - y[a]))/(hypot(x[b] - x[a], y[b] - y[a])*hypot(x[c] - x[a], y[c] - y[a])), -1, 1))
    small = minimum(min(ang(a, b, c), ang(b, c, a), ang(c, a, b)) for (a, b, c) in tri); @test small > 25
    @test T.triangle_mesh(loops, h)[1:3] == (x, y, tri)
    # an edge that the first triangulation does not have is recovered: a narrow slit between two rows of points
    slit = [(-2.0, 0.0), (0.0, 0.02), (2.0, 0.0), (0.0, -0.02)]; box = [(-3.0, -3.0), (3.0, -3.0), (3.0, 3.0), (-3.0, 3.0)]
    x, y, tri, nb, ids = T.triangle_mesh([slit, box], (x, y) -> 1.0); @test isapprox(sum(T.orient(x[a], y[a], x[b], y[b], x[c], y[c]) for (a, b, c) in tri)/2, 36 - 0.08; rtol=1e-12)
    # edges across random points, which the triangulation of the points does not have: recovered by swaps, no triangle turned over, the area kept
    u = 1; rnd() = (u = mod(1103515245u + 12345, 2^31); u/2^31); missing_ = 0
    for n in (4, 12, 40), _ in 1:60
        t = T.Triangulation([-300.0; 300.0; 0.0], [-300.0; -300.0; 300.0], [(1, 2, 3)], [(0, 0, 0)], trues(1), Set{NTuple{2,Int}}(), 1)
        for p in [[(0.0, 0.0), (10.0, 0.0)]; [(10rnd(), (4rnd() - 2)*rnd()) for _ in 1:n]]; T.insert_point!(t, p...); end
        missing_ += T._crossing(t, 4, 5) !== nothing; T.recover!(t, [(4, 5)]); live = findall(t.live)
        (T._crossing(t, 4, 5) === nothing && all(k -> T.ori(t, t.v[k]...) > 0, live) && isapprox(sum(k -> T.ori(t, t.v[k]...), live), 360_000.0; rtol=1e-12)) || (@test false; break)
    end
    @test missing_ > 100
    @test_throws ErrorException T.triangle_mesh([[(-1.0, 0.0), (0.0, 1.0), (1.0, 0.0), (0.0, -1.0)], [(-0.5, 0.0), (0.5, 1.5), (2.0, 0.0), (0.5, -1.5)], box], (x, y) -> 1.0)      # loops that cross
    # the signs of the two tests where Float64 alone cannot decide
    e = 2.0^-52; @test T.orient(0.5, 0.5, 12.0, 12.0, 24.0, 24.0) == 0 && T.orient(0.5 + e/2, 0.5, 12.0, 12.0, 24.0, 24.0) < 0 && T.orient(0.5, 0.5 + e/2, 12.0, 12.0, 24.0, 24.0) > 0
    @test T.incircle(1.0, 0.0, 0.0, 1.0, -1.0, 0.0, 0.0, -1.0) == 0 && T.incircle(1.0, 0.0, 0.0, 1.0, -1.0, 0.0, 0.0, -1.0 + e) > 0 && T.incircle(1.0, 0.0, 0.0, 1.0, -1.0, 0.0, 0.0, -1.0 - 2e) < 0
end
@testset "several elements: outlines and slots" begin
    x, y = naca(0.02, 0.4, 0.12, 1.0); S = MAIN.s[end]; pol = E.polygon(MAIN)
    off = [minimum(hypot(p[1] - q[1], p[2] - q[2]) for q in E.polygon(MAIN; n=40000)) for p in zip(x, y)]; @test sqrt(sum(abs2, off)/length(off)) < 2.1e-5 && maximum(off) < 1.2e-4      # the tolerance; a point at the nose is furthest off
    @test all(isapprox.(E.at(MAIN, 0.0), (x[1], y[1]); atol=1e-14)) && all(isapprox.(E.at(MAIN, S), (x[end], y[end]); atol=1e-14)) && P.trailing_edge(MAIN) == E.at(MAIN, 0.0)
    for s in (0.1S, 0.3S, 0.52S, 0.8S)                                                                                      # normal and curvature against differences along the arc
        d = 1e-3; n, k = E.frame(MAIN, s); a = E.at(MAIN, s - d); b = E.at(MAIN, s); c = E.at(MAIN, s + d); t = ((c[1] - a[1])/2d, (c[2] - a[2])/2d)
        @test abs(n[1]*t[1] + n[2]*t[2]) < 2e-3 && isapprox(-((c[1] - 2b[1] + a[1])*n[1] + (c[2] - 2b[2] + a[2])*n[2])/d^2, k; atol=0.02 + 0.05abs(k))
        @test !(minimum(hypot(b[1] + 0.01n[1] - q[1], b[2] + 0.01n[2] - q[2]) for q in pol) < 0.0099)                     # outwards
    end
    for (deg, gap, ov) in ((0.0, 0.02, 0.0), (30.0, 0.02, 0.01), (45.0, 0.013, -0.005), (20.0, 0.005, 0.02))
        f = P.in_slot(FLAP, P.trailing_edge(MAIN), deg, gap, ov); q = E.polygon(f); te = P.trailing_edge(MAIN)
        @test isapprox(minimum(hypot(p[1] - te[1], p[2] - te[2]) for p in q), gap; atol=1e-9) && isapprox(te[1] - minimum(first, q), ov; atol=1e-12) && f.s === FLAP.s
        a = E.at(FLAP, 0.3FLAP.s[end]); b = E.at(FLAP, 0.7FLAP.s[end]); c = E.at(f, 0.3f.s[end]); d = E.at(f, 0.7f.s[end]); turn = atand(b[2] - a[2], b[1] - a[1]) - atand(d[2] - c[2], d[1] - c[1])
        @test isapprox(mod(turn + 180, 360) - 180, deg; atol=1e-9)
    end
    for (turn, gap, ov) in ((0.0, 0.02, 0.02), (15.0, 0.015, 0.015), (30.0, 0.02, 0.0), (20.0, 0.02, -0.01))
        s = P.ahead_of(SLAT, MAIN, turn, gap, ov); te = P.trailing_edge(s); near = argmin(p -> hypot(p[1] - te[1], p[2] - te[2]), pol)
        @test isapprox(hypot(near[1] - te[1], near[2] - te[2]), gap; atol=1e-9) && isapprox(te[1] - minimum(first, pol), ov; atol=1e-12) && te[2] > near[2]
    end
    # the strip behind a slat, and behind a main element whose flap begins behind its edge, keeps clear of the element behind
    for (o, behind) in ([(P.ahead_of(SLAT, MAIN, t, g, 0.01), MAIN) for t in (-10.0, 0.0, 15.0, 30.0) for g in (0.008, 0.02)]..., Tuple(two(20.0; overlap=-0.018)))
        q = E.polygon(behind); d(p) = minimum(hypot(p[1] - a[1], p[2] - a[2]) for a in q); f = E.path_along(o, q, 0.12); gap = d(f(0.0)[1])
        @test minimum(d(f(s)[1]) for s in range(0, 0.12; length=60)) > 0.55gap
        @test all(s -> (a = f(s)[1]; b = f(s + 1e-3)[1]; e = f(s)[2]; isapprox(hypot(b[1] - a[1], b[2] - a[2]), 1e-3; rtol=0.02) && abs((b[1] - a[1])*e[2] - (b[2] - a[2])*e[1]) < 2e-4), range(0, 0.118; length=60))
    end
    @test_throws ArgumentError P.ahead_of(SLAT, MAIN, 10.0, 0.01, -0.02)
    @test_throws ArgumentError P.in_slot(FLAP, P.trailing_edge(MAIN), 20.0, 0.01, -0.015)                                   # the nose lies farther behind than the gap
    @test_throws ArgumentError P.elements_mesh(reverse(two(20.0)); fine=0.5)                                                # back to front
    @test_throws ArgumentError P.elements_mesh([MAIN, E.placed(P.element_outline(naca(0.0, 0.4, 0.12, 0.1)...; tol=2e-5), 0.0, 0.3, 0.02)]; fine=0.5)      # one in the other
    @test_throws ArgumentError E.element_blocks(two(20.0); fine=0.5, settings=[(; ns=13), (;)])
    @test_throws ArgumentError E.element_blocks(two(20.0); fine=0.1)                                                        # so few rows would grow more than threefold each
    @test_throws ArgumentError P.element_outline(reverse(x), reverse(y))
    @test_throws ArgumentError P.element_outline(x, -y)
    @test_throws ArgumentError P.element_outline([x[1]; x], [y[1]; y])
    @test_throws ArgumentError P.element_outline(x[1:4], y[1:4])
    @test_throws ArgumentError P.in_slot(FLAP, P.trailing_edge(MAIN), 30.0, -0.01, 0.01)
    @test_throws ArgumentError P.elements_mesh(two(30.0; gap=0.001))
end

const B = P.elements_mesh(two(20.0); fine=0.5, R=20.0)
const M = P.build_faces(B)
@testset "several elements: the mesh" begin
    @test length(B.c) == 2 && all(c -> c.NS > 0 && c.NIs == c.NIW, B.c) && P.is_hybrid(M) && all(>(0), M.vol) && maximum(M.theta) < 65
    # it fills the space between the outlines and the far polygon: the wall's nodes round each element with its base
    body = sum(c -> (f = c.NIW+1:c.NIW+c.NIF+1; -area(c.X[f, 1], c.Y[f, 1])), B.c); n = length(B.far); @test isapprox(sum(M.vol), n*400/2*sinpi(2/n) - body; rtol=1e-9)
    # every cell is closed: the flux of a uniform stream through its four sides cancels
    s = zeros(M.nc); c = zeros(M.nc); for f in 1:M.nf; F = M.Sx[f] + 0.3M.Sy[f]; a = M.own[f]; b = M.nei[f]; s[a] += F; s[b] -= F; c[a] += abs(F); c[b] += abs(F); end
    for q in 1:M.nb; F = M.bSx[q] + 0.3M.bSy[q]; a = M.bown[q]; s[a] += F; c[a] += abs(F); end; @test maximum(abs.(s) ./ c) < 1e-9
    # the wall's nodes lie on the outlines, both corners of each thick edge among them, and the first row has the height asked for
    for (o, c) in zip(two(20.0), B.c)
        f = c.NIW+1:c.NIW+c.NIF+1; S = o.s[end]; d = [minimum(hypot(c.X[i, 1] - q[1], c.Y[i, 1] - q[2]) for q in E.polygon(o)) for i in f]
        @test maximum(d) < 2S/4000 && all(isapprox.((c.X[f[1], 1], c.Y[f[1], 1]), E.at(o, 0.0); atol=1e-14)) && all(isapprox.((c.X[f[end], 1], c.Y[f[end], 1]), E.at(o, S); atol=1e-14))
        high(i) = (tx = c.X[i+1, 1] - c.X[i-1, 1]; ty = c.Y[i+1, 1] - c.Y[i-1, 1]; ((c.X[i, 2] - c.X[i, 1])*-ty + (c.Y[i, 2] - c.Y[i, 1])*tx)/hypot(tx, ty)); @test all(i -> isapprox(high(i), 7e-6; rtol=0.02), f[2:end-1])
    end
    @test P.elements_mesh(two(20.0); fine=0.5, R=20.0).hashes == B.hashes
    # three elements
    b = P.elements_mesh(three(15.0); fine=0.5, R=20.0); m = P.build_faces(b); body = sum(c -> (f = c.NIW+1:c.NIW+c.NIF+1; -area(c.X[f, 1], c.Y[f, 1])), b.c); n = length(b.far)
    @test length(b.c) == 3 && all(>(0), m.vol) && isapprox(sum(m.vol), n*400/2*sinpi(2/n) - body; rtol=1e-9) && maximum(m.theta) < 85 && count(>(70), m.theta) < 40
    println("  three elements: ", m.nc, " cells, steepest face ", round(maximum(m.theta); digits=1), " deg, ", count(>(70), m.theta), " beyond 70")
    # the settings of one element can be changed
    q = E.element_blocks(two(20.0); fine=0.5, settings=[(;), (rows=20, ns=8)]); @test size(q[2].X, 2) == 21 && size(q[2].Xs, 2) == 9 && size(q[1].X, 2) == 25
end

function laplace(m, g)
    s = P.FaceSystem(m); for f in 1:m.nf; a = Int(m.own[f]); b = Int(m.nei[f]); k = m.fa[f]*g((m.xc[a] + m.xc[b])/2, (m.yc[a] + m.yc[b])/2); s.upper[f] = -k; s.lower[f] = -k; s.diag[a] += k; s.diag[b] += k; end
    for q in m.dirichlet; c = Int(m.bown[q]); s.diag[c] += m.ba[q]*g(m.xc[c], m.yc[c]); end; s
end
function pcg(h, s, m)
    A = P.facesys_hcsr(s, m); r = [sinpi(7m.xc[c])*m.vol[c] for c in 1:m.nc]; z = zero(r); P.mg_vcycle!(z, h, r); p = copy(z); rz = dot(r, z); n = 0; r0 = norm(r)
    while norm(r) > 1e-8r0 && n < 100; Ap = P.hmatvec(A, p); a = rz/dot(p, Ap); r .-= a .* Ap; P.mg_vcycle!(z, h, r); rn = dot(r, z); p .= z .+ (rn/rz) .* p; rz = rn; n += 1; end; n
end
@testset "several elements: the pressure solver" begin
    rel(a, b) = maximum(abs, a .- b)/maximum(abs, b); s1 = laplace(M, (x, y) -> 1.0); s2 = laplace(M, (x, y) -> 1 + 0.9sin(3x)*cos(5y)); h = P.build_pressure_mg(s1, M; plan=true)
    n1 = pcg(h, s1, M); P.mg_refresh!(h, s2); n2 = pcg(h, s2, M); n3 = pcg(P.build_pressure_mg(s2, M), s2, M); println("  iterations: ", n1, "; other couplings, refreshed ", n2, ", built anew ", n3)
    @test n1 <= 25 && n2 <= 25 && n3 <= 25
    # the refreshed operators are the products with the kept interpolation, and the coarsest inverse is that of the last
    A = P.facesys_hcsr(s2, M)
    for (k, L) in enumerate(h.levels)
        @test rel(Array(L.val), A.val) < 1e-12
        L.coarse === :dense && (@test opnorm(Matrix(L.Minv)*P.hdense(A) - I, 1) < 1e-8; break)
        p = P.HCSR(L.n, h.levels[k+1].n, Int.(L.Pptr), Int.(L.Pcol), Array(L.Pval)); A = P.hsym_drop(P.hmul(P.hmul(P.htranspose(p), A), p))
    end
end

const FULL = get(ENV, "FULL", "0") == "1"
const KNOBS = Dict("PB_DOMAIN" => "freeair", "PB_STOP" => "run", "PB_FOIL" => joinpath(SOLVER, "tools", "naca0012_tmr_sharp_app1201.dat"), "PB_MARCH" => "steady", "PB_TURBULENCE" => "sst", "PB_RE" => "2e6",
    "PB_STEADY_TOL" => "1e-6", "PB_TURB_STEADY_TOL" => "1e-7", "PB_VORTEX" => "point", "PB_CPL_VISC_NONORTH" => "jacobian", "PB_WALL_CAP" => "300")
knobs(kw...) = P.read_knobs(merge(KNOBS, Dict{String,String}(kw...)))[1]
@testset "several elements: the sweep" begin
    @test_throws ArgumentError P.elements_sweep(B, knobs(), Float64[])
    @test_throws ArgumentError P.elements_sweep(B, knobs("PB_MARCH" => "time"), [0.0])
    @test_throws ArgumentError P.elements_sweep(B, knobs("PB_SST_NCRIT" => "9"), [0.0])                                # transition: one section only so far
    seen = Any[]; r = P.elements_sweep(B, knobs("PB_MAX_STEPS" => FULL ? "400" : "60"), [0.0, 4.0]; on_point=(p, s) -> push!(seen, (p.alpha, s.fs.alpha, P.surface_distribution(s.lw, s.mesh, s.fs))))
    for q in r; println("  ", q.alpha, " deg: ", q.outcome, " ", q.nstep, " steps from the ", q.start, " flow, ", round(q.wall; digits=1), " s, CL ", q.loads.CL, " CD ", q.loads.CD, "; elements CL ", [e.CL for e in q.elements]); end
    @test length(r) == 2 && all(q -> q.outcome === (FULL ? :STEADY : :REACHED), r) && [q.start for q in r] == [:potential, :previous] && [s[1] for s in seen] == [0.0, 4.0] == [s[2] for s in seen]
    for q in r, f in (:CL, :CD, :CDp, :CM); @test isapprox(sum(getfield(e, f) for e in q.elements), getfield(q.loads, f); atol=1e-12); end
    @test length(seen[1][3].x) == length(M.foil) + length(M.base) && 1.2 < r[1].loads.CL < 2.0 && r[2].loads.CL > r[1].loads.CL + 0.2
    FULL && @test isapprox(2r[1].G, r[1].loads.CL; rtol=1e-4)
    # a march that diverges leaves no flow behind: the angle is begun again from the potential flow, and when that fails too the next angle does not start from it
    seen = Float64[]; bad = P.SteadyOptions(; blowup=1e-9, max_restarts=0); s = P.elements_sweep(B, knobs("PB_MAX_STEPS" => "3"), [0.0, 4.0]; opt=bad, on_point=(p, _) -> push!(seen, p.alpha))
    @test length(s) == 2 && all(q -> q.outcome === :NOT_REACHED && q.start === :potential, s) && isempty(seen)
    calls = Symbol[]; march(good) = s -> (push!(calls, s); (; failed=!(s in good), start=s))
    for (good, starts, want, made) in (((:potential,), (:previous, :potential), (:potential, false), [:previous, :potential]), ((:previous, :potential), (:previous, :potential), (:previous, false), [:previous]),
                                       ((), (:previous, :potential), (:potential, true), [:previous, :potential]), ((), (:potential,), (:potential, true), [:potential]))
        empty!(calls); a = P._first_that_holds(march(good), starts); @test (a.start, a.failed) == want && calls == made
    end
end
