using Test, LinearAlgebra, Random
# Exact sensitivities of a settled flow (sensitivity.jl): the matrix against differences of the solver's own balances, and every derivative against flows settled anew. CPU, about five minutes with 4 threads.
#   julia --startup-file=no --threads=4 --project=solvers/pbcav_s1030/src/pbcav tools/tests/pbcav_sensitivity.jl [part of a set's name: only the sets with it]
const SOLVER = get(ENV, "SOLVER", normpath(joinpath(@__DIR__, "..", "..", "solvers", "pbcav_s1030")))
include(joinpath(SOLVER, "src", "pbcav", "PBCav.jl")); include(joinpath(SOLVER, "src", "pbcav", "sensitivity.jl"))
using .PBCav, .PBCavSensitivity
const P = PBCav; const S = PBCavSensitivity
const FOIL = joinpath(SOLVER, "tools", "naca0012_tmr_sharp_app1201.dat")

"A free-air case on the small sharp mesh (960 cells) or, blunt = true, on a C+H mesh behind an opened trailing edge (5312 cells, the case of pbcav_transition.jl)."
function case(; alpha=4.0, foil=FOIL, blunt=false, kw=Dict{String,String}())
    base = Dict("PB_DOMAIN" => "freeair", "PB_STOP" => "run", "PB_MARCH" => "steady", "PB_FOIL" => foil, "PB_MESH" => "64,40,1e-3,1.30,40,16", "PB_MESH_TE_BASE" => "0",
        "PB_TURBULENCE" => "sst", "PB_SST_TU_INF" => "0.01", "PB_SST_MUT_RATIO" => "10", "PB_DT" => "0.25", "PB_RE" => "6e6", "PB_ALPHA" => string(alpha), "PB_STEADY_TOL" => "1e-6", "PB_TURB_STEADY_TOL" => "1e-7",
        "PB_N_OUTER_MAX" => "40", "PB_VORTEX" => "point", "PB_CPL_AU" => "0.8", "PB_CPL_VISC_NONORTH" => "jacobian", "PB_TURB_OMEGA_BOUND" => "0.2", "PB_TURB_STEP_RELAX" => "0.5")
    if blunt; f = joinpath(mktempdir(), "opened.dat"); p = points(foil)[1:3:end]; n = length(p)
        open(io -> (println(io, "opened"); foreach(i -> println(io, p[i][1], " ", p[i][2] + (2i <= n ? 1 : -1)*0.005*p[i][1]), 1:n)), f, "w")
        merge!(base, Dict("PB_FOIL" => f, "PB_MESH" => "64,48,3e-4,1.25,30,20", "PB_MESH_LE_DS" => "0", "PB_MESH_TE_BASE" => "8", "PB_MESH_TE_DS" => "6.4e-4", "PB_MESH_TE_TOPOLOGY" => "strip", "PB_RE" => "1e6", "PB_CPL_AU" => "0.95", "PB_CPL_RESTART" => "60")); end
    d = merge(base, kw); d["PB_TURBULENCE"] == "sa" && foreach(x -> delete!(d, x), ("PB_SST_TU_INF", "PB_SST_MUT_RATIO", "PB_TURB_OMEGA_BOUND")); k, src = P.read_knobs(d)
    b = P.freeair_blocks(P.cblocks(P.generate_v1(P.mesh_call(k, src)); label="test")); blunt || (b = P.coarsen_blocks(b)[1])
    fs = P.FreeStream(; alpha); m = P.build_faces(b); bc = P.freeair_bcset(m, fs); cfg = P.freeair_config(k); w = P.pbwork(m, bc, cfg); w.turb === nothing || P.set_laminar!(w.turb, m, P.CPU()); (; fs, m, bc, cfg, w, vortex=k["PB_VORTEX"] == :point, blunt)
end
function march(c; kw...)
    st = P.allocate_state(c.m); G = !c.vortex ? 0.0 : c.blunt ? P.lifting_circulation(c.m, c.bc, c.cfg, c.fs; work=c.w) : P.kutta_circulation(c.m, c.bc, c.cfg, c.fs; work=c.w)[1]
    pv = c.vortex ? P.PointVortex(; relax=0.5, every=10, G) : nothing; P.vortex_projection_start!(st, c.m, c.bc, c.cfg, c.fs, G; work=c.w)
    r = P.freeair_steady!(st, c.m, c.bc, c.cfg, c.fs; wall_cap=900.0, vortex=pv, steady_tol=1e-6, turb_steady_tol=1e-7, work=c.w, kw...); C = steady(c); (; st, r, C, q=flow_vector(C, st, c.vortex ? pv.G : 0.0))
end
steady(c) = SteadyCase(c.m, c.bc, c.cfg, c.fs, c.w; vortex=c.vortex)
"A random change of every unknown, each by its own size; the fluxes through walls stay 0, where the upwinding has a kink."
function direction(C, q)
    x = randn(MersenneTwister(1), C.n); m = C.m
    for c in 1:C.nc, s in 4:5; x[S.cell(c, s)] *= q[S.cell(c, s)]; end; for f in 1:C.nf; x[S.face(C, f)] *= hypot(m.Sx[f], m.Sy[f]); end
    for b in 1:C.nb; x[S.bface(C, b)] *= P.is_wall_bc(C.bc.kind[b]) ? 0.0 : m.bSmag[b]; end; x
end
blocks(C) = [1:5:5C.nc, 2:5:5C.nc, 3:5:5C.nc, 4:5:5C.nc, 5:5:5C.nc, 5C.nc+1:5C.nc+C.nf, 5C.nc+C.nf+1:C.n-1, C.n:C.n]
"The matrix against central differences of the balances on ordinary numbers: per kind of balance the largest difference over the largest entry, at the best of three steps (a step may cross a switch)."
function matrix_error(C, E, q)
    x = direction(C, q); Ax = E.A*x; W = S.Store(Float64, C); best = fill(Inf, 8)
    for h in (1e-6, 1e-7, 1e-8); d = (balances(C, W, q .+ h.*x)[1] .- balances(C, W, q .- h.*x)[1])./2h; best = min.(best, [maximum(abs, view(Ax, b) .- view(d, b))/maximum(abs, view(d, b)) for b in blocks(C)]); end
    maximum(best)
end
points(f) = [parse.(Float64, split(replace(l, "," => " "))) for l in readlines(f) if length(split(replace(l, "," => " "))) == 2 && tryparse(Float64, split(replace(l, "," => " "))[1]) !== nothing]
section(change) = (f = joinpath(mktempdir(), "section.dat"); open(io -> (println(io, "section"); foreach(((x, y),) -> println(io, x, " ", y + change(x, y)), points(FOIL))), f, "w"); f)
side(y) = y >= 0 ? 1.0 : -1.0
"The loads of the case settled anew from the flow q, to the last digits: they are divided by small steps."
again(C, q, a=C.fs.alpha) = settle(C, S.Store(S.Dual, C), S.Pattern(C), q, a; goal=1e-13).E.loads
"Largest relative difference of two sets of derivatives, printed."
function off(name, a, d); e = maximum(abs.((a .- d)./d)); println(name, ": ", a, "  settled anew ", d, "  apart ", e); flush(stdout); e; end
moved(c, f, x) = (tr = c.w.turb.tr; g = getfield(tr, f); s0 = g.s; g.s = P.station_of(tr, x, f === :up ? 1 : -1); P.set_laminar!(c.w.turb, c.m, P.CPU()); () -> (g.s = s0; P.set_laminar!(c.w.turb, c.m, P.CPU())))
function by_shape(name, R, make, g; h=1e-7); p, n = map(t -> steady(make(section((x, y) -> t*g(x, y)))), (h, -h)); a = shape_derivative(R, p, n, h)
    foreach(C -> C.w.turb.tr === nothing || (moved(C, :up, R.stations[1]); moved(C, :lo, R.stations[2])), (p, n)); off(name, a, (again(p, R.q) .- again(n, R.q))./2h); end
thickness(x, y) = side(y)*sqrt(max(x, 0.0))*(1 - x); camber(x, y) = 4x*(1 - x); nose(x, y) = side(y)*x*(1 - x)*exp(-(x/0.1)^2); base(x, y) = side(y)*x

wanted(name) = isempty(ARGS) || occursin(ARGS[1], name)
@testset "sensitivities" begin
kinds = [("fully turbulent", false, Dict{String,String}(), (thickness, camber, nose)), ("no vortex", false, Dict("PB_VORTEX" => "none"), ()),
         ("stations and the separation correction", false, Dict("PB_SST_LAMINAR" => "0.33,0.71", "PB_SST_SEPARATION" => "griffin2026"), (thickness, camber, nose)), ("blunt edge, C+H", true, Dict("PB_SST_LAMINAR" => "0.08,0.55"), (camber, base))]
@testset "$name" for (name, blunt, kw, shapes) in filter(k -> wanted(k[1]), kinds)
    c = case(; blunt, kw); s = march(c); @test String(Symbol(s.r.outcome)) == "STEADY"
    C = s.C; q = s.q; pat = S.Pattern(C); L0 = P.airfoil_loads!(P.LoadsWork(c.m), s.st, c.m, c.bc, c.w, c.cfg, c.fs)
    r, l = balances(C, S.Store(Float64, C), q); @test l[1] ≈ L0.CL rtol=1e-9; @test l[2] ≈ L0.CD rtol=1e-8; @test l[3] ≈ L0.CM rtol=1e-8       # the loads are the solver's
    E = linearise(C, S.Store(S.Dual, C), pat, q); @test E.r ≈ r atol=1e-14; @test all(isapprox.(E.loads, l; rtol=1e-12))
    e = matrix_error(C, E, q); println(name, ": matrix against differences ", e); @test e < 1e-6
    R = sensitivities(C, q); println(name, ": balances before each step ", R.record, ", loads moved ", R.moved, ", factorisations ", R.factorisations)
    @test R.record[1] < 1e-5 && R.record[end] < 1e-11 && length(R.record) <= 4; @test R.factorisations == 1; @test all(isapprox.(R.loads, l; rtol=1e-5)); @test all(isapprox.(R.loads .- R.moved, l; atol=1e-12))      # the march's flow was the steady one
    @test off("$name: by the angle", R.by_angle, (again(C, R.q, 4 + 1e-4) .- again(C, R.q, 4 - 1e-4))./2e-4) < 1e-6                       # with stations a step of 0.01 degrees crosses a switch of the scheme
    @test length(R.by_station) == (haskey(kw, "PB_SST_LAMINAR") ? 2 : 0)
    for (i, d) in enumerate(R.by_station); f = (:up, :lo)[i]; x = R.stations[i]; h = 1e-5            # the difference's own error goes with the square of its step (1.3e-7, 3.3e-8, 8.3e-9, 2.0e-9 at 4, 2, 1 and 0.5e-5 behind the blunt edge)
        v = map((h, -h)) do dx; back = moved(c, f, x + dx); y = again(C, R.q); back(); y; end
        @test off("$name: by station $f", d, (v[1] .- v[2])./2h) < 1e-4
    end
    for g in shapes; @test by_shape("$name: by $g", R, foil -> case(; foil, blunt, kw), g) < 1e-5; end
end
wanted("stations that the flow finds") && @testset "stations that the flow finds" begin        # held where they stand, in the cases with the section changed as well, although those start with their own
    kw = Dict("PB_SST_NCRIT" => "9", "PB_RE" => "5e5"); c = case(; kw); s = march(c); @test String(Symbol(s.r.outcome)) == "STEADY"; R = sensitivities(s.C, s.q); println("found at ", R.stations); @test R.stations[1] > 0.05
    fresh = case(; kw); @test P.transition_stations(fresh.w.turb.tr) != R.stations; @test by_shape("stations found: by camber", R, foil -> case(; foil, kw), camber) < 1e-5
end
wanted("a station at the nose") && @testset "a station at the nose" begin                # it can move one way only; compared in the balances, because the flow meets a switch of the scheme after 1e-8 chord here
    c = case(; kw=Dict("PB_SST_LAMINAR" => "0.33,0")); s = march(c); C = s.C; m = linearise(C, S.Store(S.Dual, C), S.Pattern(C), s.q).by_station[2][1]; r0 = balances(C, S.Store(Float64, C), s.q)[1]
    back = moved(c, :lo, 1e-7); r1 = balances(C, S.Store(Float64, C), s.q)[1]; back(); d = (r1 .- r0)./1e-7; println("lower station at the nose: balances up to ", maximum(abs, m), ", apart ", maximum(abs, d .- m)); @test maximum(abs, m) > 0.1; @test maximum(abs, d .- m) < 1e-6*maximum(abs, m)
end
wanted("what is refused") && @testset "what is refused" begin
    @test_throws ArgumentError steady(case(; kw=Dict("PB_TURBULENCE" => "sa"))); c = case(); C = steady(c); @test_throws UndefKeywordError SteadyCase(c.m, c.bc, c.cfg, c.fs, c.w)
    R = (q=zeros(C.n + 1), adjoint=zeros(C.n + 1, 3), stations=(), vortex=true); @test_throws ArgumentError shape_derivative(R, C, C, 1e-7); R = (q=zeros(C.n), adjoint=zeros(C.n, 3), stations=(0.3, 0.7), vortex=true); @test_throws ArgumentError shape_derivative(R, C, C, 1e-7)
    N = steady(case(; kw=Dict("PB_VORTEX" => "none"))); @test_throws ArgumentError flow_vector(N, P.allocate_state(c.m), 0.2); @test_throws ArgumentError shape_derivative(merge(R, (stations=(),)), N, N, 1e-7)
    s = march(case(); max_steps=20); @test_throws ErrorException sensitivities(s.C, s.q)                       # a flow that has not settled
end
end
