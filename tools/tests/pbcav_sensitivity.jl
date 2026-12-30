using Test, LinearAlgebra, Random
# Exact sensitivities of a settled flow (sensitivity.jl): the matrix against differences of the solver's own balances, and every derivative against flows settled anew. CPU, about ten minutes with 4 threads.
#   julia --startup-file=no --threads=4 --project=solvers/pbcav_s1030/src/pbcav tools/tests/pbcav_sensitivity.jl
const SOLVER = get(ENV, "SOLVER", normpath(joinpath(@__DIR__, "..", "..", "solvers", "pbcav_s1030")))
include(joinpath(SOLVER, "src", "pbcav", "PBCav.jl")); include(joinpath(SOLVER, "src", "pbcav", "sensitivity.jl"))
using .PBCav, .PBCavSensitivity
const P = PBCav; const S = PBCavSensitivity
const FOIL = joinpath(SOLVER, "tools", "naca0012_tmr_sharp_app1201.dat")

"A free-air case on the small mesh: 960 cells."
function case(; alpha=4.0, foil=FOIL, kw=Dict{String,String}())
    k, src = P.read_knobs(merge(Dict("PB_DOMAIN" => "freeair", "PB_STOP" => "run", "PB_MARCH" => "steady", "PB_FOIL" => foil, "PB_MESH" => "64,40,1e-3,1.30,40,16", "PB_MESH_TE_BASE" => "0",
        "PB_TURBULENCE" => "sst", "PB_SST_TU_INF" => "0.01", "PB_SST_MUT_RATIO" => "10", "PB_DT" => "0.25", "PB_RE" => "6e6", "PB_ALPHA" => string(alpha), "PB_STEADY_TOL" => "1e-6", "PB_TURB_STEADY_TOL" => "1e-7",
        "PB_N_OUTER_MAX" => "40", "PB_VORTEX" => "point", "PB_CPL_AU" => "0.8", "PB_CPL_VISC_NONORTH" => "jacobian", "PB_TURB_OMEGA_BOUND" => "0.2", "PB_TURB_STEP_RELAX" => "0.5"), kw) |> d -> get(d, "PB_TURBULENCE", "") == "sa" ? filter(p -> !(p.first in ("PB_SST_TU_INF", "PB_SST_MUT_RATIO", "PB_TURB_OMEGA_BOUND")), d) : d)
    b = P.coarsen_blocks(P.freeair_blocks(P.cblocks(P.generate_v1(P.mesh_call(k, src)); label="test")))[1]
    fs = P.FreeStream(; alpha); m = P.build_faces(b); bc = P.freeair_bcset(m, fs); cfg = P.freeair_config(k); w = P.pbwork(m, bc, cfg); w.turb === nothing || P.set_laminar!(w.turb, m, P.CPU()); (; fs, m, bc, cfg, w)
end
function march(c)
    st = P.allocate_state(c.m); G, _, _ = P.kutta_circulation(c.m, c.bc, c.cfg, c.fs; work=c.w); pv = P.PointVortex(; relax=0.5, every=10, G); P.vortex_projection_start!(st, c.m, c.bc, c.cfg, c.fs, G; work=c.w)
    r = P.freeair_steady!(st, c.m, c.bc, c.cfg, c.fs; wall_cap=900.0, vortex=pv, steady_tol=1e-6, turb_steady_tol=1e-7, work=c.w); (; st, G=pv.G, r)
end
steady(c) = SteadyCase(c.m, c.bc, c.cfg, c.fs, c.w)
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
section(change) = (r = [parse.(Float64, split(replace(l, "," => " "))) for l in readlines(FOIL) if length(split(replace(l, "," => " "))) == 2 && tryparse(Float64, split(replace(l, "," => " "))[1]) !== nothing];
    f = joinpath(mktempdir(), "section.dat"); open(io -> (println(io, "section"); foreach(((x, y),) -> println(io, x, " ", y + change(x, y)), r)), f, "w"); f)

@testset "sensitivities" begin
kinds = [("fully turbulent", Dict{String,String}()), ("stations and the separation correction", Dict("PB_SST_LAMINAR" => "0.33,0.71", "PB_SST_SEPARATION" => "griffin2026"))]
@testset "$name" for (name, kw) in kinds
    c = case(; kw); s = march(c); @test s.r.outcome === :STEADY || String(s.r.outcome) == "STEADY"
    C = steady(c); q = flow_vector(C, s.st, s.G); pat = S.Pattern(C); L0 = P.airfoil_loads!(P.LoadsWork(c.m), s.st, c.m, c.bc, c.w, c.cfg, c.fs)
    r, l = balances(C, S.Store(Float64, C), q); @test l[1] ≈ L0.CL rtol=1e-9; @test l[2] ≈ L0.CD rtol=1e-8; @test l[3] ≈ L0.CM rtol=1e-8       # the loads are the solver's
    E = linearise(C, S.Store(S.Dual, C), pat, q); @test E.r ≈ r atol=1e-14; @test all(isapprox.(E.loads, l; rtol=1e-12))
    e = matrix_error(C, E, q); println(name, ": matrix against differences ", e); @test e < 1e-6
    R = sensitivities(C, q); println(name, ": balances before each step ", R.record); @test R.record[1] < 1e-5 && R.record[end] < 1e-11 && length(R.record) <= 4
    @test all(isapprox.(R.loads, l; rtol=1e-5))                                                         # the march's flow was the steady one
    again(C, a=C.fs.alpha) = settle(C, S.Store(S.Dual, C), S.Pattern(C), R.q, a).E.loads
    d = (again(C, 4 + 1e-4) .- again(C, 4 - 1e-4))./2e-4                                               # with the stations a step of 0.01 degrees crosses a switch of the scheme
    println(name, ": by the angle ", R.by_angle, "  settled anew ", d); @test all(isapprox.(R.by_angle, d; rtol=1e-6))
    if isempty(kw); @test isempty(R.by_station)
    else
        @test length(R.by_station) == 2; tr = c.w.turb.tr; h = 1e-4
        for (i, f) in enumerate((:up, :lo))
            g = getfield(tr, f); s0 = g.s; x0 = P.transition_stations(tr)[i]
            at(dx) = (g.s = P.station_of(tr, x0 + dx, i == 1 ? 1 : -1); P.set_laminar!(c.w.turb, c.m, P.CPU()); v = again(steady(c)); g.s = s0; P.set_laminar!(c.w.turb, c.m, P.CPU()); v)
            d = (at(h) .- at(-h))./2h; println(name, ": by station ", f, " ", R.by_station[i], "  settled anew ", d); @test all(isapprox.(R.by_station[i], d; rtol=1e-3))
        end
    end
    side(y) = y >= 0 ? 1.0 : -1.0; h = 1e-5
    for (nm, g) in (("thickness", (x, y) -> side(y)*sqrt(max(x, 0.0))*(1 - x)), ("camber", (x, y) -> 4x*(1 - x)), ("nose", (x, y) -> side(y)*x*(1 - x)*exp(-(x/0.1)^2)))
        p, n = map(t -> steady(case(; foil=section((x, y) -> t*g(x, y)), kw)), (h, -h)); a = shape_derivative(R, p, n, h); d = (again(p) .- again(n))./2h
        println(name, ": by ", nm, " ", a, "  settled anew ", d); @test all(isapprox.(a, d; rtol=1e-3))
    end
end
@testset "what is refused" begin
    c = case(; kw=Dict("PB_TURBULENCE" => "sa")); @test_throws ArgumentError steady(c)
    c = case(); C = steady(c); R = (q=zeros(C.n + 1), adjoint=zeros(C.n + 1, 3)); @test_throws ArgumentError shape_derivative(R, C, C, 1e-5)
end
end
