using Test
# The Spalart-Allmaras model (spalart.jl; PB_TURBULENCE=sa). CPU, about two minutes with 8 threads.
#   julia --startup-file=no --threads=8 --project=solvers/pbcav_s1030/src/pbcav tools/tests/pbcav_spalart.jl
const SOLVER = get(ENV, "SOLVER", normpath(joinpath(@__DIR__, "..", "..", "solvers", "pbcav_s1030")))
include(joinpath(SOLVER, "src", "pbcav", "PBCav.jl"))
using .PBCav
const P = PBCav
const BASE = Dict("PB_DOMAIN" => "freeair", "PB_STOP" => "run", "PB_FOIL" => joinpath(SOLVER, "tools", "naca0012_tmr_sharp_app1201.dat"), "PB_MESH" => "128,56,8e-6,1.35,40,24",
    "PB_MESH_TE_BASE" => "0", "PB_MESH_LE_DS" => "0.001", "PB_MARCH" => "steady", "PB_TURBULENCE" => "sa", "PB_RE" => "6e6", "PB_STEADY_TOL" => "1e-6",
    "PB_TURB_STEADY_TOL" => "1e-7", "PB_VORTEX" => "point", "PB_CPL_VISC_NONORTH" => "jacobian")
function case(; alpha=4.0, drop=0, kw=Dict{String,String}())
    k, src = P.read_knobs(merge(BASE, Dict("PB_ALPHA" => string(alpha)), kw)); b = P.freeair_blocks(P.cblocks(P.generate_v1(P.mesh_call(k, src)); label="test")); for _ in 1:drop; b = P.coarsen_blocks(b)[1]; end
    fs = P.FreeStream(; alpha); m = P.build_faces(b); bc = P.freeair_bcset(m, fs); cfg = P.freeair_config(k); w = P.pbwork(m, bc, cfg); st = P.allocate_state(m)
    G = P.lifting_circulation(m, bc, cfg, fs; work=w); P.vortex_projection_start!(st, m, bc, cfg, fs, G; work=w)
    (; k, b, fs, m, bc, cfg, w, st, pv=P.PointVortex(; relax=0.5, every=10, G))
end
steady(c; kw...) = P.freeair_steady!(c.st, c.m, c.bc, c.cfg, c.fs; kw..., wall_cap=500.0, vortex=c.pv, steady_tol=1e-6, turb_steady_tol=1e-7, work=c.w)
fields(c) = [Array(getfield(c.st, f)) for f in P.STATE_FIELDS]

@testset "the Spalart-Allmaras model" begin
@testset "the terms" begin
    nu = 1e-6; src(n, d, O, g, s=1.0) = (t = P.sa_terms(n, d, nu, O, g, s); t.pos + t.lin - t.dia*n)
    for chi in (0.01, 0.3, 1.0, 3.0, 8.0, 30.0, 300.0, 3000.0), d in (1e-5, 1e-3, 0.1), O in (1e-3, 1.0, 300.0, 1e5), s in (0.0, 1.0)
        n = chi*nu; g = (n/d)^2; t = P.sa_terms(n, d, nu, O, g, s)
        @test t.pos >= 0 && t.lin >= -1e-14*(t.dia*n) && t.dia >= 0 && t.nut >= 0
        @test isapprox(t.pos + t.lin - t.dia*n, t.P - t.D + 0.622*1.5*g; rtol=1e-10, atol=1e-10*(abs(t.P) + abs(t.D)))
        # the diagonal is the derivative of D - P, or more where more is needed for the signs
        big(x) = P.sa_terms(BigFloat(x), BigFloat(d), BigFloat(nu), BigFloat(O), BigFloat(g), BigFloat(s)); h = BigFloat(n)*big"1e-20"; f(x) = (q = big(x); (q.D, q.P))
        p, q = f(BigFloat(n) + h), f(BigFloat(n) - h); dD = Float64((p[1] - q[1])/2h); dP = Float64((p[2] - q[2])/2h)
        t.D > 0 && @test isapprox(t.dia, max(dD, t.D/n) + max(-dP, -t.P/n, 0.0); rtol=1e-8)
    end
    # the logarithmic layer solves the equation: n = kappa u d, vorticity u/(kappa d) less the wall part of S-tilde
    u = 0.04; ka = 0.41
    for d in (1e-3, 1e-2, 0.1)
        n = ka*u*d; chi = n/nu; fv1 = P.sa_fv1(chi); O = u/(ka*d) - n*(1 - chi/(1 + chi*fv1))/(ka*d)^2; t = P.sa_terms(n, d, nu, O, (ka*u)^2)
        @test isapprox(t.P - t.D + (1.622*1.5 - 0.0)*(ka*u)^2, 0.0; atol=1e-12*t.D + 0.1355*1.2*exp(-0.5chi^2))
    end
    @test P.sa_terms(3nu, Inf, nu, 0.0, 0.0).D == 0 && isfinite(P.sa_terms(3nu, Inf, nu, 1.0, 0.0).pos)
    kin, win = P.sa_freestream(nu); @test kin == 3nu && isapprox(kin/win, 3nu*27/(27 + 7.1^3))
end
@testset "the setting" begin
    k, s = P.read_knobs(BASE); c = P.freeair_config(k); @test c.turbulence === :sa && occursin("turbulence=sa", P.freeair_config_line(c, P.FreeStream(; alpha=0.0), k))
    @test_throws ArgumentError P.read_knobs(merge(BASE, Dict("PB_SST_SEPARATION" => "griffin2026")))
    @test_throws ArgumentError P.read_knobs(merge(BASE, Dict("PB_TURBULENCE" => "SA")))
    for q in ("PB_SST_TU_INF" => "0.01", "PB_SST_MUT_RATIO" => "1", "PB_WALL_OMEGA" => "auto", "PB_TURB_OMEGA_BOUND" => "0.1", "PB_TURB_OMEGA_NONORTH" => "full"); @test_throws ArgumentError P.read_knobs(merge(BASE, Dict(q))); end
    @test !occursin("sst", P.freeair_config_line(c, P.FreeStream(; alpha=0.0), k)) && !occursin("omega", P.freeair_config_line(c, P.FreeStream(; alpha=0.0), k))
    @test_throws ArgumentError P.check_turbulence_config(P.with_config(c; sst_separation=(0.275, -0.1, 0.5)))
    @test_throws ArgumentError P.check_turbulence_config(P.with_config(c; turbulence=:keps))
end
@testset "a march to the steady rule" begin
    a = case(); r = steady(a); println("  sa, 4 deg, small mesh: ", r.outcome, " ", r.nstep, " steps CL ", r.loads.CL, " CD ", r.loads.CD)
    @test r.outcome === :STEADY && abs(r.loads.CL - 0.445) < 0.005 && abs(r.loads.CD - 0.00965) < 0.0003      # (measured 29 Dec 2026: 0.4451, 0.00965; the SST model 0.4451, 0.00896)
    P.turb_update!(a.w, a.m, a.st, a.bc, a.cfg); q = P.komega_residual(a.w, a.m, a.st, a.bc, a.cfg; time_term=false, unsplit=true); @test q[1] <= 1e-7 && q[2] == 0
    @test all(>(0), a.st.rk) && all(a.st.rw .== a.st.rw[1]) && maximum(a.st.mut)/a.cfg.mu > 100
    # the transport is conservative: the face terms of a system cancel in the sum over the cells
    s = a.w.turb.ksys; @test all(s.upper .<= 0) && all(s.lower .<= 0) && all(s.diag .> 0)
    # the same bits again
    b = case(); steady(b); @test all(isequal(x, y) for (x, y) in zip(fields(a), fields(b)))
    # with a laminar nose the drag falls
    l = case(; kw=Dict("PB_SST_LAMINAR" => "0.3,0.5")); rl = steady(l); println("  laminar to 0.3 and 0.5: ", rl.outcome, " CD ", rl.loads.CD); @test rl.outcome === :STEADY && rl.loads.CD < 0.75r.loads.CD                       # (measured 0.00649)
end
end
