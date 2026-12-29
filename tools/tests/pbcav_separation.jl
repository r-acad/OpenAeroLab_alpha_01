using Test
# The separation correction of the SST model (turbulence.jl; PB_SST_SEPARATION). CPU, about two minutes with 8 threads.
#   julia --startup-file=no --threads=8 --project=solvers/pbcav_s1030/src/pbcav tools/tests/pbcav_separation.jl
const SOLVER = get(ENV, "SOLVER", normpath(joinpath(@__DIR__, "..", "..", "solvers", "pbcav_s1030")))
include(joinpath(SOLVER, "src", "pbcav", "PBCav.jl"))
using .PBCav
const P = PBCav
const BASE = Dict("PB_DOMAIN" => "freeair", "PB_STOP" => "run", "PB_FOIL" => joinpath(SOLVER, "tools", "naca0012_tmr_sharp_app1201.dat"), "PB_MESH" => "64,40,1e-3,1.30,40,16",
    "PB_MESH_TE_BASE" => "0", "PB_MARCH" => "steady", "PB_TURBULENCE" => "sst", "PB_SST_TU_INF" => "0.01", "PB_SST_MUT_RATIO" => "10", "PB_RE" => "6e6", "PB_STEADY_TOL" => "1e-6",
    "PB_TURB_STEADY_TOL" => "1e-7", "PB_VORTEX" => "point", "PB_CPL_VISC_NONORTH" => "jacobian", "PB_TURB_OMEGA_BOUND" => "0.2")
function case(; alpha=4.0, drop=0, kw=Dict{String,String}())
    k, src = P.read_knobs(merge(BASE, Dict("PB_ALPHA" => string(alpha)), kw)); b = P.freeair_blocks(P.cblocks(P.generate_v1(P.mesh_call(k, src)); label="test")); for _ in 1:drop; b = P.coarsen_blocks(b)[1]; end
    fs = P.FreeStream(; alpha); m = P.build_faces(b); bc = P.freeair_bcset(m, fs); cfg = P.freeair_config(k); w = P.pbwork(m, bc, cfg); st = P.allocate_state(m)
    G = P.lifting_circulation(m, bc, cfg, fs; work=w); P.vortex_projection_start!(st, m, bc, cfg, fs, G; work=w)
    (; k, b, fs, m, bc, cfg, w, st, pv=P.PointVortex(; relax=0.5, every=10, G))
end
steady(c; kw...) = P.freeair_steady!(c.st, c.m, c.bc, c.cfg, c.fs; kw..., wall_cap=150.0, vortex=c.pv, steady_tol=1e-6, turb_steady_tol=1e-7, work=c.w)
fields(c) = [Array(getfield(c.st, f)) for f in P.STATE_FIELDS]
on(s="griffin2026") = Dict("PB_SST_SEPARATION" => s)

@testset "the separation correction" begin
@testset "the knob" begin
    base = Dict("PB_DOMAIN" => "freeair", "PB_RE" => "3e6", "PB_TURBULENCE" => "sst"); yes = merge(base, on())
    k, s = P.read_knobs(base); @test P.freeair_config(k).sst_separation == (0, 0, 0) && !occursin("PB_SST_SEPARATION", P.knob_receipt(k, s, base)) &&
        !occursin("separation", P.freeair_config_line(P.freeair_config(k), P.FreeStream(; alpha=0.0), k))
    k, s = P.read_knobs(yes); @test P.freeair_config(k).sst_separation == (0.275, -5e-4, 0.0) && occursin("PB_SST_SEPARATION=griffin2026", P.knob_receipt(k, s, yes))
    @test occursin("separation_correction=0.275,-0.0005,0", P.freeair_config_line(P.freeair_config(k), P.FreeStream(; alpha=0.0), k))
    @test P.freeair_config(P.read_knobs(merge(base, on("0.29,-4e-4,0.5")))[1]).sst_separation == (0.29, -4e-4, 0.5)
    for bad in ("", "on", "0.275", "0.275,-5e-4", "0.4,-5e-4,0", "0,-5e-4,0", "0.275,5e-4,0", "0.275,0,0", "0.275,-5e-4,-1", "0.275,-5e-4,NaN", "a,b,c"); @test_throws ArgumentError P.read_knobs(merge(base, on(bad))); end
    @test_throws ArgumentError P.read_knobs(merge(yes, Dict("PB_TURBULENCE" => "laminar")))
    @test_throws ArgumentError P.read_knobs(Dict("PB_DOMAIN" => "tunnel", "PB_SST_SEPARATION" => "griffin2026"))
end

@testset "the sensor on known flows" begin
    # u = (1 - g x, g y) over a wall at y = 0: divergence-free, u_n = g y, slowing down for g > 0
    nu = 1e-6; G = -5e-4
    function at(x, y, g; turn=0.0, shear=0.0)
        c, s = cos(turn), sin(turn); R = [c -s; s c]; J = R*[-g shear; 0 g]*R'; U = R*[1 - g*x + shear*y, g*y]; n = R*[0.0, 1.0]
        P.sst_separation_sensor(y, nu, U[1], U[2], J[1, 1], J[1, 2], J[2, 1], J[2, 2], n[1], n[2], G)
    end
    l, c = at(0.0, 0.002, 1.0); @test l ≈ -7.57e-3*0.002^2/nu + 0.0128 && c ≈ G*(0.002/nu)^0.75
    @test at(0.0, 0.002, 0.0)[1] == 0.0128                                             # no pressure gradient
    @test at(0.0, 0.002, -1.0)[1] > 0.0128                                             # speeding up
    for turn in (0.3, 1.1, 2.7, -2.0), shear in (0.0, 40.0); a = at(0.1, 0.002, 1.0; shear); b = at(0.1, 0.002, 1.0; turn, shear); @test all(isapprox.(a, b; rtol=1e-9)); end
    @test at(0.0, 0.002, 1.0; shear=40.0)[1] ≈ l                                        # a shear layer alone is no pressure gradient
    @test at(0.0, 0.03, 50.0)[1] == -1 && at(0.0, 0.03, -50.0)[1] == 1                  # the published cut
    # it acts from (g d^2/nu) 7.57e-3 - 0.0128 = 5e-4 Re_d^(3/4) on
    d = 0.002; g = (5e-4*(d/nu)^0.75 + 0.0128)/(7.57e-3*d^2/nu)
    a1(g; low=0.275, width=0.0) = (q = at(0.0, d, g); P.sst_separation_a1(q[1], q[2], low, width))
    @test a1(0.999g) == 0.31 && a1(1.001g) == 0.275
    # and never beyond Re_d = 25,200, however strong the gradient
    far(Re) = (q = at(0.0, Re*nu, 1e6); P.sst_separation_a1(q[1], q[2], 0.275, 0.0)); @test far(25_000.0) == 0.275 && far(25_400.0) == 0.31
    # a width spreads the change in proportion, centred on the criterion
    w(r) = P.sst_separation_a1(-r, -1.0, 0.275, 0.4); @test w(0.79) == 0.31 && w(1.21) == 0.275 && w(1.0) ≈ 0.2925 && w(0.9) ≈ 0.31 - 0.25*0.035
    @test P.sst_separation_a1(-0.1, 0.0, 0.275, 0.0) == 0.275 && P.sst_separation_a1(0.0128, 0.0, 0.275, 0.4) == 0.31      # a point at rest
    @test P.sst_separation_a1(-0.1, 0.0, 0.275, 0.4) == 0.275
    for width in (0.0, 0.4); @test P.sst_separation_a1(NaN, -Inf, 0.275, width) == 0.31; end                      # no wall in the domain
end

@testset "the limiter's constant" begin
    q = (3e-3, 80.0, 0.01, 1e-6, 1.0, 1.0, 300.0, -2.0, -1.0, 0.4)
    @test P.sst_terms(q...) === P.sst_terms(q..., 1.0, 0.31)
    a, b = P.sst_terms(q...), P.sst_terms(q..., 1.0, 0.275); @test sqrt(a.S2)*a.F2 > 0.31*80 && b.nut ≈ a.nut*0.275/0.31 && a.Pw < 0.44*a.S2 && b.Pw ≈ a.Pw*0.31/0.275       # where the limiter acts mu_t follows a1; the production of omega is at its cap here, 10 beta* k omega/nu_t
    f = (3e-3, 8000.0, 0.01, 1e-6, 1.0, 1.0, 300.0, -2.0, -1.0, 0.4); @test P.sst_terms(f...).nut ≈ P.sst_terms(f..., 1.0, 0.275).nut ≈ 3e-3/8000       # elsewhere it is k/omega
end

@testset "a held decision makes mu_t continuous" begin
    k, w, d, nu = 3e-3, 80.0, 0.01, 1e-6; F2 = P.sst_terms(k, w, d, nu, 1.0, 0.0, 1.0, 0.0, 0.0, 0.0).F2; nut(r, a1) = P.sst_terms(k, w, d, nu, 1.0, 0.0, r*w/F2, 0.0, 0.0, 0.0, 1.0, a1).nut*w/k
    @test nut(0.3099, 0.275) - nut(0.3101, 0.275) > 0.11 && all(abs(nut(r - 1e-4, a) - nut(r + 1e-4, a)) < 1e-3 for r in 0.2:0.001:0.4, a in (-0.275, 0.31))
    for r in (0.32, 0.5); @test nut(r, -0.275) ≈ nut(r, 0.275) ≈ 0.275/r; end; @test nut(0.25, -0.275) ≈ 1 && nut(0.29, -0.275) ≈ 0.275/0.29
    p = P.sst_terms(k, w, d, nu, 1.0, 0.0, 0.5*w/F2, 0.0, 0.0, 0.0, 1.0, -0.275); @test p === P.sst_terms(k, w, d, nu, 1.0, 0.0, 0.5*w/F2, 0.0, 0.0, 0.0, 1.0, 0.275)      # where it acts, the same terms
end

# equation 15 of the paper: 0.31 decides whether the limiter acts, the lower value counts only where it does
@testset "whether the limiter acts is not changed" begin
    k, w, d, nu = 3e-3, 80.0, 0.01, 1e-6; F2 = P.sst_terms(k, w, d, nu, 1.0, 0.0, 1.0, 0.0, 0.0, 0.0).F2
    at(r, a1) = P.sst_terms(k, w, d, nu, 1.0, 0.0, r*w/F2, 0.0, 0.0, 0.0, 1.0, a1)                                         # a shear layer with S F2/w = r
    for r in (0.1, 0.28, 0.29, 0.30, 0.3099); @test at(r, 0.275) === at(r, 0.31) && at(r, 0.275).nut ≈ k/w; end
    for r in (0.3101, 0.33, 0.6); @test at(r, 0.275).nut ≈ 0.275*k/(r*w) && at(r, 0.31).nut ≈ 0.31*k/(r*w); end
    # the productions use the same mu_t; the strain rate decides, not the vorticity (none in the second flow, which is the first one's strain)
    for r in (0.33, 0.6), g in ((0.0, r*w/F2, 0.0, 0.0), (0.0, r*w/F2/2, r*w/F2/2, 0.0))
        t = P.sst_terms(k, w, d, nu, 1.0, g..., 0.0, 1.0, 0.275); gam = t.F1*5/9 + (1 - t.F1)*0.44
        @test t.nut ≈ 0.275*k/(r*w) && t.P ≈ min(t.nut*t.S2, 0.9*k*w) && t.Pw ≈ gam*t.P/t.nut
    end
end

"The kernels' a1 and mu_t in every cell against the formulas, on the gradients that the update leaves behind."
function against_formulas(c, level)
    T = c.w.turb; m = c.m; a(x) = Array(x); P.turb_update!(c.w, m, c.st, c.bc, c.cfg; level)
    u, v = a(P.lev(c.st.ux, level)), a(P.lev(c.st.uy, level)); k, w = a(P.lev(c.st.rk, level))./c.cfg.rho_l, a(P.lev(c.st.rw, level))./c.cfg.rho_l; mut = a(P.lev(c.st.mut, 1)); W = c.w; A1 = a(T.a1); d = a(T.wdist)
    A = [P.sst_separation_a1(P.sst_separation_sensor(d[i], T.nu, u[i], v[i], W.gux[i], W.guy[i], W.gvx[i], W.gvy[i], T.wnx[i], T.wny[i], c.cfg.sst_separation[2])..., c.cfg.sst_separation[1], c.cfg.sst_separation[3]) for i in 1:m.nc]
    M = [c.cfg.rho_l*P.sst_terms(k[i], w[i], d[i], T.nu, c.cfg.rho_l, W.gux[i], W.guy[i], W.gvx[i], W.gvy[i], T.gkx[i]*T.gwx[i] + T.gky[i]*T.gwy[i], 1.0, A[i]).nut for i in 1:m.nc]
    (; same=A1 == A && all(isapprox.(mut, M; rtol=1e-12)), low=count(<(0.31), A), between=count(x -> 0.275 < x < 0.31, A), A)
end
@testset "every cell, both time levels" begin
    for s in ("griffin2026", "0.275,-5e-4,0.4")
        c = case(; alpha=14.0, drop=1, kw=on(s)); steady(c); u1, u2 = P.lev(c.st.ux, 1), P.lev(c.st.ux, 2); u2 .= 0.6 .* u1; P.lev(c.st.uy, 2) .= -0.8 .* P.lev(c.st.uy, 1)      # another flow in level 2
        for f in (:rk, :rw); P.lev(getfield(c.st, f), 2) .= P.lev(getfield(c.st, f), 1); end
        r1 = against_formulas(c, 1); r2 = against_formulas(c, 2); r3 = against_formulas(c, 1); @test r1.same && r2.same && r3.same
        @test r1.low > 0 && r1.A != r2.A && r1.A == r3.A && (s == "griffin2026") == (r1.between == 0)
    end
end

@testset "the direction away from the wall" begin
    c = case(; kw=on()); T = c.w.turb; m = c.m; nx, ny = Array(T.wnx), Array(T.wny); d = Array(T.wdist); xc, yc = Array(m.xc), Array(m.yc)
    @test all(isapprox.(hypot.(nx, ny), 1; atol=1e-12))
    bk = Array(c.bc.kind); wq = findall(P.is_wall_bc, bk); xn, yn = Array(m.xn), Array(m.yn); A = Array(m.bna)[wq]; B = Array(m.bnb)[wq]
    dist(x, y) = minimum(begin ex = xn[b] - xn[a]; ey = yn[b] - yn[a]; t = clamp(((x - xn[a])*ex + (y - yn[a])*ey)/(ex^2 + ey^2), 0, 1); hypot(x - xn[a] - t*ex, y - yn[a] - t*ey) end for (a, b) in zip(A, B))
    pick = 1:m.nc; @test all(c -> isapprox(dist(xc[c] - d[c]*nx[c], yc[c] - d[c]*ny[c]), 0; atol=1e-9*max(1, d[c])), pick)            # going back by d ends on the wall
    n = case(); @test n.w.turb.a1 === nothing && n.w.turb.wnx === nothing
end

@testset "the start from the coarser mesh uses the correction too" begin
    start(kw) = (c = case(; alpha=14.0, kw); q = P.steady_coarse_start!(c.st, c.m, c.b, c.bc, c.cfg, c.fs, c.pv; work=c.w, wall_cap=150.0, max_steps=400, steady_tol=1e-6, turb_steady_tol=1e-7, min_cells=500); (q.used, Array(c.st.p)))
    a, b, same = start(Dict{String,String}()), start(on()), start(on("0.31,-5e-4,0")); @test a[1] && b[1] && a[2] != b[2] && isequal(a[2], same[2])
end

@testset "runs" begin
    off = case(; drop=1); same = case(; drop=1, kw=on("0.31,-5e-4,0")); act = case(; drop=1, kw=on()); high = case(; alpha=14.0, drop=1, kw=on()); high0 = case(; alpha=14.0, drop=1)
    ra, rb, rc, rd, re = steady(off), steady(same), steady(act), steady(high), steady(high0)
    @test ra.outcome === :STEADY && ra.nstep == rb.nstep && all(isequal(x, y) for (x, y) in zip(fields(off), fields(same)))        # a1 = 0.31 everywhere: the plain model bit for bit
    @test rc.outcome === :STEADY && abs(rc.loads.CL/ra.loads.CL - 1) < 0.02
    @test rd.outcome === :STEADY && re.outcome === :STEADY && rd.loads.CL < re.loads.CL && rd.loads.CD > re.loads.CD                   # near the stall less lift and more drag
    a1 = Array(high.w.turb.a1); @test extrema(a1) == (0.275, 0.31) && 0 < count(==(0.275), a1) < length(a1)
    # the constants held once the loads stand still: never in a run that settles by itself; asked for early, the same flow, and the hold is given back
    @test rd.steady.held == 0 && rd.steady.misfits == (0, 0) && re.steady.held == 0
    opt(n) = P.SteadyOptions(; sep_hold=n, load_window=10); never = case(; alpha=14.0, drop=1, kw=on()); rf = steady(never; opt=opt(0)); @test rf.nstep == rd.nstep && all(isequal(x, y) for (x, y) in zip(fields(never), fields(high)))
    early = case(; alpha=14.0, drop=1, kw=on()); seen = Bool[]; rg = steady(early; opt=opt(1), on_step=(s, r, l) -> push!(seen, early.w.turb.hold))
    @test rg.outcome === :STEADY && 10 < rg.steady.held < rg.nstep && any(seen) && !early.w.turb.hold && isapprox(rg.loads.CL, rd.loads.CL; rtol=1e-5)
    @test rg.steady.misfits == P.separation_misfits(early.w, early.m, early.st, early.bc, early.cfg)
    P.turb_update!(early.w, early.m, early.st, early.bc, early.cfg); mt = Array(P.lev(early.st.mut, 1)); P.separation_hold!(early.w, early.m, early.cfg); h = Array(early.w.turb.a1); P.turb_update!(early.w, early.m, early.st, early.bc, early.cfg)
    @test Set(h) == Set([-0.275, 0.31]) && Array(early.w.turb.a1) == h && isequal(mt, Array(P.lev(early.st.mut, 1))) && P.separation_misfits(early.w, early.m, early.st, early.bc, early.cfg) == (0, 0)      # deciding changes nothing at that flow
    early.w.turb.a1 .= 0.31; q = P.separation_misfits(early.w, early.m, early.st, early.bc, early.cfg); @test q[1] == q[2] == count(<(0), h)
    plain = case(; alpha=14.0, drop=1); rh = steady(plain; opt=opt(1)); @test rh.steady.held == 0 && rh.nstep == re.nstep      # the plain model has nothing to hold
    println("held from step ", rg.steady.held, " of ", rg.nstep, ", misfits ", rg.steady.misfits, ", lift ", rg.loads.CL)
    println("lift at 4 degrees ", ra.loads.CL, " -> ", rc.loads.CL, ", at 14 degrees ", re.loads.CL, " -> ", rd.loads.CL, ", steps ", (ra.nstep, rc.nstep, re.nstep, rd.nstep))
end
end
