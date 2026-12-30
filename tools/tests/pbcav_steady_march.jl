using Test, LinearAlgebra
# The steady mode of the free-air run (steady_march.jl; PB_MARCH=steady). CPU, about six minutes with 8 threads.
#   julia --startup-file=no --threads=8 --project=solvers/pbcav_s1030/src/pbcav tools/tests/pbcav_steady_march.jl
const SOLVER = get(ENV, "SOLVER", normpath(joinpath(@__DIR__, "..", "..", "solvers", "pbcav_s1030")))
include(joinpath(SOLVER, "src", "pbcav", "PBCav.jl"))
using .PBCav
const P = PBCav

"One free-air case on the smoke mesh coarsened `drop` times: everything a march needs, from the lifting start."
function case(; drop=1, alpha=4.0, kw=Dict{String,String}())
    k, src = P.read_knobs(merge(Dict("PB_DOMAIN" => "freeair", "PB_STOP" => "run", "PB_MARCH" => "steady", "PB_FOIL" => joinpath(SOLVER, "tools", "naca0012_tmr_sharp_app1201.dat"),
        "PB_MESH" => "64,40,1e-3,1.30,40,16", "PB_MESH_TE_BASE" => "0", "PB_TURBULENCE" => "sst", "PB_SST_TU_INF" => "0.01", "PB_SST_MUT_RATIO" => "10", "PB_DT" => "0.25", "PB_RE" => "6e6",
        "PB_ALPHA" => string(alpha), "PB_STEADY_TOL" => "1e-6", "PB_TURB_STEADY_TOL" => "1e-7", "PB_N_OUTER_MAX" => "40", "PB_VORTEX" => "point",
        "PB_CPL_AU" => "0.8", "PB_CPL_VISC_NONORTH" => "jacobian", "PB_TURB_OMEGA_BOUND" => "0.2", "PB_TURB_STEP_RELAX" => "0.5"), kw))
    b0 = P.freeair_blocks(P.cblocks(P.generate_v1(P.mesh_call(k, src)); label="test")); b = b0
    for _ in 1:drop; b = P.coarsen_blocks(b)[1]; end
    fs = P.FreeStream(; alpha); m = P.build_faces(b); bc = P.freeair_bcset(m, fs); cfg = P.freeair_config(k); w = P.pbwork(m, bc, cfg); st = P.allocate_state(m)
    G, _, _ = P.kutta_circulation(m, bc, cfg, fs; work=w); P.vortex_projection_start!(st, m, bc, cfg, fs, G; work=w)
    (; k, b0, b, fs, m, bc, cfg, w, st, pv=P.PointVortex(; relax=0.5, every=10, G))
end
rule(c, r) = (h = r.hist[end]; h.steady <= 1e-6 && max(h.steady_k, h.steady_w) <= 1e-7 && h.Gamma_defect <= 1e-6)
fields(c) = [Array(getfield(c.st, f)) for f in P.STATE_FIELDS]
level2(c) = [Array(P.lev(getfield(c.st, f), 2)) for f in P.STEADY_SNAP_FIELDS]
far(c) = (Array(c.bc.ub), Array(c.bc.vb), Array(c.bc.pb))
steady(c; wall_cap=900.0, kw...) = P.freeair_steady!(c.st, c.m, c.bc, c.cfg, c.fs; wall_cap, vortex=c.pv, steady_tol=1e-6, turb_steady_tol=1e-7, work=c.w, kw...)

@testset "the steady mode" begin
@testset "settings" begin
    base = Dict("PB_DOMAIN" => "freeair", "PB_RE" => "3e6")
    k, _ = P.read_knobs(base)
    @test k["PB_MARCH"] === :time
    cfg = P.freeair_config(k)
    @test !P.pseudo_local(cfg) && cfg.mom_accept == 1.0 && isnan(cfg.dt_turb)
    @test P.read_knobs(merge(base, Dict("PB_MARCH" => "steady")))[1]["PB_MARCH"] === :steady
    @test_throws ArgumentError P.read_knobs(merge(base, Dict("PB_MARCH" => "fast")))
    @test_throws ArgumentError P.read_knobs(merge(base, Dict("PB_MARCH" => "steady", "PB_START" => "ramp")))
    @test_throws ArgumentError P.read_knobs(Dict("PB_DOMAIN" => "tunnel", "PB_MARCH" => "steady"))
    @test_throws ArgumentError P.read_knobs(merge(base, Dict("PB_MARCH" => "steady", "PB_TURB_COUPLING" => "outer")))
    @test_throws ArgumentError P.read_knobs(merge(base, Dict("PB_MARCH" => "steady", "PB_STEADY_TOL" => "0")))
    ks, ss = P.read_knobs(base); @test !occursin("PB_MARCH", P.knob_receipt(ks, ss, base))           # a default receipt is unchanged
    kt, st_ = P.read_knobs(merge(base, Dict("PB_MARCH" => "steady"))); @test occursin("PB_MARCH=steady", P.knob_receipt(kt, st_, merge(base, Dict("PB_MARCH" => "steady"))))
    @test occursin("not read in this mode: PB_START_DT", P.steady_mode_line())
    c = P.with_config(cfg; pseudo_ec=5.0)
    @test P.pseudo_local(c) && all(f -> f === :pseudo_ec || isequal(getfield(c, f), getfield(cfg, f)), fieldnames(P.PBConfig))
end

@testset "Anderson coefficients" begin
    # x -> A x + b with a few slow modes: the accelerated iteration ends in about as many steps as there are modes, the plain one does not
    n = 40; Q = Matrix(qr([sin(i*j + 0.3j^2) for i in 1:n, j in 1:n]).Q); lam = zeros(n); lam[1:5] = [0.99, 0.97, 1.02, 0.9, -0.8]
    A = Q*Diagonal(lam)*Q'; b = [cos(i) for i in 1:n]; xs = (I - A)\b
    function run(m, steps)
        x = zeros(n); G = Vector{Float64}[]; F = Vector{Float64}[]
        for _ in 1:steps
            g = A*x + b; push!(G, g); push!(F, g - x); length(G) > m && (popfirst!(G); popfirst!(F))
            a = P._anderson_coefficients([dot(p, q) for p in F, q in F]); @test sum(a) ≈ 1
            x = sum(a .* G)
        end
        norm(x - xs)/norm(xs)
    end
    @test run(10, 12) < 1e-6
    @test run(1, 12) > 1e-2
    @test P._anderson_coefficients(zeros(3, 3)) == [0.0, 0.0, 1.0]        # nothing moves: the last state is kept
end

@testset "a k-omega solve that misses its goal: a shorter step for this update only" begin
    upd!(c, cfg, f!) = (P.restore_level!(c.st); P.turb_update!(c.w, c.m, c.st, c.bc, cfg); f!(c.w, c.m, c.st, c.bc, cfg, Ref(0), Ref(0.0)))
    kw(c) = (Array(P.lev(c.st.rk, 1)), Array(P.lev(c.st.rw, 1))); hard = (dt_turb=250.0, turb_sweeps_max=1, turb_lin_rtol=1e-5, turb_step_relax=1.0)
    a = case(); cfg = P.with_config(a.cfg; hard...); dt = a.st.dt; @test upd!(a, cfg, P._komega_cut_update!) === :accepted && a.st.dt == dt
    cut = a.w.turb.cut; @test cut < 1 && log(4, 1/cut) ≈ round(log(4, 1/cut))
    b = case(); b.st.dt = cut*250.0; @test upd!(b, cfg, P._komega_step_update!) === :accepted && kw(a) == kw(b)         # the same bits as with this step from the start
    b.st.dt = 4cut*250.0; @test upd!(b, cfg, P._komega_step_update!) === :turb_linear_failed                          # and no longer one would do
    @test upd!(a, P.with_config(cfg; turb_lin_rtol=1e-2), P._komega_cut_update!) === :accepted && a.w.turb.cut == 2cut          # it doubles back
    c = case(); @test upd!(c, P.with_config(cfg; dt_turb=2.5e6), P._komega_cut_update!) === :turb_linear_failed && c.w.turb.cut == 4.0^-P.KW_MAX_CUTS && c.st.dt == dt
    @test upd!(c, P.with_config(cfg; dt_turb=2.5e6), P._komega_cut_update!) === :turb_linear_failed && c.w.turb.cut == 4.0^-P.KW_MAX_CUTS      # tried again after a refusal: never below the least step
    d = case(); e = case(); easy = P.with_config(d.cfg; dt_turb=2.5); upd!(d, easy, P._komega_cut_update!); e.st.dt = 2.5; upd!(e, easy, P._komega_step_update!); @test d.w.turb.cut == 1.0 && kw(d) == kw(e)
    # the updates thrown away are not counted: neither the updates nor the cells raised to the floor
    function counts(f!, dt)
        c = case(); T = c.w.turb; T.kmin = 1e-4; c.st.dt = dt; n = Ref(0); P.restore_level!(c.st); P.turb_update!(c.w, c.m, c.st, c.bc, cfg)
        (f!(c.w, c.m, c.st, c.bc, cfg, n, Ref(0.0)), n[], T.nfloor_k, T.nfloor_w, T.added_k, T.added_w, T.cut)
    end
    x = counts(P._komega_cut_update!, dt); y = counts(P._komega_step_update!, x[end]*250.0); @test x[1:6] == y[1:6] && x[1] === :accepted && x[2] == 1 && x[3] > 0 && x[end] < 1
    # the march says how often and how far
    g = case(); r = steady((; g..., cfg=P.with_config(g.cfg; turb_sweeps_max=1, turb_lin_rtol=1e-5)); max_steps=8)
    @test r.nstep == 8 && 0 < r.steady.cut_steps <= 8 && 4.0^-P.KW_MAX_CUTS <= r.steady.least_cut < 1
end

@testset "the same steady state as the time march" begin
    a = case(); b = case()
    ra = P.freeair_run!(a.st, a.m, a.bc, a.cfg, a.fs; wall_cap=900.0, vortex=a.pv, steady_tol=1e-6, turb_steady_tol=1e-7, work=a.w)
    rb = P.freeair_steady!(b.st, b.m, b.bc, b.cfg, b.fs; wall_cap=900.0, vortex=b.pv, steady_tol=1e-6, turb_steady_tol=1e-7, work=b.w)
    @test ra.outcome === :STEADY && rb.outcome === :STEADY
    @test rb.steady.cut_steps == 0 && rb.steady.least_cut == 1
    @test rule(a, ra) && rule(b, rb) && rb.steady.closing >= 2 && b.st.dt == b.cfg.dt
    @test isapprox(ra.loads.CL, rb.loads.CL; rtol=1e-6) && isapprox(ra.loads.CD, rb.loads.CD; rtol=1e-5)
    ka = sum(r.linear_its for r in ra.hist); println("Krylov iterations: time march $ka in $(ra.nstep) steps, steady mode $(rb.steady.krylov) in $(rb.nstep) steps")
    @test 2*rb.steady.krylov < ka
    # the end state passes the time march's own rule at once: it is steady for the installed march too
    rc = P.freeair_run!(b.st, b.m, b.bc, b.cfg, b.fs; wall_cap=900.0, vortex=b.pv, max_steps=20, steady_tol=1e-6, turb_steady_tol=1e-7, work=b.w)
    @test rc.outcome === :STEADY && rc.nstep <= 2 && isapprox(rc.loads.CL, rb.loads.CL; rtol=1e-6)
end

@testset "limits, stops and refusals" begin
    c = case(); n = Ref(0)
    r = P.freeair_steady!(c.st, c.m, c.bc, c.cfg, c.fs; wall_cap=900.0, vortex=c.pv, max_steps=3, steady_tol=1e-6, turb_steady_tol=1e-7, work=c.w)
    @test r.outcome === :REACHED && r.nstep == 3 && length(r.hist) == 3
    r = P.freeair_steady!(c.st, c.m, c.bc, c.cfg, c.fs; wall_cap=900.0, vortex=c.pv, steady_tol=1e-6, turb_steady_tol=1e-7, work=c.w, stop_requested=s -> (n[] += 1) >= 2)
    @test r.outcome === :STOPPED && r.nstep == 2
    @test_throws ArgumentError P.freeair_steady!(c.st, c.m, c.bc, c.cfg, c.fs; wall_cap=0.0, vortex=c.pv, work=c.w)
    @test_throws ArgumentError P.freeair_steady!(c.st, c.m, c.bc, P.with_config(c.cfg; coupling=:segregated), c.fs; wall_cap=10.0, vortex=c.pv, work=c.w)
end

@testset "coarsening and prolongation" begin
    c = case(; drop=0); bc_, ri, rj = P.coarsen_blocks(c.b0)
    @test (ri, rj) == (2, 2) && bc_.X == c.b0.X[1:2:end, 1:2:end] && bc_.NI == c.b0.NI ÷ 2
    mc = P.build_faces(bc_); @test isapprox(sum(mc.vol), sum(c.m.vol); rtol=1e-3) && all(>(0), mc.vol)
end

@testset "the start from the coarsened mesh" begin
    a = case(; drop=0); ra = steady(a); @test ra.outcome === :STEADY
    b = case(; drop=0)
    q = P.steady_coarse_start!(b.st, b.m, b.b, b.bc, b.cfg, b.fs, b.pv; work=b.w, wall_cap=900.0, turb_steady_tol=1e-7, min_cells=0)
    @test q.used && q.cells == b.m.nc ÷ 4 && b.pv.G != a.pv.G && occursin("from $(q.cells) cells", P.coarse_start_line(q))
    x = fields(b); @test all(isfinite, reduce(vcat, vec.(x)))
    rb = steady(b); println("fine-mesh steps: $(ra.nstep) from the lifting start, $(rb.nstep) from the coarsened mesh ($(q.steps) steps there)")
    @test rb.outcome === :STEADY && isapprox(ra.loads.CL, rb.loads.CL; rtol=1e-6) && isapprox(ra.loads.CD, rb.loads.CD; rtol=1e-5)
    # a coarsened mesh above nest_cells starts from its own coarsening: the same settled loads, fewer steps on it; below, nothing changes
    n = case(; drop=0); qn = P.steady_coarse_start!(n.st, n.m, n.b, n.bc, n.cfg, n.fs, n.pv; work=n.w, wall_cap=900.0, turb_steady_tol=1e-7, min_cells=0, nest_cells=q.cells - 1)
    println("nested: ", P.coarse_start_line(qn)); println("single: ", P.coarse_start_line(q))
    @test q.nested == 0 && qn.used && qn.cells == q.cells && qn.nested == q.cells ÷ 4 && occursin("(these from $(qn.nested))", P.coarse_start_line(qn))
    @test isapprox(qn.CL, q.CL; rtol=5e-3) && isapprox(qn.CD, q.CD; rtol=2e-2)
    rn = steady(n); @test rn.outcome === :STEADY && isapprox(ra.loads.CL, rn.loads.CL; rtol=1e-6) && isapprox(ra.loads.CD, rn.loads.CD; rtol=1e-5)
    # not used: nothing touched
    c = case(; drop=0); x = fields(c); f = far(c); G = c.pv.G
    for (kw, why) in ((; min_cells=15_000) => "fewer than", (; min_cells=0, max_steps=3) => "ended REACHED")
        q = P.steady_coarse_start!(c.st, c.m, c.b, c.bc, c.cfg, c.fs, c.pv; work=c.w, wall_cap=900.0, turb_steady_tol=1e-7, kw...)
        @test !q.used && occursin(why, q.why) && fields(c) == x && far(c) == f && c.pv.G == G && isempty(c.pv.hist)
        @test occursin("on the full mesh", P.coarse_start_line(q))
    end
    # the limits and a stop count for the whole start, the coarser mesh's own start included: refused, never an error, nothing touched
    slow = Ref(true); nap(a...; kw...) = (slow[] && (slow[] = false; sleep(1.5)); nothing); asked = Ref(0); stop(_) = (asked[] += 1; true)
    for (kw, why, most) in ((; max_steps=5) => ("used up", 5), (; wall_cap=1.0, on_step=nap) => ("used up", typemax(Int)), (; stop_requested=stop) => ("stopped", 1)) .|> (p -> (p[1], p[2]...))
        q = P.steady_coarse_start!(c.st, c.m, c.b, c.bc, c.cfg, c.fs, c.pv; work=c.w, wall_cap=900.0, turb_steady_tol=1e-7, min_cells=0, nest_cells=c.m.nc ÷ 4 - 1, kw...)
        @test !q.used && occursin(why, q.why) && q.steps <= most && q.nested == 0 && !isempty(q.nested_why)
        @test fields(c) == x && far(c) == f && c.pv.G == G && isempty(c.pv.hist)
    end
    @test occursin("was not used: why not", P.coarse_start_line((; qn..., nested=0, nested_why="why not")))
    @test P._mg_refusal(ArgumentError("mg_refresh!: the coarsest operator (9 cells) is not positive definite (refused)")) && !P._mg_refusal(ArgumentError("refused"))
end

@testset "the accelerated sweeps of the k and omega solves" begin
    a = case(; drop=0); steady(a; max_steps=12); T = a.w.turb; m = a.m
    for (sys, fj, fi, xin) in ((T.ksys, T.fjk, T.fik, T.kin), (T.wsys, T.fjw, T.fiw, T.win))
        nb = zeros(m.nc); P._launch!(P._k_fs_resid!, P.CPU(), m.nc, nb, zeros(m.nc), ones(m.nc), zeros(m.nc), sys.upper, sys.lower, m.cface, m.own, m.nei, Int32(m.nf))
        sys.diag .= (1 + 1e-3) .* nb                                              # hardly any time term left, as on a large mesh: the plain sweeps are slow
        P.line_tridiag!(fj, sys, m); P.line_tridiag!(fi, sys, m); sweep!(x) = (P.line_gs_sweep!(x, sys, m, fj, T.rw, T.zw); P.line_gs_sweep!(x, sys, m, fi, T.rw, T.zw))
        res(x) = P._relres(sys, x, m, T.res, xin); e = fill(xin, m.nc); for _ in 1:1500; sweep!(e); end; @test res(e) < 1e-13          # the solution
        x = e .* (1 .+ 0.2 .* sinpi.(6 .* (1:m.nc) ./ m.nc)); y = copy(x); start = copy(x); n = 0; while res(x) > 1e-11 && n < 1500; sweep!(x); n += 1; end
        s, ok, rr = P._kw_accelerated!(y, sys, m, T, xin, a.cfg, sweep!, 1e-11, 1500); println("sweeps to 1e-11: $n plain, $s accelerated")
        @test ok && rr <= 1e-11 && rr == res(y) && 2s < n && isapprox(y, e; rtol=1e-6)
        z = copy(e); s, ok, rr = P._kw_accelerated!(z, sys, m, T, xin, a.cfg, sweep!, 0.0, 3); @test s <= 3 && isapprox(z, e; rtol=1e-10)            # from the solution: it stays there
        # inside the solve: the same goal, and the plain sweeps below the first budget
        x = copy(start); u = copy(x); v = copy(x); c(; kw...) = P.with_config(a.cfg; turb_lin_rtol=1e-9, turb_tol=1e-14, turb_step_tol=1e-14, kw...)
        go!(x, b, on) = P._kw_line_solve!(x, sys, fj, fi, m, T, xin, c(; turb_sweeps_max=b, turb_accel=on)); p = go!(x, 1500, false); q = go!(u, 1500, true)
        @test p == q && x == u && p[2] && !p[4]
        b = p[1] ÷ 6; q = go!(v, b, true); @test q[2] && q[4] && b < q[1] < p[1] && isapprox(v, x; rtol=1e-5)
    end
    @test !a.cfg.turb_accel                                                       # off unless the steady mode asks for it
end

@testset "a stop in the acceleration, the checkpoint and the continued run" begin
    kn = Dict("PB_MARCH" => "steady"); c = case(; kw=kn); full = case(; kw=kn); rf = steady(full); n = rf.nstep - rf.steady.accelerated ÷ 2
    led = P.PBLedger(); ctl = Dict{String,Any}(); r = steady(c; max_steps=n, ledger=led, control=ctl)
    @test r.outcome === :REACHED && r.steady.accelerated > 0
    @test r.loads.CL ≈ r.hist[end].CL rtol=1e-12                              # the state returned is the last step's own result
    @test c.pv.hist[end] == (c.st.nstep, c.pv.G) && allunique(first.(c.pv.hist)) && all(>=(0), Array(c.st.mut))
    mktempdir() do d
        f = joinpath(d, "a.pbrestart"); P.write_freeair_checkpoint(f, c.m, c.st, c.bc, c.k; vortex=c.pv, control=ctl, ledger=led)
        e = case(; kw=kn); l2 = P.PBLedger(); q = P.read_freeair_checkpoint!(f, e.m, e.st, e.bc, e.k; ledger=l2)
        @test fields(e) == fields(c) && far(e) == far(c) && l2.nsteps == c.st.nstep
        e.pv.G = c.pv.G; append!(e.pv.hist, c.pv.hist); re = steady(e; ledger=l2)
        @test re.outcome === :STEADY && re.steady.restarts == 0 && isapprox(re.loads.CL, rf.loads.CL; rtol=1e-6) && isapprox(re.loads.CD, rf.loads.CD; rtol=1e-5)
        t = case(; kw=Dict("PB_MARCH" => "time")); y = fields(t); @test_throws Exception P.read_freeair_checkpoint!(f, t.m, t.st, t.bc, t.k; ledger=P.PBLedger())        # the time march does not take it
        @test fields(t) == y
    end
end

@testset "the guard and the refused step" begin
    # a residual limit nothing can meet: back to the start each time, then a refusal with the start's state
    c = case(); x = level2(c); f = far(c); G = c.pv.G
    r = steady(c; opt=P.SteadyOptions(; blowup=1e-12, max_restarts=2))
    @test r.outcome === :NOT_REACHED && r.reason === :diverged && r.steady.restarts == 2 && r.nstep == 3 && r.steady.ec == 1.25
    @test level2(c) == x && far(c) == f && c.pv.G == G && occursin("diverged 3 times", r.refusal)
    # a combination that cannot be stepped from: back to the last step's own result with a new window, and still the same steady state
    a = case(); ra = steady(a); b = case(); hit = Ref(0)
    r = steady(b; stop_requested=s -> (s.nstep == ra.nstep - 20 && hit[] == 0 && (hit[] = 1; P.lev(s.ux, 2) .= NaN); false))
    @test hit[] == 1 && r.outcome === :STEADY && r.steady.resets == ra.steady.resets + 1 && sum(values(r.tally)) == 1
    @test isapprox(r.loads.CL, ra.loads.CL; rtol=1e-6) && isapprox(r.loads.CD, ra.loads.CD; rtol=1e-5)
    # every step refused
    e = case(); x = level2(e); r = steady(e; opt=P.SteadyOptions(; accept=1e-12, n_outer_max=1, max_rejections=3))
    @test r.outcome === :NOT_REACHED && r.nstep == 0 && level2(e) == x && occursin("4 consecutive rejections", r.refusal)
end

"A C+H case on a small mesh (a coarser one does not resolve the base, and the march then keeps oscillating): the NACA 0012 equation opened linearly to a base of about 0.01 c, clean or with a flap (PB_BAFFLE)."
function blunt_case(; alpha=4.0, baffle="", drop=0, kw=Dict{String,String}())
    d = mktempdir(); foil = joinpath(d, "blunt.dat"); xs = [0.5*(1 - cospi(i/200)) for i in 0:200]
    y(x) = 0.6*(0.2969*sqrt(x) - 0.1260x - 0.3516x^2 + 0.2843x^3 - 0.1036x^4) + 0.005x
    open(foil, "w") do io
        println(io, "opened NACA 0012"); foreach(x -> println(io, x, " ", y(x)), reverse(xs)); foreach(x -> println(io, x, " ", -y(x)), xs[2:end])
    end
    kn = Dict("PB_DOMAIN" => "freeair", "PB_STOP" => "run", "PB_FOIL" => foil, "PB_MESH" => "96,64,1.5e-4,1.20,40,32", "PB_MESH_LE_DS" => "0", "PB_MESH_TE_BASE" => "16", "PB_MESH_TE_DS" => "3.2e-4",
        "PB_MESH_TE_TOPOLOGY" => "strip", "PB_MESH_REMAP" => "common", "PB_MESH_REMAP_STRIP" => "graded", "PB_TURBULENCE" => "sst", "PB_SST_TU_INF" => "0.01", "PB_SST_MUT_RATIO" => "10",
        "PB_DT" => "0.25", "PB_RE" => "3e6", "PB_ALPHA" => string(alpha), "PB_STEADY_TOL" => "1e-6", "PB_TURB_STEADY_TOL" => "1e-7", "PB_N_OUTER_MAX" => "40", "PB_VORTEX" => "point",
        "PB_CPL_AU" => "0.95", "PB_CPL_RESTART" => "60", "PB_CPL_VISC_NONORTH" => "jacobian", "PB_TURB_OMEGA_BOUND" => "0.2", "PB_TURB_STEP_RELAX" => "0.5", "PB_TURB_MUT_BASE" => "committed", "PB_MARCH" => "steady")
    isempty(baffle) || (kn["PB_BAFFLE"] = baffle); merge!(kn, kw)
    k, src = P.read_knobs(kn); b, plan = P.apply_baffle(P.freeair_blocks(P.cblocks(P.generate_v1(P.mesh_call(k, src)); label="blunt")), k)
    fs = P.FreeStream(; alpha); m = P.build_faces(b; baffle=plan); bc = P.freeair_bcset(m, fs); cfg = P.freeair_config(k); w = P.pbwork(m, bc, cfg); st = P.allocate_state(m)
    G = P.lifting_circulation(m, bc, cfg, fs; work=w); P.vortex_projection_start!(st, m, bc, cfg, fs, G; work=w)
    (; k, b, plan, fs, m, bc, cfg, w, st, pv=P.PointVortex(; relax=0.5, every=10, G))
end
@testset "a blunt trailing edge and a flap" begin
    sharp = case(); @test P.bluff_height(sharp.m) == 0 && P.lifting_circulation(sharp.m, sharp.bc, sharp.cfg, sharp.fs; work=sharp.w) == P.kutta_circulation(sharp.m, sharp.bc, sharp.cfg, sharp.fs; work=sharp.w)[1]
    a = blunt_case(); g = blunt_case(; baffle="gurney:side=lower,h=0.02"); println("cells: ", a.m.nc, "; base ", P.bluff_height(a.m), ", flap ", P.bluff_height(g.m), "; start G ", a.pv.G, ", with the flap ", g.pv.G)
    @test isapprox(P.bluff_height(a.m), 0.01; rtol=0.05) && isapprox(P.bluff_height(g.m), 0.02; rtol=0.05)
    @test 0.15 < a.pv.G < 0.35 && 0 < g.pv.G < 0.35                                             # a start only: the march finds the circulation
    # the coarsened blocks: the C block and the strip have half the lines of the full ones, on the same points; the flap keeps its place and height
    bc, ri, rj, rs = P.coarsen_blocks(g.b); @test (ri, rj, rs) == (2, 2, 2) && bc.NS == g.b.NS ÷ 2 && bc.NIs == g.b.NIs ÷ 2 && bc.Xs == g.b.Xs[1:2:end, 1:2:end] && bc.X == g.b.X[1:2:end, 1:2:end]
    mc = P.build_faces(bc; baffle=P.coarsen_cuts(collect(P.BaffleCut, g.plan.cuts), ri, rj)); @test isapprox(sum(mc.vol), sum(g.m.vol); rtol=1e-3) && all(>(0), mc.vol)
    @test P.bluff_height(g.m) - 1e-12 <= P.bluff_height(mc) <= 1.6*P.bluff_height(g.m)
    # the least step: no cell's pseudo-step is shorter than the floor, unless dtmax is; without a floor the thin cells' are shorter
    st = a.st; m = a.m; V = Array(m.vol); fl = 0.3*P.bluff_height(m); P.restore_level!(st)
    dtcell(floor) = (h = P.with_config(a.cfg; pseudo_ec=5.0, pseudo_ev=1e3, pseudo_dtmin=floor); P.assemble_momentum!(a.w, m, st, a.bc, h, st.t); V ./ Array(a.w.at))
    d0 = dtcell(0.0); d1 = dtcell(fl); @test minimum(d0) < 0.5*fl && minimum(d1) >= fl*(1 - 1e-12) && d1 ≈ max.(d0, fl)
    x = fields(g); q = P.steady_coarse_start!(g.st, g.m, g.b, g.bc, g.cfg, g.fs, g.pv; baffle=g.plan, work=g.w, wall_cap=900.0, turb_steady_tol=1e-7, min_cells=0, max_steps=3)
    @test !q.used && occursin("ended REACHED", q.why) && q.cells == g.m.nc ÷ 4 && fields(g) == x
    be = blunt_case(; baffle="gurney:side=lower,h=0.02"); bcc = P.freeair_bcset(mc, g.fs); wc = P.pbwork(mc, bcc, g.cfg); stc = P.allocate_state(mc); P.vortex_projection_start!(stc, mc, bcc, g.cfg, g.fs, 0.2; work=wc)
    P.prolong_state!(be.st, be.m, be.bc, be.cfg, be.fs, 0.2, stc, mc, ri, rj; work=be.w, rs)
    P.vortex_projection_start!(g.st, g.m, g.bc, g.cfg, g.fs, 0.2; work=g.w); u = Array(P.lev(g.st.ux, 2)); v = Array(P.lev(be.st.ux, 2)); V = Array(g.m.vol)
    @test sqrt(sum(V .* (u .- v).^2)/sum(V .* u.^2)) < 0.01                                       # the prolonged potential flow is the full mesh's own
    # k, omega and mu_t: a field whose logarithm is linear in the blocks' index space comes back exactly, on the C block and the strip
    lin(M, r, s) = [exp(1 + 0.02*q(M.ci[c], ri, r) - 0.03*q(M.cj[c], M.cblk[c] == 0 ? rj : rs, r) + s) for c in 1:M.nc]; q(i, r, fine) = fine ? (i + 0.5)/2 : Float64(i)
    for (n, f) in enumerate((:rk, :rw, :mut)); P.lev(getfield(stc, f), 2) .= lin(mc, false, n); end
    P.prolong_state!(be.st, be.m, be.bc, be.cfg, be.fs, 0.2, stc, mc, ri, rj; work=be.w, rs)
    @test all(isapprox(P.lev(getfield(be.st, f), L), lin(be.m, true, n); rtol=1e-10) for (n, f) in enumerate((:rk, :rw, :mut)), L in 1:P.NTIME)
    # a run stopped close to its end is continued, and a finished one as well: neither is taken for a divergence
    P.vortex_projection_start!(g.st, g.m, g.bc, g.cfg, g.fs, g.pv.G; work=g.w); near = Ref(false)
    r1 = steady(g; wall_cap=400.0, on_step=(s, r, l) -> (near[] = r.steady < 1e-3), stop_requested=s -> near[]); rg = steady(g; wall_cap=400.0)
    println("the flap: ", r1.nstep, " and ", rg.nstep, " steps (", round(r1.wall + rg.wall; digits=1), " s), ", r1.steady.limiter_steps, " and ", rg.steady.limiter_steps, " of them with d mu_t/dS")
    @test r1.outcome === :STOPPED && r1.steady.limiter_steps > 0 && rg.steady.limiter_steps > 0 && r1.steady.dtfloor ≈ 0.3*P.bluff_height(g.m)
    @test r1.steady.restarts == 0 && rg.steady.restarts == 0
    # from the coarsened mesh's solution instead, the same loads: CL 0.8587822, CD 0.02274822 (23 Dec 2026)
    @test rg.outcome === :STEADY && rule(g, rg) && isapprox(rg.loads.CL, 0.8587822; rtol=1e-6) && isapprox(rg.loads.CD, 0.02274822; rtol=1e-5)
    ra = steady(g; wall_cap=900.0); println("the steady state continued: ", ra.nstep, " steps, largest residual ", maximum(h.steady for h in ra.hist))
    @test ra.outcome === :STEADY && ra.steady.restarts == 0 && ra.nstep <= 60 && isapprox(ra.loads.CL, rg.loads.CL; rtol=1e-6)
    # and the time march agrees: started from the steady state it stops at once with the same loads
    g.st.dt = g.cfg.dt; t = P.freeair_run!(g.st, g.m, g.bc, g.cfg, g.fs; wall_cap=900.0, vortex=g.pv, max_steps=200, steady_tol=1e-6, turb_steady_tol=1e-7, work=g.w)
    println("time march from the steady state: ", t.outcome, " after ", t.nstep, " steps"); @test t.outcome === :STEADY && t.nstep <= 2 && isapprox(t.loads.CL, rg.loads.CL; rtol=1e-6) && isapprox(t.loads.CD, rg.loads.CD; rtol=1e-5)
end

@testset "the SST limiter in the matrix" begin
    # d mu_t/dS of the limited cells: its action on a velocity correction is the finite difference of the momentum residual with mu_t re-formed
    c = blunt_case(; baffle="gurney:side=lower,h=0.02"); steady(c; max_steps=40); st = c.st; m = c.m; nc = m.nc
    P.restore_level!(st); g = P.with_config(c.cfg; cpl_newton=false); g1 = P.with_config(g; cpl_visc_newton=1.0); cw = P.CoupledWork(m, c.w, g)
    u = P.lev(st.ux, 1); v = P.lev(st.uy, 1); u0 = copy(u); v0 = copy(v); x = zeros(3nc)
    for i in 1:nc; x[i] = sin(40*m.xc[i])*cos(300*m.yc[i]); x[nc+i] = cos(55*m.xc[i])*sin(250*m.yc[i]); end
    function R(e, h)                                       # the momentum rows' residual at the velocity u0 with mu_t formed at u0 + e x
        u .= u0 .+ e .* x[1:nc]; v .= v0 .+ e .* x[nc+1:2nc]; P.turb_update!(c.w, m, st, c.bc, h); u .= u0; v .= v0
        P.assemble_momentum!(c.w, m, st, c.bc, h, st.t); P.cpl_freeze!(cw, c.w, m, st, c.bc, h, st.t, true); copy(cw.R[1:2nc])
    end
    e = 1e-6; fd = (R(e, g) .- R(-e, g)) ./ 2e
    R(0.0, g); y0 = copy(P.cpl_apply!(zeros(3nc), x, cw, c.w, m, c.bc, g)); r0 = R(0.0, g); r1 = R(0.0, g1); y1 = copy(P.cpl_apply!(zeros(3nc), x, cw, c.w, m, c.bc, g1))
    lim = count(!iszero, P._w7(cw)[:lim].c3); d = -(y1 .- y0)[1:2nc]; err = norm(d .- fd)/norm(fd)
    println("limited cells: ", lim, " of ", nc, "; derivative against finite difference: ", err); @test lim > 100 && norm(fd) > 0 && err < 1e-4
    @test r0 == r1                                                                              # the residual does not know the option
    @test c.cfg.cpl_visc_newton == 0                                                            # off for the time march; on in the steady mode (the flap's run above)
end

@testset "the mesh's own factor and the relative goal of the coupled solve" begin
    base = Dict("PB_DOMAIN" => "freeair", "PB_RE" => "3e6"); cfg(v) = P.freeair_config(P.read_knobs(merge(base, Dict("PB_CPL_AU" => v)))[1])
    au(v, n) = P.simplec_factor(cfg(v), (; nc=n))
    @test au("0.8", 175_104) == 0.8 && au("0.95", 700_416) == 0.95                               # a number is the number on every mesh
    @test au("mesh", 175_104) ≈ 0.97 && au("mesh", 43_776) ≈ 0.94 && au("mesh", 700_416) ≈ 0.985 && au("mesh", 1000) == 0.8 && au("mesh", 10^8) == 0.995
    for bad in ("0", "auto", "1.5"); @test_throws ArgumentError cfg(bad); end
    # the factor and the goal change the work, not the answer
    a = case(; drop=0, kw=Dict("PB_CPL_AU" => "0.95")); ra = steady(a); b = case(; drop=0, kw=Dict("PB_CPL_AU" => "mesh")); rb = steady(b)
    e = case(; drop=0, kw=Dict("PB_CPL_AU" => "0.95")); re = steady(e; opt=P.SteadyOptions(; cpl_eta=1e-2))
    println("Krylov iterations with the factor 0.95, the mesh's own (0.8 here), and 0.95 with the relative goal 1e-2: ", ra.steady.krylov, ", ", rb.steady.krylov, ", ", re.steady.krylov)
    @test ra.outcome === :STEADY && P.SteadyOptions().cpl_eta > 1e-10 && allunique((ra.steady.krylov, rb.steady.krylov, re.steady.krylov))
    for r in (rb, re); @test r.outcome === :STEADY && isapprox(ra.loads.CL, r.loads.CL; rtol=1e-6) && isapprox(ra.loads.CD, r.loads.CD; rtol=1e-5); end
end

@testset "a laminar nose" begin
    base = Dict("PB_DOMAIN" => "freeair", "PB_RE" => "3e6"); @test P.read_knobs(base)[1]["PB_SST_LAMINAR"] == (0.0, 0.0)
    for bad in ("0.1", "0.1,2", "a,b", "-0.1,0"); @test_throws ArgumentError P.read_knobs(merge(base, Dict("PB_SST_LAMINAR" => bad))); end
    @test_throws ArgumentError P.read_knobs(merge(base, Dict("PB_SST_LAMINAR" => "0.1,0.1", "PB_TURBULENCE" => "laminar")))
@test !occursin("PB_SST_LAMINAR", P.knob_receipt(P.read_knobs(base)..., base))
@test P.laminar_depth((; mu=1/6e6, rho_l=1.0)) == 0.02 && P.laminar_depth((; mu=1e-4, rho_l=1.0)) ≈ 0.08
a = case(; drop=0); @test a.w.turb.lam === nothing; ra = steady(a)                              # off unless asked for
    c = case(; drop=0, kw=Dict("PB_SST_LAMINAR" => "0.1,0.2")); z = findall(==(0.0), c.w.turb.lam); m = c.m; other = findall(==(1.0), c.w.turb.lam)
    near(up) = [m.xc[i] for i in z if (m.yc[i] > 0) == up]
    @test !isempty(z) && 0.05 < maximum(near(true)) < 0.1 && 0.1 < maximum(near(false)) < 0.2 && maximum(abs.(m.yc[z])) < 0.09 && length(z) + length(other) < m.nc <= length(z) + length(other) + 2*40        # two columns hold a station
    r = steady(c); mut = Array(P.lev(c.st.mut, 2))          # (no drag to compare: this mesh does not resolve the wall layer)
    @test ra.outcome === :STEADY && r.outcome === :STEADY && all(iszero, mut[z]) && count(>(0), mut[other]) > length(other) ÷ 2 && !isapprox(r.loads.CD, ra.loads.CD; rtol=1e-2)
    @test occursin("laminar_nose=0.1,0.2", P.freeair_config_line(c.cfg, c.fs, c.k)) && !occursin("laminar_nose", P.freeair_config_line(a.cfg, a.fs, a.k))
    # the momentum sees no eddy viscosity between two cells of the zone
    inside(w, m) = [w.muf[f] for f in 1:m.nf if w.turb.lam[m.own[f]] == 0 && w.turb.lam[m.nei[f]] == 0]
    @test !isempty(inside(c.w, m)) && all(==(c.cfg.mu), inside(c.w, m)) && maximum(c.w.muf) > 10*c.cfg.mu
    # a cambered section with unequal stations: the sides by its camber line; and from the coarsened mesh, which has its own zone, the same loads
    foil = joinpath(mktempdir(), "cambered.dat"); xs = [0.5*(1 - cospi(i/200)) for i in 0:200]; yc(x) = x < 0.4 ? 0.25*(0.8x - x^2) : (0.2 + 0.8x - x^2)/9
    y(x) = 0.6*(0.2969*sqrt(x) - 0.1260x - 0.3516x^2 + 0.2843x^3 - 0.1036x^4)
    open(io -> (println(io, "cambered"); foreach(x -> println(io, x, " ", yc(x) + y(x)), reverse(xs)); foreach(x -> println(io, x, " ", yc(x) - y(x)), xs[2:end])), foil, "w")
    kc = Dict("PB_FOIL" => foil, "PB_SST_LAMINAR" => "0.1,0.3"); d = case(; drop=0, alpha=2.0, kw=kc); m = d.m; z = findall(==(0.0), d.w.turb.lam)
    side(up) = [m.xc[i] for i in z if m.xc[i] > 0.02 && (m.yc[i] > yc(m.xc[i])) == up]; @test 0.05 < maximum(side(true)) < 0.13 && 0.25 < maximum(side(false)) < 0.35
    rd = steady(d); e = case(; drop=0, alpha=2.0, kw=kc); q = P.steady_coarse_start!(e.st, e.m, e.b, e.bc, e.cfg, e.fs, e.pv; work=e.w, wall_cap=900.0, turb_steady_tol=1e-7, min_cells=0); re = steady(e)
    println("cambered: ", rd.outcome, " CL ", rd.loads.CL, "; from the coarsened mesh (used: ", q.used, ") ", re.outcome, " CL ", re.loads.CL)
    @test rd.outcome === :STEADY && re.outcome === :STEADY && q.used && isapprox(rd.loads.CL, re.loads.CL; rtol=1e-6) && isapprox(rd.loads.CD, re.loads.CD; rtol=1e-5) && all(==(d.cfg.mu), inside(d.w, m))
    # with a base strip: only cells of the C block
    b = blunt_case(; kw=Dict("PB_SST_LAMINAR" => "0.1,0.1")); z = findall(==(0.0), b.w.turb.lam); @test !isempty(z) && all(i -> b.m.cblk[i] == 0 && b.m.xc[i] < 0.13, z)
end

@testset "laminar, and without the vortex" begin
    c = case(; alpha=2.0, kw=Dict("PB_TURBULENCE" => "laminar", "PB_RE" => "1000", "PB_TURB_OMEGA_BOUND" => "0", "PB_TURB_STEP_RELAX" => "1", "PB_CPL_AU" => "0.95"))
    r = P.freeair_steady!(c.st, c.m, c.bc, c.cfg, c.fs; wall_cap=900.0, vortex=nothing, steady_tol=1e-6, work=c.w)
    @test r.outcome === :STEADY && all(iszero, Array(c.st.mut)) && r.hist[end].steady <= 1e-6 && r.steady.limiter_steps == 0 && r.steady.dtfloor == 0
    @test P.steady_coarse_start!(c.st, c.m, c.b, c.bc, c.cfg, c.fs, nothing; work=c.w, wall_cap=1.0).why == "no point vortex"
end
end
