# After the independent review of 24 Dec 2026: the solver's laminar nose at low Reynolds number, its receipt, its refusal without SST, and its tests.   edit_c24b.jl <root>
include(joinpath(@__DIR__,"..","steady_solver","crlf_rep.jl"));const S=joinpath(ARGS[1],"solvers","pbcav_s1030","src","pbcav")
rep(joinpath(S,"assemble_komega.jl"),
"const LAMINAR_DEPTH = 0.02    # chords from the wall: more than any boundary layer ahead of transition\n" => "\"Depth of the laminar nose from the wall, chords: more than the layer ahead of transition, which grows as Re^-1/2 (0.053 at Re 1e4, 0.016 at 1e5: JXfoil).\"\nlaminar_depth(cfg) = max(0.02, 8*sqrt(cfg.mu/cfg.rho_l))\n",
"and lie within LAMINAR_DEPTH chords of the wall, 1.0 elsewhere" => "and lie within laminar_depth of the wall, 1.0 elsewhere",
"d[c] < LAMINAR_DEPTH*(b - a)" => "d[c] < laminar_depth(cfg)*(b - a)")
rep(joinpath(S,"knobs.jl"),
"\"PB_START_DT\", \"PB_MARCH\")" => "\"PB_START_DT\", \"PB_MARCH\", \"PB_SST_LAMINAR\")",
"\"PB_BAFFLE_REFINE\", \"PB_MARCH\")" => "\"PB_BAFFLE_REFINE\", \"PB_MARCH\", \"PB_SST_LAMINAR\")",
"    # the steady mode follows no physical time (23 Dec 2026): a start in time has no meaning there\n" => "    any(>(0), vals[\"PB_SST_LAMINAR\"]) && vals[\"PB_TURBULENCE\"] !== :sst && throw(ArgumentError(\"PB_SST_LAMINAR is read only by PB_TURBULENCE=sst (got \$(vals[\"PB_TURBULENCE\"])): unset it\"))\n    # the steady mode follows no physical time (23 Dec 2026): a start in time has no meaning there\n")
rep(joinpath(ARGS[1],"tools","tests","pbcav_steady_march.jl"),
"""    a = case(; drop=0); @test a.w.turb.lam === nothing; ra = steady(a)""" => """    @test_throws ArgumentError P.read_knobs(merge(base, Dict("PB_SST_LAMINAR" => "0.1,0.1", "PB_TURBULENCE" => "laminar")))
    @test !occursin("PB_SST_LAMINAR", P.knob_receipt(P.read_knobs(base)..., base))
    @test P.laminar_depth((; mu=1/6e6, rho_l=1.0)) == 0.02 && P.laminar_depth((; mu=1e-4, rho_l=1.0)) ≈ 0.08
    a = case(; drop=0); @test a.w.turb.lam === nothing; ra = steady(a)""",
"""    # with a base strip: only cells of the C block
""" => """    # the momentum sees no eddy viscosity between two cells of the zone
    inside(w, m) = [w.muf[f] for f in 1:m.nf if w.turb.lam[m.own[f]] == 0 && w.turb.lam[m.nei[f]] == 0]
    @test !isempty(inside(c.w, m)) && all(==(c.cfg.mu), inside(c.w, m)) && maximum(c.w.muf) > 10*c.cfg.mu
    # a cambered section with unequal stations: the sides by its camber line; and from the coarsened mesh, which has its own zone, the same loads
    foil = joinpath(mktempdir(), "cambered.dat"); xs = [0.5*(1 - cospi(i/200)) for i in 0:200]; yc(x) = x < 0.4 ? 0.25*(0.8x - x^2) : (0.2 + 0.8x - x^2)/9
    y(x) = 0.6*(0.2969*sqrt(x) - 0.1260x - 0.3516x^2 + 0.2843x^3 - 0.1036x^4)
    open(io -> (println(io, "cambered"); foreach(x -> println(io, x, " ", yc(x) + y(x)), reverse(xs)); foreach(x -> println(io, x, " ", yc(x) - y(x)), xs[2:end])), foil, "w")
    kc = Dict("PB_FOIL" => foil, "PB_SST_LAMINAR" => "0.1,0.3"); d = case(; drop=0, alpha=2.0, kw=kc); m = d.m; z = findall(==(0.0), d.w.turb.lam)
    side(up) = [m.xc[i] for i in z if m.xc[i] > 0.02 && (m.yc[i] > yc(m.xc[i])) == up]; @test 0.05 < maximum(side(true)) < 0.13 && 0.25 < maximum(side(false)) < 0.35
    rd = steady(d); e = case(; drop=0, alpha=2.0, kw=kc); q = P.steady_coarse_start!(e.st, e.m, e.b, e.bc, e.cfg, e.fs, e.pv; work=e.w, wall_cap=120.0, turb_steady_tol=1e-7, min_cells=0); re = steady(e)
    println("cambered: ", rd.outcome, " CL ", rd.loads.CL, "; from the coarsened mesh (used: ", q.used, ") ", re.outcome, " CL ", re.loads.CL)
    @test rd.outcome === :STEADY && re.outcome === :STEADY && q.used && isapprox(rd.loads.CL, re.loads.CL; rtol=1e-6) && isapprox(rd.loads.CD, re.loads.CD; rtol=1e-5) && all(==(d.cfg.mu), inside(d.w, m))
    # with a base strip: only cells of the C block
""")
