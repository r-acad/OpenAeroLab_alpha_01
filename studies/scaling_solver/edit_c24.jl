# 24 Dec 2026: the solver's three changes of this round. 1: the SIMPLEC factor from the mesh (PB_CPL_AU=mesh). 2: the steady mode's relative goal of a coupled solve
# (SteadyOptions.cpl_eta). 3: a laminar nose, opt-in (PB_SST_LAMINAR=xu,xl).      edit_c24.jl <folder that holds solvers/pbcav_s1030>
include(joinpath(@__DIR__,"..","steady_solver","crlf_rep.jl"));const S=joinpath(ARGS[1],"solvers","pbcav_s1030","src","pbcav");f(n)=joinpath(S,n)
rep(f("linsolve_coupled.jl"),
"    (0 < cfg.cpl_au <= 1) || throw(ArgumentError(\"PBConfig.cpl_au must lie in (0, 1] (got \$(cfg.cpl_au))\"))"=>"    (0 <= cfg.cpl_au <= 1) || throw(ArgumentError(\"PBConfig.cpl_au must lie in (0, 1], or be 0 for the mesh's own (got \$(cfg.cpl_au))\"))",
"    _launch!(_k_cpl_dpc_face!, be, m.nf, w.Df, w.a, w.at, m.vol, m.own, m.nei, m.fw, cfg.cpl_au)"=>"    au = simplec_factor(cfg, m)
    _launch!(_k_cpl_dpc_face!, be, m.nf, w.Df, w.a, w.at, m.vol, m.own, m.nei, m.fw, au)",
"m.vol, bc.kind, m.bown, cfg.cpl_au)"=>"m.vol, bc.kind, m.bown, au)","cw.pdiag, cw.Dc, w.a, w.at, m.vol, cfg.cpl_au)"=>"cw.pdiag, cw.Dc, w.a, w.at, m.vol, au)",
"\"\"\"
    cpl_fgmres!(cw, w, mesh, bc, cfg) -> NamedTuple
"=>"\"\"\"
    simplec_factor(cfg, mesh) -> Float64

SIMPLEC's factor in the preconditioner: cfg.cpl_au, or with cpl_au = 0 (PB_CPL_AU=mesh) the mesh's own, 1 - au = 0.03 sqrt(175104/cells), at least 0.005 and at
most 0.2. The best 1 - au falls with the cell size, as the share of the large eddies' exchange in a cell's diagonal does: on NACA 4412 with a flap 0.05 to 0.1
on 43,776 cells, 0.03 on 175,104 and, late in the run, 0.01 on 700,416, where 0.05 takes 2.6 times the iterations (24 Dec 2026). The solution does not depend on it.
\"\"\"
simplec_factor(cfg, m) = cfg.cpl_au > 0 ? cfg.cpl_au : 1 - clamp(0.03*sqrt(175_104/m.nc), 0.005, 0.2)

\"\"\"
    cpl_fgmres!(cw, w, mesh, bc, cfg) -> NamedTuple
")
rep(f("steady_march.jl"),
"* forcing: a step's linear goal over the current steady residual;"=>"* cpl_eta, cpl_abs, cpl_maxit: a coupled solve ends when its residual has fallen by the factor cpl_eta or to cpl_abs. The first holds in the early steps:
  with the absolute goal alone they took 100 to 200 iterations each, and on a small mesh a third of the start's work went into solves that hit the limit.
* forcing: a step's linear goal over the current steady residual;",
"    cpl_abs::Float64 = 0.3\n"=>"    cpl_eta::Float64 = 1e-5\n    cpl_abs::Float64 = 0.3\n","cpl_eta=1e-10, cpl_abs=opt.cpl_abs"=>"cpl_eta=opt.cpl_eta, cpl_abs=opt.cpl_abs")
rep(f("pimple.jl"),"    sst_mut_ratio::Float64 = 0.1\n"=>"    sst_mut_ratio::Float64 = 0.1\n    sst_laminar::NTuple{2,Float64} = (0.0, 0.0)   # a laminar nose: chords from the nose on the upper and lower side (laminar_zone; 0: turbulent everywhere)\n",
"    :sst_mut_ratio, :turb_tol,"=>"    :sst_mut_ratio, :sst_laminar, :turb_tol,")
rep(f("knobs.jl"),"_parse_choice(choices; name) = s ->"=>"\"SIMPLEC's factor: a number, or `mesh` (0: simplec_factor).\"
_parse_factor(s) = s == \"mesh\" ? 0.0 : _parse_float(0.05, 1.0; name=\"PB_CPL_AU\")(s)
\"The laminar nose: upper,lower in chords.\"
function _parse_laminar(s)
    v = tryparse.(Float64, split(s, ','))
    length(v) == 2 && all(x -> x !== nothing && 0 <= x <= 1, v) || throw(ArgumentError(\"PB_SST_LAMINAR must be upper,lower with 0 <= each <= 1 chord (got \\\"\$s\\\")\"))
    (v[1], v[2])
end
_parse_choice(choices; name) = s ->",
"    PBKnob(\"PB_CPL_AU\", \"0.8\", _parse_float(0.05, 1.0; name=\"PB_CPL_AU\"),"=>"    PBKnob(\"PB_CPL_AU\", \"0.8\", _parse_factor,",
"high-aspect-ratio near wake (the review \" *\n           \"of W6, R2)\"),"=>"high-aspect-ratio near wake (the review \" *\n           \"of W6, R2); mesh: 1 - au in proportion to the cell size (simplec_factor)\"),",
"    PBKnob(\"PB_WALL_OMEGA\", \"v1\","=>"    PBKnob(\"PB_SST_LAMINAR\", \"0,0\", _parse_laminar,
           \"SST with a laminar nose: no production of k and no mu_t near the wall ahead of these stations on the upper and lower side, chords from the nose (0,0: none)\"),
    PBKnob(\"PB_WALL_OMEGA\", \"v1\",",
"sst_mut_ratio=vals[\"PB_SST_MUT_RATIO\"], wall_omega="=>"sst_mut_ratio=vals[\"PB_SST_MUT_RATIO\"], sst_laminar=get(vals, \"PB_SST_LAMINAR\", (0.0, 0.0)), wall_omega=")
rep(f("freeair.jl"),"* @sprintf(\" cpl_au=%.4g\", cfg.cpl_au)"=>"* (cfg.cpl_au > 0 ? @sprintf(\" cpl_au=%.4g\", cfg.cpl_au) : \" cpl_au=mesh\")",
"    s *= @sprintf(\" cpl_restart=%d cpl_maxit=%d\", cfg.cpl_restart, cfg.cpl_maxit)\n"=>"    s *= @sprintf(\" cpl_restart=%d cpl_maxit=%d\", cfg.cpl_restart, cfg.cpl_maxit)\n    sst && any(>(0), cfg.sst_laminar) && (s *= @sprintf(\" laminar_nose=%.6g,%.6g\", cfg.sst_laminar...))\n")
rep(f("assemble_komega.jl"),"    accel::Any                # the accelerated sweeps' corrections (turb_accel), else nothing\nend"=>"    accel::Any                # the accelerated sweeps' corrections (turb_accel), else nothing
    lam::Any                  # the laminar nose: per cell 0.0 inside it, else 1.0 (laminar_zone); nothing without one
end

const LAMINAR_DEPTH = 0.02    # chords from the wall: more than any boundary layer ahead of transition
\"\"\"
    laminar_zone(mesh, cfg, wdist) -> Vector or nothing

The laminar nose of cfg.sst_laminar = (upper, lower): 0.0 in the cells of the C block that stand on the airfoil's upper (lower) side less than upper (lower)
chords behind the nose and lie within LAMINAR_DEPTH chords of the wall, 1.0 elsewhere; nothing when both are 0. In the zone k has no production and mu_t is 0:
the boundary layer is laminar there and the model takes over behind it. The stations are the caller's (measured, or from a boundary-layer method):
a station behind laminar separation gives a flow that does not settle.
\"\"\"
function laminar_zone(m::PBMesh, cfg, wdist)
    xu, xl = cfg.sst_laminar; xu == 0 && xl == 0 && return nothing
    m.family === :cmesh || throw(ArgumentError(\"PBConfig.sst_laminar needs a C-mesh\"))
    f = _host(m.foil); isempty(f) && throw(ArgumentError(\"PBConfig.sst_laminar needs an airfoil\"))
    x = _host(m.bxf)[f]; y = _host(m.byf)[f]; col = _host(m.ci)[_host(m.bown)[f]]; p = sortperm(col); x = x[p]; y = y[p]; col = col[p]
    n = argmin(x); a, b = extrema(_host(m.xn)[_host(m.bna)[f]]); first_upper = sum(y[1:n])/n > sum(y[n:end])/(length(y) - n + 1)
    lim = Dict(Int(col[k]) => ((x[k] - a)/(b - a) < ((k <= n) == first_upper ? xu : xl)) for k in eachindex(col))
    blk = _host(m.cblk); ci = _host(m.ci); d = _host(wdist)
    v = [blk[c] == 0x00 && d[c] < LAMINAR_DEPTH*(b - a) && get(lim, Int(ci[c]), false) ? 0.0 : 1.0 for c in 1:m.nc]
    _dev(cfg.backend, v)
end
@kernel function _k_sst_laminar!(mut, Pk, lam)
    c = @index(Global)
    @inbounds begin mut[c] *= lam[c]; Pk[c] *= lam[c] end
end","count(==(0.0), wm), z(nc), z(nc), z(nc), z(nc), nothing, nothing)"=>"count(==(0.0), wm), z(nc), z(nc), z(nc), z(nc), nothing, nothing, laminar_zone(m, cfg, wd))",
"             cfg.rho_l, w.gux, w.guy, w.gvx, w.gvy, T.gkx, T.gky, T.gwx, T.gwy, T.nu)\n"=>"             cfg.rho_l, w.gux, w.guy, w.gvx, w.gvy, T.gkx, T.gky, T.gwx, T.gwy, T.nu)\n    T.lam === nothing || _launch!(_k_sst_laminar!, be, m.nc, mut, T.Pk, T.lam)\n")
