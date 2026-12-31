# s0.jl <solver folder>: S0 on the processor. Four short runs without the option (steady, turbulent; steady with predicted transition, 14 degrees; time march; laminar); prints the SHA-256 of each whole end state.
using SHA; const SOLVER = ARGS[1]; include(joinpath(SOLVER, "src", "pbcav", "PBCav.jl")); using .PBCav; const P = PBCav
const BASE = Dict("PB_DOMAIN" => "freeair", "PB_STOP" => "run", "PB_FOIL" => joinpath(SOLVER, "tools", "naca0012_tmr_sharp_app1201.dat"), "PB_MESH" => "64,40,1e-3,1.30,40,16", "PB_MESH_TE_BASE" => "0",
    "PB_TURBULENCE" => "sst", "PB_SST_TU_INF" => "0.01", "PB_SST_MUT_RATIO" => "10", "PB_RE" => "6e6", "PB_STEADY_TOL" => "1e-6", "PB_TURB_STEADY_TOL" => "1e-7", "PB_VORTEX" => "point", "PB_CPL_VISC_NONORTH" => "jacobian", "PB_TURB_OMEGA_BOUND" => "0.2")
function go(name, alpha, kw; steady=true, steps=400)
    k, src = P.read_knobs(merge(BASE, Dict("PB_ALPHA" => string(alpha)), kw)); b = P.coarsen_blocks(P.freeair_blocks(P.cblocks(P.generate_v1(P.mesh_call(k, src)); label="s0")))[1]
    fs = P.FreeStream(; alpha); m = P.build_faces(b); bc = P.freeair_bcset(m, fs); cfg = P.freeair_config(k); w = P.pbwork(m, bc, cfg); st = P.allocate_state(m)
    G = P.lifting_circulation(m, bc, cfg, fs; work=w); P.vortex_projection_start!(st, m, bc, cfg, fs, G; work=w); pv = P.PointVortex(; relax=0.5, every=10, G)
    r = steady ? P.freeair_steady!(st, m, bc, cfg, fs; wall_cap=200.0, vortex=pv, steady_tol=1e-6, turb_steady_tol=1e-7, work=w) :
                 P.freeair_run!(st, m, bc, cfg, fs; wall_cap=200.0, vortex=pv, max_steps=steps, steady_tol=1e-6, turb_steady_tol=1e-7, work=w)
    c = SHA256_CTX(); for f in P.STATE_FIELDS; update!(c, collect(reinterpret(UInt8, vec(Array(getfield(st, f)))))); end
    println(name, " ", r.outcome, " ", r.nstep, " steps CL ", r.loads.CL, " CD ", r.loads.CD, " ", bytes2hex(digest!(c))[1:32])
end
S = Dict("PB_MARCH" => "steady")
length(ARGS) > 1 || go("steady_turbulent", 4.0, S); length(ARGS) > 1 || go("steady_transition_14deg", 14.0, merge(S, Dict("PB_SST_NCRIT" => "9")))
go("time_march_outer", 4.0, Dict("PB_TURB_COUPLING" => "outer", "PB_TURB_OUTER_RAMP" => "10", "PB_DT" => "0.05"); steady=false, steps=25)
go("time_march", 4.0, Dict("PB_DT" => "0.25"); steady=false, steps=40)
