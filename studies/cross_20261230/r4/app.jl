# R4 on a case of the app: its mesh and settings from the solver's own log, the settled flow from its checkpoint, stations held where the run ended.
#   app.jl <copy> <folder of the app case (solver.log, state_checkpoint.pbrestart)> [drop]     drop = 1: the mesh coarsened once, marched here on the processor
const SOLVER, CASE = ARGS[1], ARGS[2]; const DROP = parse(Int, get(ARGS, 3, "0"))
include(joinpath(SOLVER, "src", "pbcav", "PBCav.jl")); using .PBCav; const P = PBCav
include("residual.jl"); include("newton.jl"); using Serialization
line(re) = (l = filter(contains(re), readlines(joinpath(CASE, "solver.log"))); isempty(l) ? "" : last(l))
env = Dict{String,String}()
for t in split(line(r"^PB KNOBS:"))[3:end]
    endswith(t, "(default)") && continue
    k, v = split(t, "="; limit=2); env[k] = v
end
for k in ("PB_BACKEND", "PB_SPEED", "PB_SPEED_DEV", "PB_OUT_DIR", "PB_RESTART", "PB_CPL_GS", "PB_DOT", "PB_GRAPHS", "PB_SYNC"); delete!(env, k); end
env["PB_FOIL"] = joinpath(CASE, basename(env["PB_FOIL"]))
t = match(r"upper=([0-9.]+) .*lower=([0-9.]+)", line(r"^PB TRANSITION: predicted"))
if t !== nothing; for k in ("PB_SST_NCRIT", "PB_SST_NCRIT_FRICTION"); delete!(env, k); end; env["PB_SST_LAMINAR"] = "$(t[1]),$(t[2])"; end
k, src = P.read_knobs(env); call = P.mesh_call(k, src)
b0 = P.cblocks(P.generate_v1(call); label="pbcav"); rm_ = P.remap_spec(k); rm_ === nothing || (b0 = P.remap_columns(b0, rm_).blocks)      # the app's own steps
b = P.freeair_blocks(P.refine_blocks(b0, k, call)); for _ in 1:DROP; global b = P.coarsen_blocks(b)[1]; end
const a = Float64(k["PB_ALPHA"]); fs = P.FreeStream(; alpha=a); m = P.build_faces(b); bc = P.freeair_bcset(m, fs); cfg = P.freeair_config(k); w = P.pbwork(m, bc, cfg); st = P.allocate_state(m)
pv = P.PointVortex(; relax=0.5, every=10, G=0.0)
tm = @elapsed if DROP == 0
    h, ar = P.PBRestartIO.read_pbrestart(joinpath(CASE, "state_checkpoint.pbrestart")); h["meta"]["mesh_hashes"] == [P.freeair_mesh_signature(m)] || error("not the same mesh")
    for f in P.STATE_FIELDS; copyto!(getfield(st, f), ar[string(f)]); end; pv.G = h["meta"]["circulation"]; P.set_farfield!(bc, m, fs, pv.G)
else
    pv.G = P.bluff_height(m) > 0 ? P.lifting_circulation(m, bc, cfg, fs; work=w) : P.kutta_circulation(m, bc, cfg, fs; work=w)[1]
    P.vortex_projection_start!(st, m, bc, cfg, fs, pv.G; work=w)
    r = P.freeair_steady!(st, m, bc, cfg, fs; wall_cap=1500.0, vortex=pv, steady_tol=1e-6, turb_steady_tol=1e-7, work=w); println("march: ", r.outcome); serialize(joinpath(SOLVER, "app_$(basename(dirname(dirname(CASE))))_$DROP.jls"), (st=Dict(f => getfield(st, f) for f in P.STATE_FIELDS), G=pv.G))
end
w.turb.tr === nothing || (P.set_laminar!(w.turb, m, P.CPU()); println("stations ", P.transition_stations(w.turb.tr)))
lw = P.LoadsWork(m); P.turb_update!(w, m, st, bc, cfg); L0 = P.airfoil_loads!(lw, st, m, bc, w, cfg, fs)
@printf("%s: %d cells, angle %.3f, %.0f s; C_L %.8f C_D %.8f (the app's run: %s)\n", basename(dirname(dirname(CASE))), m.nc, a, tm, L0.CL, L0.CD, join([x.match for x in eachmatch(r"C[LD]=[0-9.]+", line(r"^PB FREEAIR RESULT"))], " ")); flush(stdout)
p = Prob(m, bc, cfg, fs, lw); S = Store(Float64, p, st, w, lw); SD = Store(D12, p, st, w, lw); q = pack(p, st, pv.G)
run_checks(S, SD, p, q, a; keep=(q1, E, yl, yd, dcl, dcd) -> serialize(joinpath(SOLVER, "adj_$(basename(dirname(dirname(CASE))))_$DROP.jls"), (; q=q1, yl, yd, cl=E.cl, cd=E.cd, dcl, dcd, a)))
