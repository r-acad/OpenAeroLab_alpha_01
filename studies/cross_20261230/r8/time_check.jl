# time_check.jl <solver folder> <run folder> <modes .jls> <angle> <sign +1|-1|0> <out .csv> [eps=0.01] [dt=0.05] [t=40] : E3 of R8.md: the steady flow of a run plus sign*eps*Re(slowest mode), marched in physical time; lift in every step
const SOLVER, CASE, MODES, OUT = ARGS[1], ARGS[2], ARGS[3], ARGS[6]; const ANG = parse(Float64, ARGS[4]); const SG = parse(Float64, ARGS[5])
include(joinpath(SOLVER, "src", "pbcav", "PBCav.jl")); include(joinpath(SOLVER, "src", "pbcav", "sensitivity.jl")); using .PBCav, .PBCavSensitivity, Serialization, Printf, LinearAlgebra
const P = PBCav; const S = PBCavSensitivity; const KV = Dict(split(a, '='; limit=2)[1] => split(a, '='; limit=2)[2] for a in ARGS[7:end]); num(k, d) = parse(Float64, get(KV, k, string(d)))
line(re) = (l = filter(contains(re), readlines(joinpath(CASE, "solver.log"))); isempty(l) ? "" : last(l)); env = Dict{String,String}()
let t = split(line(r"^PB KNOBS:"))[3:end]; for (i, x) in enumerate(t); (endswith(x, "(default)") || get(t, i + 1, "") == "(default)") && continue; k, v = split(x, "="; limit=2); env[k] = v; end; end
for k in ("PB_BACKEND", "PB_SPEED", "PB_SPEED_DEV", "PB_OUT_DIR", "PB_RESTART", "PB_CPL_GS", "PB_DOT", "PB_GRAPHS", "PB_SYNC", "PB_MARCH", "PB_DT"); delete!(env, k); end; env["PB_FOIL"] = joinpath(CASE, basename(env["PB_FOIL"])); env["PB_DT"] = string(num("dt", .05))
k, src = P.read_knobs(env); call = P.mesh_call(k, src); b0 = P.cblocks(P.generate_v1(call); label="pbcav"); rm_ = P.remap_spec(k); rm_ === nothing || (b0 = P.remap_columns(b0, rm_).blocks); b = P.freeair_blocks(P.refine_blocks(b0, k, call)); m = P.build_faces(b)
fs = P.FreeStream(; alpha=ANG); bc = P.freeair_bcset(m, fs); cfg = P.freeair_config(k); w = P.pbwork(m, bc, cfg); C = SteadyCase(m, bc, cfg, fs, w; vortex=k["PB_VORTEX"] == :point)
R = deserialize(MODES); r = R[findfirst(x -> abs(x.alpha - ANG) < 1e-9, R)]; length(r.q) == C.n || error("not the same mesh")
z = r.modes[argmax([x.rem < 1e-6 && imag(x.lambda) >= 0 ? real(x.lambda) : -Inf for x in r.modes])]; v = real.(z.x); size_(s) = maximum(abs(r.q[S.cell(c, s)]) for c in 1:m.nc)
e = num("eps", .01)*max(size_(1), size_(2))/maximum(max(abs(v[S.cell(c, 1)]), abs(v[S.cell(c, 2)])) for c in 1:m.nc); q = r.q .+ SG*e .* v; for c in 1:m.nc, s in 4:5; j = S.cell(c, s); q[j] = max(q[j], .05r.q[j]); end
st = P.allocate_state(m); h, ar = P.PBRestartIO.read_pbrestart(joinpath(CASE, last(sort(filter(endswith(".pbrestart"), readdir(CASE)))))); for f in P.STATE_FIELDS; copyto!(getfield(st, f), ar[string(f)]); end; S.unpack!(st, C, q); P.set_farfield!(bc, m, fs, q[end]); st.dt = cfg.dt; st.dt_prev = cfg.dt; st.t = 0.0; st.nstep = 0
T = r.q[end]; w.turb === nothing || P.set_laminar!(w.turb, m, P.CPU()); println(m.nc, " cells; mode growth ", real(z.lambda), " Strouhal ", imag(z.lambda)/2pi, "; steady lift ", r.loads[1], "; circulation ", T, " -> ", q[end], "; eps ", SG*e); flush(stdout)
pv = P.PointVortex(; relax=1.0, every=1, G=q[end]); t0 = time(); io = open(OUT, "w"); n = Ref(0)
res = P.freeair_run!(st, m, bc, cfg, fs; wall_cap=1e6, vortex=pv, t_end=num("t", 40), history=io, work=w, on_step=(s, x, led) -> (n[] += 1; n[] % 20 == 1 && (@printf("t %.3f dt %.4f outer %d CL %.7f, %.0f s\n", x.t, x.dt, x.outer, x.CL, time() - t0); flush(stdout))))
close(io); println("ended ", res.loads.CL, " in ", round(time() - t0), " s")
