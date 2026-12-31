# The app's flow through the branch's module (sensitivity.jl) after the review of 30 December: one set of factors for all Newton steps and the adjoint, against the first driver's saved result (app.jl).
#   module_check.jl <solver folder> <folder of the app case (solver.log, state_checkpoint.pbrestart)> <saved result .jls>
const SOLVER, CASE, OLD = ARGS; include(joinpath(SOLVER, "src", "pbcav", "PBCav.jl")); include(joinpath(SOLVER, "src", "pbcav", "sensitivity.jl")); using .PBCav, .PBCavSensitivity, Serialization, Printf; const P = PBCav
line(re) = (l = filter(contains(re), readlines(joinpath(CASE, "solver.log"))); isempty(l) ? "" : last(l)); env = Dict{String,String}()
for t in split(line(r"^PB KNOBS:"))[3:end]; endswith(t, "(default)") && continue; k, v = split(t, "="; limit=2); env[k] = v; end
for k in ("PB_BACKEND", "PB_SPEED", "PB_SPEED_DEV", "PB_OUT_DIR", "PB_RESTART", "PB_CPL_GS", "PB_DOT", "PB_GRAPHS", "PB_SYNC"); delete!(env, k); end; env["PB_FOIL"] = joinpath(CASE, basename(env["PB_FOIL"]))
t = match(r"upper=([0-9.]+) .*lower=([0-9.]+)", line(r"^PB TRANSITION: predicted")); if t !== nothing; for k in ("PB_SST_NCRIT", "PB_SST_NCRIT_FRICTION"); delete!(env, k); end; env["PB_SST_LAMINAR"] = "$(t[1]),$(t[2])"; end
k, src = P.read_knobs(env); call = P.mesh_call(k, src); b0 = P.cblocks(P.generate_v1(call); label="pbcav"); rm_ = P.remap_spec(k); rm_ === nothing || (b0 = P.remap_columns(b0, rm_).blocks); b = P.freeair_blocks(P.refine_blocks(b0, k, call))
a = Float64(k["PB_ALPHA"]); fs = P.FreeStream(; alpha=a); m = P.build_faces(b); bc = P.freeair_bcset(m, fs); cfg = P.freeair_config(k); w = P.pbwork(m, bc, cfg); st = P.allocate_state(m)
h, ar = P.PBRestartIO.read_pbrestart(joinpath(CASE, "state_checkpoint.pbrestart")); h["meta"]["mesh_hashes"] == [P.freeair_mesh_signature(m)] || error("not the same mesh"); for f in P.STATE_FIELDS; copyto!(getfield(st, f), ar[string(f)]); end; G = h["meta"]["circulation"]
P.set_laminar!(w.turb, m, P.CPU()); println(m.nc, " cells, vortex ", k["PB_VORTEX"], ", stations ", P.transition_stations(w.turb.tr)); flush(stdout)
C = SteadyCase(m, bc, cfg, fs, w; vortex=k["PB_VORTEX"] == :point); q = flow_vector(C, st, G); T = @elapsed R = sensitivities(C, q; log=stdout); o = deserialize(OLD)
@printf("%.0f s, %d factorisations; moved %s\n", T, R.factorisations, R.moved); println("by angle ", R.by_angle, "\nby station ", R.by_station, "\nsaved: loads ", (o.cl, o.cd), " by angle ", o.dcl, " ", o.dcd)
println("adjoint against the saved one, lift and drag: ", maximum(abs, R.adjoint[:, 1] .- o.yl)/maximum(abs, o.yl), " ", maximum(abs, R.adjoint[:, 2] .- o.yd)/maximum(abs, o.yd)); println("peak memory GB ", Sys.maxrss()/2^30)
