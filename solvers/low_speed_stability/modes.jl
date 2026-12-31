# modes.jl <solver folder> <run folder> <out .jls> [angles=12,12.5,...] [st=0,0.05,0.2] [m=60] [keep=8] : the steady flow of a march closed by Newton with the exact matrix (sensitivity.jl), followed over the angles given, and at each
# angle the small disturbances q exp(lambda t) of it nearest to the shifts sigma = i 2 pi St U/c: A q = lambda M q (rules in README.md). Unstable: Re(lambda) > 0. From global_modes.jl / cav_modes.jl (shift-invert Arnoldi).
#   julia --startup-file=no --threads=8 --project=<solver folder>/src/pbcav modes.jl ...
const SOLVER, CASE, OUT = ARGS[1:3]; include(joinpath(SOLVER, "src", "pbcav", "PBCav.jl")); include(joinpath(SOLVER, "src", "pbcav", "sensitivity.jl")); using .PBCav, .PBCavSensitivity, Serialization, Printf, LinearAlgebra, SparseArrays, Random
const P = PBCav; const S = PBCavSensitivity; const KV = Dict(split(a, '='; limit=2)[1] => split(a, '='; limit=2)[2] for a in ARGS[4:end]); nums(k, d) = parse.(Float64, split(get(KV, k, d), ','))
line(re) = (l = filter(contains(re), readlines(joinpath(CASE, "solver.log"))); isempty(l) ? "" : last(l)); env = Dict{String,String}()
let t = split(line(r"^PB KNOBS:"))[3:end]; for (i, x) in enumerate(t); (endswith(x, "(default)") || get(t, i + 1, "") == "(default)") && continue; k, v = split(x, "="; limit=2); env[k] = v; end; end
for k in ("PB_BACKEND", "PB_SPEED", "PB_SPEED_DEV", "PB_OUT_DIR", "PB_RESTART", "PB_CPL_GS", "PB_DOT", "PB_GRAPHS", "PB_SYNC"); delete!(env, k); end; env["PB_FOIL"] = joinpath(CASE, basename(env["PB_FOIL"]))
k, src = P.read_knobs(env); call = P.mesh_call(k, src); b0 = P.cblocks(P.generate_v1(call); label="pbcav"); rm_ = P.remap_spec(k); rm_ === nothing || (b0 = P.remap_columns(b0, rm_).blocks); b = P.freeair_blocks(P.refine_blocks(b0, k, call))
const A0 = Float64(k["PB_ALPHA"]); const m = P.build_faces(b); h, ar = P.PBRestartIO.read_pbrestart(joinpath(CASE, last(sort(filter(endswith(".pbrestart"), readdir(CASE)))))); h["meta"]["mesh_hashes"] == [P.freeair_mesh_signature(m)] || error("not the same mesh")
function case(a); fs = P.FreeStream(; alpha=a); bc = P.freeair_bcset(m, fs); cfg = P.freeair_config(k); w = P.pbwork(m, bc, cfg); P.set_laminar!(w.turb, m, P.CPU()); SteadyCase(m, bc, cfg, fs, w; vortex=k["PB_VORTEX"] == :point); end
C = case(A0); st = P.allocate_state(m); for f in P.STATE_FIELDS; copyto!(getfield(st, f), ar[string(f)]); end; q = flow_vector(C, st, h["meta"]["circulation"]); println(m.nc, " cells, vortex ", k["PB_VORTEX"], ", march at ", A0, " deg: ", first(line(r"^PB FREEAIR RESULT"), 150)); flush(stdout)
const PAT = S.Pattern(C)
include(joinpath(@__DIR__, "modes_core.jl"))
angles = nums("angles", string(A0)); sts = nums("st", "0,0.05,0.2"); res = []; qprev = q; aprev = A0; dqa = nothing; store = S.Store(S.Dual, C)
for a in angles
    global q, qprev, aprev, dqa, C, store
    if a != C.fs.alpha; C = case(a); store = S.Store(S.Dual, C); end
    guess = dqa === nothing ? q : q .+ (a - aprev) .* dqa; for i in 1:m.nc, s in 4:5; j = S.cell(i, s); guess[j] = max(guess[j], 0.2q[j]); end
    t = time(); N = try S.settle(C, store, PAT, guess, a; steps=parse(Int, get(KV, "steps", "14")), log=stdout); catch e; println("angle ", a, ": ", first(sprint(showerror, e), 400)); break; end
    x, _ = S.solve!(N.K, C, N.E.A, N.q, -N.E.by_angle[1], 1 ./ S.rowmax(N.E.A*Diagonal(S.sizes(C, N.q))); tol=1e-9, ok=1e-6); dqa = x; q = N.q; aprev = a; slope = N.E.by_angle[2] .+ N.E.dq'*x; N.K.L = nothing; GC.gc()
    @printf("angle %.3f: C_L %.6f C_D %.6f C_M %.6f, moved %s, dC_L/da %.5f per degree, %d steps, %.0f s\n", a, N.E.loads..., string(round.(N.moved; sigdigits=2)), slope[1], length(N.record) - 1, time() - t); flush(stdout); M = []
    for s in sts; sigma = im*2pi*s*C.fs.U/C.fs.chord; for z in modes_near(C, N.E.A, q, s == 0 ? 0 : sigma; m=parse(Int, get(KV, "m", "60")), keep=parse(Int, get(KV, "keep", "8"))); push!(M, (; st=s, z...)); @printf("   growth %+.5f  Strouhal %+.5f  remainder %.1e   (shift St %.3f)%s\n", real(z.lambda), imag(z.lambda)/2pi, z.rem, s, real(z.lambda) > 0 && z.rem < 1e-6 ? "   UNSTABLE" : ""); end; GC.gc(); flush(stdout); end
    push!(res, (; alpha=a, loads=N.E.loads, slope, q=copy(q), record=N.record, modes=M)); serialize(OUT, res)
end
println("peak memory GB ", Sys.maxrss()/2^30)
