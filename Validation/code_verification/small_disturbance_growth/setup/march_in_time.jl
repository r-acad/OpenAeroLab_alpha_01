# march_in_time.jl <solver folder> <run folder> <modes .jls> <angle> <out .csv> [eps=0.01] [dt=0.25] [t=60] [tol=1e-9]: the steady flow plus eps times its slowest mode, marched in time with the solver's own
# balances (second-order scheme, two steps back). The exact matrix at the steady flow, factored once, steers the iteration. steps.sh calls it.
const SOLVER, CASE, MODES, OUT = ARGS[1], ARGS[2], ARGS[3], ARGS[5]; const ANG = parse(Float64, ARGS[4])
include(joinpath(SOLVER, "src", "pbcav", "PBCav.jl")); include(joinpath(SOLVER, "src", "pbcav", "sensitivity.jl")); using .PBCav, .PBCavSensitivity, Serialization, Printf, LinearAlgebra, SparseArrays, Random
const P = PBCav; const S = PBCavSensitivity; const KV = Dict(split(a, '='; limit=2)[1] => split(a, '='; limit=2)[2] for a in ARGS[6:end]); num(k, d) = parse(Float64, get(KV, k, string(d)))
line(re) = (l = filter(contains(re), readlines(joinpath(CASE, "solver.log"))); isempty(l) ? "" : last(l)); env = Dict{String,String}()
let t = split(line(r"^PB KNOBS:"))[3:end]; for (i, x) in enumerate(t); (endswith(x, "(default)") || get(t, i + 1, "") == "(default)") && continue; k, v = split(x, "="; limit=2); env[k] = v; end; end
for k in ("PB_BACKEND", "PB_SPEED", "PB_SPEED_DEV", "PB_OUT_DIR", "PB_RESTART", "PB_CPL_GS", "PB_DOT", "PB_GRAPHS", "PB_SYNC"); delete!(env, k); end; env["PB_FOIL"] = joinpath(CASE, basename(env["PB_FOIL"]))
k, src = P.read_knobs(env); call = P.mesh_call(k, src); b0 = P.cblocks(P.generate_v1(call); label="pbcav"); rm_ = P.remap_spec(k); rm_ === nothing || (b0 = P.remap_columns(b0, rm_).blocks); b = P.freeair_blocks(P.refine_blocks(b0, k, call)); m = P.build_faces(b)
fs = P.FreeStream(; alpha=ANG); bc = P.freeair_bcset(m, fs); cfg = P.freeair_config(k); w = P.pbwork(m, bc, cfg); P.set_laminar!(w.turb, m, P.CPU()); C = SteadyCase(m, bc, cfg, fs, w; vortex=k["PB_VORTEX"] == :point)
include(joinpath(SOLVER, "..", "low_speed_stability", "modes_core.jl"))
R = deserialize(MODES); r = R[findfirst(x -> abs(x.alpha - ANG) < 1e-9, R)]; q0 = r.q; length(q0) == C.n || error("not the same mesh")
z = r.modes[argmax([x.rem < 1e-6 && imag(x.lambda) >= 0 ? real(x.lambda) : -Inf for x in r.modes])]; size_(s) = maximum(abs(q0[S.cell(c, s)]) for c in 1:m.nc)
e = num("eps", .01)*max(size_(1), size_(2))/maximum(max(abs(real(z.x[S.cell(c, 1)])), abs(real(z.x[S.cell(c, 2)]))) for c in 1:m.nc); const DT = num("dt", .25); const TOL = num("tol", 1e-9)
keep!(q) = (for c in 1:m.nc, s in 4:5; j = S.cell(c, s); q[j] = max(q[j], .05q0[j]); end; q); old = keep!(q0 .+ e .* real.(z.x .* exp(-z.lambda*DT))); q = keep!(q0 .+ e .* real.(z.x)); MD = massdiag(C)
const SD = S.Store(S.Dual, C); const PAT = S.Pattern(C); E = S.linearise(C, SD, PAT, q0, ANG); J = E.A - (1.5/DT)*spdiagm(0 => MD); sc = 1 ./ S.rowmax(J*Diagonal(S.sizes(C, q0))); t0 = time(); L = S.Factors(C, J, q0); GC.gc()
println(m.nc, " cells; mode growth ", real(z.lambda), " Strouhal ", imag(z.lambda)/2pi, "; steady lift ", E.loads[1], "; eps ", e, "; factors ", round(time() - t0), " s"); flush(stdout)
SF = S.Store(Float64, C); fresh = Ref(J); made = Ref(0)
"A new exact matrix at x for the step's equations; the factors stay and precondition GMRES."
renew!(x) = (fresh[] = S.linearise(C, SD, PAT, x, ANG).A - (1.5/DT)*spdiagm(0 => MD); made[] += 1)
 io = open(OUT, "w"); println(io, "t,CL,CD,CM,iterations,left"); l = S.balances(C, SF, q, ANG)[2]; println(io, join((0., l..., 0, 0.), ","))
for n in 1:round(Int, num("t", 60)/DT)
    global q, old; h = MD .* (2q .- .5old) ./ DT; x = 2q .- old; keep!(x); left = Inf; it = 0; loads = (0., 0., 0.); best = (Inf, x, loads, Int[]); lifts = Float64[]
    while true
        g, loads = S.balances(C, SF, x, ANG); g .+= h .- (1.5/DT) .* MD .* x; new = maximum(abs, sc .* g); push!(lifts, loads[1]); new < best[1] && (best = (new, copy(x), loads, findall(>(1e-6), abs.(sc .* g)))); (new <= TOL || it >= 10) && ((left, x, loads) = best[1:3]; break)
        new > .35left && renew!(x); left = new; d = S.krylov(y -> fresh[]*y, y -> S.solve(L, y), -g, sc; tol=1e-3, most=25)[1]
        for c in 1:m.nc, s in 4:5; j = S.cell(c, s); d[j] = max(d[j], -.9x[j]); end; x .+= (it >= 6 && new > TOL ? .5 : 1.) .* d; it += 1
    end
    println(io, join((n*DT, loads..., it, left), ",")); flush(io); n % 2 == 1 && (@printf("t %.2f CL %.7f  %d iterations, left %.1e, %d matrices, %.0f s\n", n*DT, loads[1], it, left, made[], time() - t0); flush(stdout)); if left > 1e-6
    # A step may stay open where a few cells flip between two branches of a model formula. It is accepted when at most OPEN entries are open and the lift of the last four tries agrees within LIFT (the signal is 4e-3)
    spread = maximum(lifts[end-3:end]) - minimum(lifts[end-3:end]); cells = unique(S.rowcell(C, j) for j in best[4])
    println("   t ", n*DT, ": closed to ", left, " only; ", length(best[4]), " entries open in cells ", first(cells, 8), " at ", [(round(m.xc[c]; digits=4), round(m.yc[c]; digits=4)) for c in first(cells, 8)], "; lift of the last tries within ", spread); flush(stdout)
    left > 2e-5 && !(length(best[4]) <= num("open", 60) && spread <= num("lift", 4e-6)) && (println("the step does not close"); break)
end
old, q = q, x; serialize(OUT*".jls", (; t=n*DT, q, old))
end
close(io); println("ended ", round(time() - t0), " s, peak memory GB ", Sys.maxrss()/2^30)
