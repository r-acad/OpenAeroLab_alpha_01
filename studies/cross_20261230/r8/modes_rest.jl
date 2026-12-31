# modes_rest.jl: modes_on.jl with the flow first carried to rest at the new angle by implicit time steps that grow from 1 to 20 c/U (`rested`), where Newton steps alone get stuck on switches
# modes_on.jl <solver folder> <run folder> <in .jls> <out .jls> <last angle> [step=0.25] [least=0.02] [m=60] [keep=8] : R8.md, carries modes.jl on past the angle where full Newton steps overshoot: the steady flow
#   from the last two flows of <in .jls>, Newton steps halved until the balances shrink, the angle's step halved after a failure and doubled after a quick success; the slowest modes at every angle
const SOLVER, CASE, IN, OUT = ARGS[1:4]; const LAST = parse(Float64, ARGS[5])
include(joinpath(SOLVER, "src", "pbcav", "PBCav.jl")); include(joinpath(SOLVER, "src", "pbcav", "sensitivity.jl")); using .PBCav, .PBCavSensitivity, Serialization, Printf, LinearAlgebra, SparseArrays, Random
const P = PBCav; const S = PBCavSensitivity; const KV = Dict(split(a, '='; limit=2)[1] => split(a, '='; limit=2)[2] for a in ARGS[6:end]); num(k, d) = parse(Float64, get(KV, k, string(d)))
line(re) = (l = filter(contains(re), readlines(joinpath(CASE, "solver.log"))); isempty(l) ? "" : last(l)); env = Dict{String,String}()
let t = split(line(r"^PB KNOBS:"))[3:end]; for (i, x) in enumerate(t); (endswith(x, "(default)") || get(t, i + 1, "") == "(default)") && continue; k, v = split(x, "="; limit=2); env[k] = v; end; end
for k in ("PB_BACKEND", "PB_SPEED", "PB_SPEED_DEV", "PB_OUT_DIR", "PB_RESTART", "PB_CPL_GS", "PB_DOT", "PB_GRAPHS", "PB_SYNC"); delete!(env, k); end; env["PB_FOIL"] = joinpath(CASE, basename(env["PB_FOIL"]))
k, src = P.read_knobs(env); call = P.mesh_call(k, src); b0 = P.cblocks(P.generate_v1(call); label="pbcav"); rm_ = P.remap_spec(k); rm_ === nothing || (b0 = P.remap_columns(b0, rm_).blocks); b = P.freeair_blocks(P.refine_blocks(b0, k, call))
const m = P.build_faces(b)
function case(a); fs = P.FreeStream(; alpha=a); bc = P.freeair_bcset(m, fs); cfg = P.freeair_config(k); w = P.pbwork(m, bc, cfg); P.set_laminar!(w.turb, m, P.CPU()); SteadyCase(m, bc, cfg, fs, w; vortex=k["PB_VORTEX"] == :point); end
const RES = Any[deserialize(IN)...]; length(RES) >= 2 || error("two flows are needed"); C = case(RES[end].alpha); C.n == length(RES[end].q) || error("not the same mesh")
const PAT = S.Pattern(C); include(joinpath(@__DIR__, "modes_core.jl"))
positive!(q, ref, share) = (for i in 1:m.nc, s in 4:5; j = S.cell(i, s); q[j] = max(q[j], share*ref[j]); end; q)
"Newton steps halved until the 2-norm of the balances (rows scaled at the step's start) falls; the flow, the last matrix, its factors and the balances before every step."
function braked(C, guess, a; steps=25, goal=1e-11)
    store = S.Store(S.Dual, C); SF = S.Store(Float64, C); q = copy(guess); K = S.Kept(nothing, 0); record = Float64[]
    while true
        E = S.linearise(C, store, PAT, q, a); s = 1 ./ S.rowmax(E.A*Diagonal(S.sizes(C, q))); push!(record, maximum(abs, s .* E.r)); n0 = norm(s .* E.r)
        @printf("  Newton %d, largest balance %.2e, norm %.2e, CL %.7f CD %.7f\n", length(record) - 1, record[end], n0, E.loads[1], E.loads[2]); flush(stdout)
        record[end] <= goal && return (; q, E, K, record); (length(record) > steps || !isfinite(n0)) && return nothing
        d, _ = S.solve!(K, C, E.A, q, -E.r, s; tol=1e-8, ok=1e-6); f = 1.; best = (Inf, 0.)
        while f >= 1/64
            t = positive!(q .+ f .* d, q, .1); n = norm(s .* S.balances(C, SF, t, a)[1]); isfinite(n) && n < best[1] && (best = (n, f)); n <= (1 - .1f)*n0 && break; f /= 2
        end
        nopen = count(>(1e-6), abs.(s .* E.r)); best[1] < n0 || record[end] < 1e-9 || (record[end] < 1e-3 && nopen <= 60 ? (println("  steady but for ", nopen, " entries that flip between two branches"); return (; q, E, K, record)) : (println("  no shorter step helps (", best, "), ", nopen, " entries open"); return nothing)); f = best[2] == 0 ? 1. : best[2]; f < 1 && println("  step x ", f); q = positive!(q .+ f .* d, q, .1)
    end
end
"The flow q at angle a carried to rest by backward Euler steps r(x) = M (x - q)/dt with exact matrices, dt growing up to `top`; nothing if a step does not close even at dt 0.05. Large steps damp every slow mode, growing ones too: rest says that a steady flow exists, the modes say whether it is stable."
function rested(C, q0, a; most=num("most", 400), top=num("top", 20), goal=num("rest", 1e-7))
    store = S.Store(S.Dual, C); SF = S.Store(Float64, C); MD = massdiag(C); D = spdiagm(0 => MD); q = copy(q0); t = 0.; dt = num("dt", 1); L = nothing; Ldt = 0.; n = 0; t0 = time()
    A = S.linearise(C, store, PAT, q, a).A; s = 1 ./ S.rowmax(A*Diagonal(S.sizes(C, q))); J = A
    while t < most
        if L === nothing || dt > 2.6Ldt || dt < Ldt/2.6; L = nothing; GC.gc(); A = S.linearise(C, store, PAT, q, a).A; J = A - (1/dt)*D; L = S.Factors(C, J, q); Ldt = dt; end
        J = A - (1/dt)*D; x = copy(q); it = 0; left = Inf; lifts = Float64[]; best = (Inf, x, (0., 0., 0.), 0)
        while true
            g, l = S.balances(C, SF, x, a); g .-= (MD ./ dt) .* (x .- q); new = maximum(abs, s .* g); push!(lifts, l[1]); new < best[1] && (best = (new, copy(x), l, count(>(1e-6), abs.(s .* g))))
            (new <= 1e-8 || it >= 9 || !isfinite(new)) && break
            if new > .35left; A = S.linearise(C, store, PAT, x, a).A; J = A - (1/dt)*D; end; left = new
            d = S.krylov(y -> J*y, y -> S.solve(L, y), -g, s; tol=1e-3, most=40)[1]; for c in 1:m.nc, k in 4:5; j = S.cell(c, k); d[j] = max(d[j], -.9x[j]); end; x .+= (it >= 5 ? .5 : 1.) .* d; it += 1
        end
        spread = maximum(lifts[max(1, end-3):end]) - minimum(lifts[max(1, end-3):end])
        if !(best[1] <= 1e-5 || (best[4] <= 60 && spread <= 1e-4)); dt /= 2; @printf("   t %.1f: a step of %.2f does not close (%.1e, %d entries, lift within %.1e)\n", t, 2dt, best[1], best[4], spread); flush(stdout); dt < .05 && return nothing; continue; end
        q = best[2]; t += dt; n += 1; still = maximum(abs, s .* S.balances(C, SF, q, a)[1]); n % 5 == 0 && (@printf("   t %.1f dt %.2f CL %.7f CD %.7f, %d iterations, left %.1e (%d entries); steady balances %.1e, %.0f s\n", t, dt, best[3][1], best[3][2], it, best[1], best[4], still, time() - t0); flush(stdout))
        still <= goal && break; it <= 5 && (dt = min(1.5dt, top))
    end
    @printf("   at rest after %.1f c/U, %d steps, %.0f s\n", t, n, time() - t0); q
end
let h = num("step", .25), a = RES[end].alpha, tprev = nothing
    while a < LAST - 1e-9
        global C; aim = min(a + h, LAST); r, p = RES[end], RES[end-1]; C = case(aim); t0 = time(); SF = S.Store(Float64, C)
        secant = (r.q .- p.q) ./ (r.alpha - p.alpha); guesses = [r.q .+ (aim - a) .* secant]; hasproperty(r, :dq) && push!(guesses, r.q .+ (aim - a) .* r.dq)      # the curve through the last two flows; the tangent; both with the bend
        hasproperty(r, :dq) && push!(guesses, r.q .+ (aim - a) .* r.dq .+ (aim - a)^2 .* (r.dq .- secant) ./ (r.alpha - p.alpha)); foreach(g -> positive!(g, r.q, .2), guesses)
        left = [maximum(abs, S.balances(C, SF, g, aim)[1]) for g in guesses]; g = guesses[argmin(left)]
        @printf("angle %.4f from %.4f (guess %d of %d)\n", aim, a, argmin(left), length(guesses)); N = try (g = rested(C, g, aim)) === nothing ? nothing : braked(C, g, aim); catch e; println("  ", first(sprint(showerror, e), 300)); nothing; end
        if N === nothing; h /= 2; GC.gc(); h < num("least", .02) && (println("no steady flow found beyond ", a); break); continue; end
        dq, _ = S.solve!(N.K, C, N.E.A, N.q, -N.E.by_angle[1], 1 ./ S.rowmax(N.E.A*Diagonal(S.sizes(C, N.q))); tol=1e-9, ok=1e-6); slope = N.E.by_angle[2] .+ N.E.dq'*dq; N.K.L = nothing; GC.gc()
        @printf("angle %.4f: C_L %.6f C_D %.6f C_M %.6f, dC_L/da %.5f per degree, %d steps, %.0f s\n", aim, N.E.loads..., slope[1], length(N.record) - 1, time() - t0); flush(stdout); M = []
        for z in modes_near(C, N.E.A, N.q, 0; m=Int(num("m", 60)), keep=Int(num("keep", 8))); push!(M, (; st=0., z...)); @printf("   growth %+.5f  Strouhal %+.5f  remainder %.1e%s\n", real(z.lambda), imag(z.lambda)/2pi, z.rem, real(z.lambda) > 0 && z.rem < 1e-6 ? "   UNSTABLE" : ""); end
        flush(stdout); push!(RES, (; alpha=aim, loads=N.E.loads, slope, q=copy(N.q), dq, record=N.record, modes=M)); serialize(OUT, RES); a = aim; length(N.record) <= 6 && (h = min(2h, .5)); GC.gc()
    end
end
println("peak memory GB ", Sys.maxrss()/2^30)
