# split.jl <case>: where the new check's time goes: the direct solve, the second one (iterations, whether it fell back on the start from rest) and the full climb where they disagree
using JXfoil, Printf; cd(@__DIR__); const c = ARGS[1]; include("cases.jl"); file, re, xu, xl = CASES[c][1:4]; f = JXfoil.Airfoil(c, pts(file)...); B = [parse.(Float64, split(l, ",")) for l in readlines("results/free_$(c)_base.csv")[2:end]]
M = BLModelParams(equations = :xfoil); FL = JXfoil._viscal_trip_flow(nothing, re, M, min(xu, 1.), min(xl, 1.), 0.)
s(a, S, v = false) = JXfoil._solve_coupled_case_viscal_impl(f, a; reynolds = re, ncrit = 9., model = M, flow = FL, converged_branch_verify = v, continuation_seed = S, capture_trace = false)[1]
good(r) = r.provenance.converged && isfinite(r.cl) && isfinite(r.cd); s(3., s(2., nothing)); s(2., nothing, true); T = zeros(3); K = zeros(Int, 3); fb = 0
let S = nothing; for b in B; a = b[1]; t = time(); d = s(a, nothing); t1 = time() - t; q = nothing; t2 = 0.; n2 = 0; back = false
    if S !== nothing; t = time(); q = s(a, S); t2 = time() - t; n2 = q.coupling_iterations; back = occursin("literal_fresh_start", q.provenance.failure_message); end
    ok = good(d) && (q === nothing || good(q) && abs(d.cl - q.cl) <= 1e-3 && abs(d.cd - q.cd) <= .01d.cd); t3 = 0.; r = d; ok || (t = time(); r = s(a, S, true); t3 = time() - t); global T .+= (t1, t2, t3); global K .+= (1, S !== nothing, !ok); global fb += back; good(r) && (S = r)
    @printf("%s %5.1f: direct %.2f s %3d it %d | second %.2f s %3d it %s | full %.2f s\n", c, a, t1, d.coupling_iterations, good(d), t2, n2, back ? "fell back" : q === nothing ? "-" : good(q) ? "own" : "bad", t3); end; end
@printf("%s SUM: direct %.1f s, second %.1f s (%d, %d fell back), full %.1f s (%d)\n", c, T[1], T[2], K[2], fb, T[3], K[3])
