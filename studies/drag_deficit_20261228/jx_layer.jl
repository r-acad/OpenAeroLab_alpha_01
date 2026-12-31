# jx_layer.jl CASE LIFT [ncrit xtr_upper xtr_lower [tag]]: the panel method's boundary layer at a given lift, with transition no later than the two stations given (chords): results/layer/jx_<case>_<lift><tag>.csv = side,s,x,ue,theta,H,cf_inf (wall friction over the free-stream dynamic pressure),turb
using JXfoil, Printf
include("cases.jl")
function main(c, cl, n, xu, xl, tag)
    file, re, _ = CASES[c]; f = JXfoil.Airfoil(c, pts(joinpath(@__DIR__, file))...); S = nothing
    run(a) = (r = JXfoil.solve_coupled_case_viscal(f, a; reynolds=re, ncrit=n, xtr_top=xu, xtr_bot=xl, (S === nothing ? (;) : (; continuation_seed=S))...); r.provenance.converged || error("not converged at $a"); S = r; r)
    a0, a1 = (cl - .35)/.11, (cl - .35)/.11 + .5; r0 = run(a0); r1 = run(a1)
    for _ in 1:8; abs(r1.cl - cl) < 2e-4 && break; a = a1 + (cl - r1.cl)*(a1 - a0)/(r1.cl - r0.cl); a0, r0 = a1, r1; a1 = a; r1 = run(a1); end
    r = r1; mkpath(joinpath(@__DIR__, "results", "layer"))
    open(joinpath(@__DIR__, "results", "layer", @sprintf("jx_%s_%.3f%s.csv", c, cl, tag)), "w") do o; @printf(o, "# alpha %.4f cl %.5f cd %.6f xtr %.4f %.4f N %g\nside,s,x,ue,theta,H,cf_inf,turb\n", a1, r.cl, r.cd, r.top_xtr, r.bot_xtr, n)
        for (k, q) in (("upper", r.upper), ("lower", r.lower)), i in eachindex(q.x); p, z = q.primary[i], q.secondary[i]; println(o, join((k, q.x[i], q.xc[i], q.ue[i], p.t, p.d/p.t, z.cf*q.ue[i]^2, q.mode[i]), ',')); end; end
    @printf("%s lift %.4f alpha %.3f drag %.6f transition %.4f %.4f N %g %s\n", c, r.cl, a1, r.cd, r.top_xtr, r.bot_xtr, n, tag)
end
A = ARGS; main(A[1], parse(Float64, A[2]), length(A) > 2 ? parse(Float64, A[3]) : 9., length(A) > 3 ? parse(Float64, A[4]) : 1., length(A) > 4 ? parse(Float64, A[5]) : 1., length(A) > 5 ? A[6] : "")
