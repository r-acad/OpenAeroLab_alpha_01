# probe410.jl : the point of rest_closed.jl (lift 0.410) whose derivative is wrong: what the function's own re-solve finds, and how the derivative moves with its tolerances.   julia --project=<JXfoil> probe410.jl
include(joinpath(@__DIR__, "..", "..", "TEMP_DELETEABLE", "ld1", "solvers", "low_speed_design", "section.jl"))
include(joinpath(@__DIR__, "..", "..", "memory", "project_docs", "_records", "2027-01-01_reviews", "L", "cases.jl"))
const f0 = section(zeros(NV)); const n0 = length(f0.x); const dT, dB = directions(f0)
for cl in (.410, .398)
    q = jx(zeros(NV), cl); r = q.r; @printf("plain: angle %.8f lift %.8f drag %.8f moment %.8f transition %.6f %.6f\n", q.a, r.cl, r.cd, r.cm_c4, r.top_xtr, r.bot_xtr)
    for (match, dt) in ((2e-3, 1e-4), (2e-3, 1e-6), (2e-4, 1e-4), (5e-5, 1e-6))
        g = viscal_derivatives(dual_airfoil(f0, zeros(n0, 2), hcat(dT, dB); extra=1), dual_scalar(q.a, 3, 3), r; reynolds=RE, ncrit=NCRIT, model=JX_MODEL, deriv_tol=dt, deriv_max_iter=300, cl_match_tol=match)
        println("match $match tol $dt: ", g.status, "  ", filter(p -> p[1] in (:mismatch, :cl_mismatch, :iterations, :deriv_residual, :recheck, :iters, :resid), collect(pairs(Base.structdiff(g, (; state=0, flow=0))))))
        g.state === nothing && continue; @printf("   its lift %.8f drag %.8f  slopes of lift %s  of moment %s\n", jx_value(g.cl), jx_value(wake_drag(g.state, g.flow)), join([@sprintf("%+.5f", v) for v in jx_gradient(g.cl)], " "), join([@sprintf("%+.5f", v) for v in jx_gradient(g.cm)], " ")); flush(stdout)
    end
end
