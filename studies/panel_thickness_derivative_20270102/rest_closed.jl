# rest_closed.jl <label> [double] : the points the design loop really failed on: NACA 0015 with a CLOSED edge (the loop's own outline), Re 3 million, free, fixed lift. rest.jl has the open-edge section by mistake.
# `double` takes the angles from results/rest_closed_now.txt.      julia --project=<JXfoil> rest_closed.jl <label> [double]
include(joinpath(@__DIR__, "..", "..", "TEMP_DELETEABLE", "ld1", "solvers", "low_speed_design", "section.jl"))
include(joinpath(@__DIR__, "..", "..", "memory", "project_docs", "_records", "2027-01-01_reviews", "L", "cases.jl")); const DOUBLE = length(ARGS) > 1; const TOL = DOUBLE ? (; viscal_tol=1e-10, viscal_max_iter=300) : (;)
const f0 = section(zeros(NV)); const n0 = length(f0.x); const dT, dB = directions(f0)
const ANG = DOUBLE ? Dict(parse(Float64, m[1]) => parse(Float64, m[2]) for m in eachmatch(r"lift ([\d.]+) angle ([\d.]+)", read(joinpath(@__DIR__, "results", "rest_closed_now.txt"), String))) : nothing
for cl in (.390, .398, .400, .402, .410, .420)
    t = time(); a, r = DOUBLE ? (ANG[cl], solve_coupled_case_viscal(f0, ANG[cl]; reynolds=RE, ncrit=NCRIT, model=JX_MODEL, check=:never, TOL...)) : (q = jx(zeros(NV), cl); (q.a, q.r))
    g = viscal_derivatives(dual_airfoil(f0, zeros(n0, 2), hcat(dT, dB); extra=1), dual_scalar(a, 3, 3), r; reynolds=RE, ncrit=NCRIT, model=JX_MODEL, TOL..., deriv_tol=DOUBLE ? 1e-9 : 1e-4, deriv_max_iter=120, cl_match_tol=2e-3)
    v(x) = g.state === nothing ? "-" : join([@sprintf("%+.7f", y) for y in jx_gradient(x)], " ")
    @printf("lift %.3f angle %.8f  %-7s conv %-5s %-22s C_L %.7f | %s | %s  %.0f s\n", cl, a, ARGS[1], r.provenance.converged, g.status, r.cl, v(g.cl), v(g.cm), time() - t); flush(stdout)
end
