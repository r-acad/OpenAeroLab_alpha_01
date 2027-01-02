# rest_quot_closed.jl : central differences of plain solves of the double-precision copy at the closed-edge points of rest_closed.jl that have no derivative from the copy (rule E2).   julia --project=<double copy> rest_quot_closed.jl
include(joinpath(@__DIR__, "..", "..", "TEMP_DELETEABLE", "ld1", "solvers", "low_speed_design", "section.jl"))
include(joinpath(@__DIR__, "..", "..", "memory", "project_docs", "_records", "2027-01-01_reviews", "L", "cases.jl"))
const f0 = section(zeros(NV)); const dT, dB = directions(f0)
for (cl, a) in ((.400, 4.04770895), (.402, 4.06999816), (.410, 4.15437896), (.420, 4.26342367))
    solve(v) = solve_coupled_case_viscal(Airfoil("s", f0.x, f0.y .+ v[1].*dT .+ v[2].*dB), a + v[3]; check=:never, reynolds=RE, ncrit=NCRIT, model=JX_MODEL, viscal_tol=1e-10, viscal_max_iter=300)
    for k in 1:3, h in (k == 3 ? (2e-2, 1e-2, 5e-3, 2e-3) : (4e-3, 2e-3, 1e-3, 5e-4))
        e = zeros(3); e[k] = h; p = solve(e); m = solve(-e); ok = p.provenance.converged && m.provenance.converged
        @printf("lift %.3f  %-12s step %.0e  lift %+.7f  moment %+.7f  %s %s\n", cl, DIRS[k], h, (p.cl - m.cl)/2h, (p.cm_c4 - m.cm_c4)/2h, ok ? "" : "NOT CONVERGED", stations(p) == stations(m) ? "same stations" : "stations differ"); flush(stdout)
    end
end
