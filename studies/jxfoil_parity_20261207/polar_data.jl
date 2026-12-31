# Polars for the picture (7 Dec 2026): JXfoil with free and forced transition. One line per point: tag, alpha, C_L, C_D, x_tr upper, lower.
#   julia --startup-file=no --project=<JXfoil of the worktree> polar_data.jl > polar_jx.txt
using JXfoil, Printf
n66 = load_airfoil(joinpath(@__DIR__, "sections", "n66.dat")); n12 = load_airfoil(joinpath(@__DIR__, "sections", "n12jx.dat"))
for (tag, af, re, xu, xl, as) in (("n66_free", n66, 3e6, 1.0, 1.0, collect(-2.0:0.5:8.0)), ("n66_30", n66, 3e6, 0.3, 0.3, collect(-2.0:0.5:8.0)),
                                  ("n66_05", n66, 3e6, 0.05, 0.05, collect(-2.0:0.5:8.0)), ("n12_005", n12, 6e6, 0.005, 0.005, collect(2.0:0.25:6.0)))
    for a in as                                            # each point from a cold start, as the executable's single ALFA
        q = solve_coupled_case_viscal(af, a; reynolds = re, ncrit = 9.0, xtr_top = xu, xtr_bot = xl)
        @printf("%s %.2f %.5f %.6f %.4f %.4f %s\n", tag, a, q.cl, q.cd, q.top_xtr, q.bot_xtr, q.provenance.converged)
    end
end
