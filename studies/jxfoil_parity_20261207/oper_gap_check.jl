using JXfoil, Printf
d = ARGS[1]
p(tag, r) = @printf("%s a %7.3f CL %7.4f CD %8.5f xtr %6.4f %6.4f %s\n", tag, r.alpha_deg, r.cl, r.cd, r.top_xtr, r.bot_xtr, r.provenance.converged ? "" : "NOT CONVERGED")
c9 = load_airfoil(joinpath(d, "c9.dat")); n66 = load_airfoil(joinpath(d, "n66.dat"))
for a in (3.470, 3.472); p("JX c9 cold", solve_coupled_case_viscal(c9, a; reynolds = 1e6, ncrit = 9.0)); end
foreach(r -> p("JX c9 seq ", r), solve_coupled_polar_viscal(c9, [3.0, 3.2, 3.4, 3.47, 3.472, 3.5]; reynolds = 1e6, ncrit = 9.0, sweep_anchor = 3.0))
for a in (7.982, 7.990); p("JX n66 cold", solve_coupled_case_viscal(n66, a; reynolds = 2.5e6, ncrit = 9.0, xtr_top = 0.3, xtr_bot = 0.6)); end
for a in (2.296, 2.299); p("JX c9 M cold", solve_coupled_case_viscal(c9, a; reynolds = 1.29099e6, ncrit = 9.0, mach = 0.38730)); end
