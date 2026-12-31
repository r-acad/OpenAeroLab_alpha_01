# Polars for the Mach-number picture (7 Dec 2026): NACA 0012 (sections/n12.dat), Re 3e6, free transition, Mach 0, 0.3, 0.5, 0.7.
# One line per point in the format of xfoil_case.sh, under a "# n12 3e6 <Mach> ..." header.
#   julia --startup-file=no --project=<JXfoil of the worktree> polar_mach_data.jl > polar_mach_jx.txt
using JXfoil, Printf
af = load_airfoil(joinpath(@__DIR__, "sections", "n12.dat"))
for m in (0.0, 0.3, 0.5, 0.7)
    println("# n12 3e6 ", m, " 1 1")
    for q in solve_coupled_polar_viscal(af, collect(0.0:0.5:5.0); reynolds = 3e6, ncrit = 9.0, sweep_anchor = 0.0, mach = m)
        @printf("a %7.3f  CL %7.4f  Cm %7.4f  CD %8.5f  xtr %6.4f %6.4f  %s\n", q.alpha_deg, q.cl, q.cm_c4, q.cd, q.top_xtr, q.bot_xtr, q.provenance.converged ? "" : "NOT CONVERGED " * string(q.provenance.status))
    end
    flush(stdout)
end
