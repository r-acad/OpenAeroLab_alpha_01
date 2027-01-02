# check.jl <free|strips> <copy|delivered> : PLAN.md. Derivatives of viscous lift and moment by thickness, camber, incidence, from viscal_derivatives; in the double-precision copy also central differences at seven steps.
using JXfoil, Printf
const STRIPS, COPY = ARGS[1] == "strips", ARGS[2] == "copy"; const TOL, IT = COPY ? (1e-10, 200) : (1e-4, 80); const HS = (1e-2, 3e-3, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7)
for (code, re, a) in ((12, 6e6, 4.), (12, 6e6, 10.), (4412, 3e6, 2.), (4412, 3e6, 8.))
    f = naca4_airfoil(code); n = length(f.x); camber = .01 .* sin.(pi .* clamp.(f.x, 0, 1)); mean = code == 12 ? zeros(n) : nothing
    # thickness: each point's distance from the mean line of the four-digit section, so that camber stays; for NACA 0012 simply y
    yc(x) = x < .4 ? .04/.16*(.8x - x^2) : .04/.36*(.2 + .8x - x^2); thick = code == 12 ? copy(f.y) : f.y .- yc.(f.x)
    kw = (; reynolds = re, ncrit = 9.0, (STRIPS ? (xtr_top = .1, xtr_bot = .1) : (;))...); s(y, al) = solve_coupled_case_viscal(Airfoil(f.name, f.x, y), al; check = :never, viscal_tol = TOL, viscal_max_iter = IT, kw...)
    r = s(f.y, a); g = viscal_derivatives(dual_airfoil(f, zeros(n, 2), hcat(thick, camber); extra = 1), dual_scalar(a, 3, 3), r; viscal_tol = TOL, viscal_max_iter = IT, deriv_tol = COPY ? 1e-9 : 1e-5, deriv_max_iter = 120, kw...)
    @printf("CASE NACA %04d Re %.0e %.0f deg %s %s: C_L %.8f C_m %.8f transition %.5f %.5f converged %s; derivative %s, %d iterations, last change %.1e, mismatch %.1e\n", code, re, a, ARGS[1], ARGS[2], r.cl, r.cm_c4, r.top_xtr, r.bot_xtr, r.provenance.converged, g.status, g.iterations, g.change, g.cl_mismatch)
    for (k, name) in enumerate(("thickness", "camber", "incidence")); dl, dm = jx_gradient(g.cl)[k], jx_gradient(g.cm)[k]; @printf("  %-9s derivative  dC_L %+.8f  dC_m %+.8f\n", name, dl, dm); COPY || continue
        for h in HS; p, m = (k == 3 ? s(f.y, a + q*h) : s(f.y .+ q*h .* (k == 1 ? thick : camber), a) for q in (1, -1)); ok = p.provenance.converged && m.provenance.converged; ql, qm = (p.cl - m.cl)/2h, (p.cm_c4 - m.cm_c4)/2h
            @printf("  %-9s step %.0e  dC_L %+.8f (%+8.3f %%)  dC_m %+.8f (%+8.3f %%)  transition %.6f %.6f %s\n", name, h, ql, 100(ql - dl)/abs(dl), qm, 100(qm - dm)/abs(dm), (p.top_xtr - m.top_xtr)/2h, (p.bot_xtr - m.bot_xtr)/2h, ok ? "" : "NOT CONVERGED"); end; end; flush(stdout); end
