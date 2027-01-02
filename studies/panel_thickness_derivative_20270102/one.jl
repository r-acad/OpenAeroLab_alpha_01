# one.jl : how far do the two arithmetics agree, and does the double-precision copy converge to 1e-10?
using JXfoil, Printf; for tol in (1e-4, 1e-7, 1e-10), a in (4.0, 10.0); t = time(); r = solve_coupled_case_viscal(naca4_airfoil(12), a; reynolds = 6e6, check = :never, viscal_tol = tol, viscal_max_iter = 200)
    @printf("tol %.0e  %4.1f deg  C_L %.10f  C_D %.10f  converged %s  iterations %d  %.1f s\n", tol, a, r.cl, r.cd, r.provenance.converged, r.provenance.iterations, time() - t); end
