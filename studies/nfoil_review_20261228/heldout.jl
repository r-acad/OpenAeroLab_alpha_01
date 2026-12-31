# heldout.jl <section> <xfoil|rfoil>: polars of a held-out NACA section at its two Reynolds numbers, -4 to 24 degrees, new check; results/held_<section>_<equations>.csv: re,alpha,cl,cd,conv,seconds
using JXfoil, Printf; const c, eq = ARGS; f = length(c) == 5 ? xfoil_naca5_airfoil(parse(Int, c)) : xfoil_naca4_airfoil(parse(Int, c)); cd(@__DIR__)
o = open("results/held_$(c)_$eq.csv", "w"); println(o, "re,alpha,cl,cd,conv,seconds"); R = [split(l, ",") for l in eachline("measured/held_out.csv") if startswith(l, c * ",")]
for r in R; re = parse(Float64, r[2]); for A in (0.:24., -1.:-1.:-4.); seed = nothing; for a in A; t = time(); q = solve_coupled_case_viscal(f, a; reynolds = re, ncrit = 9., model = BLModelParams(equations = Symbol(eq)), continuation_seed = seed); ok = q.provenance.converged; ok && (seed = q)
    @printf(o, "%.2e,%.2f,%.5f,%.6f,%d,%.2f\n", re, a, q.cl, q.cd, ok, time() - t); flush(o); end; end; end
