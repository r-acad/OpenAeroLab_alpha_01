# final_trip.jl <case> <equations>: rule D3 with the final code of the branch, the tunnel's strips of the drag polars, 1-degree steps; the drag of :rfoil carries the correction already
using JXfoil, Printf; include("cases.jl"); const c, e = ARGS[1], Symbol(ARGS[2]); file = CASES[c][1]; re, xu, xl = TRIPS[c][1:3]; f = JXfoil.Airfoil(c, pts(file)...); M = BLModelParams(equations = e)
open("results/final_trip_$(c)_$e.csv", "w") do o; println(o, "alpha,cl,cd,cdcorr,xtu,xtl,conv,seconds"); S = nothing; top = -Inf
    for a in -3.:14.; t = time(); r = solve_coupled_case_viscal(f, a; reynolds = re, ncrit = 9., xtr_top = xu, xtr_bot = xl, model = M, continuation_seed = S); ok = r.provenance.converged
        @printf(o, "%.2f,%.5f,%.6f,%.6f,%.4f,%.4f,%d,%.1f\n", a, r.cl, r.cd, r.cd, r.top_xtr, r.bot_xtr, ok, time() - t); flush(o); ok || continue; S = r; top = max(top, r.cl); top > .5 && r.cl < .95top && break; end; end
