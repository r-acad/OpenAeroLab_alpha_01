# polar.jl <case> <form> [trip]: panel method with the closure form, 1-deg steps from 0; CSV alpha,cl,cd,cdcorr,xtu,xtl,conv,seconds. trip: the tunnel's strips of the drag polars
using JXfoil, Printf; include("cases.jl"); const c, form = ARGS[1], ARGS[2]; const TR = "trip" in ARGS
file, re, xu, xl = CASES[c][1:4]; TR && ((re, xu, xl) = TRIPS[c][1:3])
ga, gb, k = FORMS[form]; JXfoil.RF.ga = ga; JXfoil.RF.gb = gb; JXfoil.RF.klag = k; const G = Float64(ga)^2*gb/(42.0841*2)
# Ramanujam et al. 2016 as in nfoil.py calc_force: momentum thickness referred to the free stream before Squire-Young
function corrected(cd); w = get(JXfoil.RFWAKE, cd, nothing); w === nothing && return NaN; th, ds, r = w; r < 1 || return cd; H1 = 3.15 + 1.72/(max(ds/th, 1.001) - 1); cd*(1 + (1 - r)*(r*(G*H1 - 1) - 1)); end
f = JXfoil.Airfoil(c, pts(file)...); o = open("results/$(TR ? "trip" : "free")_$(c)_$form.csv", "w"); println(o, "alpha,cl,cd,cdcorr,xtu,xtl,conv,seconds"); flush(o)
const T0 = time()
let S = nothing, top = -Inf
    for a in (TR ? (-3.:1.:14.) : (0.:1.:20.))
        t = time(); r = try; JXfoil.solve_coupled_case_viscal(f, a; reynolds=re, ncrit=9., (xu < 1 ? (; xtr_top=xu, xtr_bot=xl) : (;))..., (S === nothing ? (;) : (; continuation_seed=S))...); catch e; println(stderr, a, " ", first(sprint(showerror, e), 150)); nothing; end
        r === nothing && continue; ok = r.provenance.converged; @printf(o, "%.2f,%.5f,%.6f,%.6f,%.4f,%.4f,%d,%.1f\n", a, r.cl, r.cd, corrected(r.cd), r.top_xtr, r.bot_xtr, ok, time() - t); flush(o); empty!(JXfoil.RFWAKE)
        ok || continue; S = r; top = max(top, r.cl); ((top > .5 && r.cl < .95top) || time() - T0 > 1500) && break
    end
end; close(o); println(c, " ", form, TR ? " trip" : "", " done")
