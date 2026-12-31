# loss.jl <angle> ... : momentum loss of the upper side's layer, NACA 0012 at Re 6e6: the panel program JXfoil (its own two-equation layer and transition model) against the low-speed solver (k-omega SST), both with a short laminar nose (same stations)
# and both turbulent from the nose. JXfoil gives the momentum thickness T; for the solver T comes from the momentum equation along the wall, d(T U^2)/ds = Cf/2 - H (T U^2)/U dU/ds, with its stored friction and edge speed and with JXfoil's shape factor H
# (the lower station of the turbulent case stays at 5 %: one ahead of the stagnation point is never met and leaves the side laminar) at the same place (checked on JXfoil itself: column "again"). julia --project=<JXfoil> loss.jl 10 15
using JXfoil, Printf, TOML
const V = joinpath(@__DIR__, "../../../stall_test_set_20261227"); const RM = joinpath(V, "results/runs_m")
pts(f) = (P = [parse.(Float64, split(l)) for l in eachline(f) if length(split(l)) == 2 && all(x -> tryparse(Float64, x) !== nothing, split(l))]; ([p[1] for p in P], [p[2] for p in P]))
const F = JXfoil.Airfoil("naca0012", pts(joinpath(V, "sections/naca0012.dat"))...)
li(x, y, q) = (i = clamp(searchsortedlast(x, q), 1, length(x)-1); y[i] + (y[i+1]-y[i])*clamp((q-x[i])/(x[i+1]-x[i]), 0, 1))
function jx(a, xt, xb, eq)
    S = nothing; r = nothing
    for b in unique([4., 8., 10., 12., 13., 14., 15., a]); b > a && continue; q = JXfoil.solve_coupled_case_viscal(F, b; reynolds=6e6, ncrit=9., xtr_top=xt, xtr_bot=xb, model=JXfoil.BLModelParams(; equations=eq), (S === nothing ? (;) : (; continuation_seed=S))...); q.provenance.converged && (S = q); r = q; end
    u = r.upper; n = length(u.x); (s=u.x, x=u.xc, U=u.ue, T=[p.t for p in u.primary], H=[p.d/p.t for p in u.primary], cf=[u.secondary[i].cf*u.ue[i]^2 for i in 1:n], cl=r.cl, cd=r.cd, ok=r.provenance.converged, tr=(r.top_xtr, r.bot_xtr))
end
function sst(f)
    L = filter(l -> !startswith(l, "#"), readlines(f*".surface.csv")); h = strip.(split(L[1], ',')); D = [parse.(Float64, split(l, ',')) for l in L[2:end] if !isempty(l)]; c(n) = [d[findfirst(==(n), h)] for d in D]; x, y, p, q = c("x"), c("y"), c("Cp"), c("Cf")
    k = argmax(p); a = y[max(1, k-20)] > y[min(end, k+20)] ? collect(k:-1:1) : collect(k:length(x)); s = [0.; cumsum(hypot.(diff(x[a]), diff(y[a])))]; t = TOML.parsefile(f); (; s, x=x[a], U=sqrt.(max.(0, 1 .- p[a])), cf=abs.(q[a]), cl=t["cl"], cd=t["cd"])
end
function thick(s, U, cf, J, s0)                                             # T U^2 from s0 on, starting from JXfoil's value there (laminar, before the station)
    M = li(J.s, J.T, s0)*li(s, U, s0)^2; g = collect(range(s0, .99*min(J.s[end], s[end]), 20001)); O = zeros(length(g)); O[1] = M; u = [li(s, U, q) for q in g]
    for i in 2:length(g); d = g[i]-g[i-1]; b = li(J.s, J.H, (g[i]+g[i-1])/2)*log(u[i]/u[i-1]); M = M*exp(-b) + d*li(s, cf, (g[i]+g[i-1])/2)/2*exp(-b/2); O[i] = M; end; (g, O ./ u.^2)
end
for A in parse.(Float64, ARGS), (name, f) in (("short laminar nose", joinpath(RM, @sprintf("0012_plain_%05.2f.toml", A))), ("turbulent from the nose", joinpath(@__DIR__, @sprintf("0012_turb_%05.2f.toml", A))))
    lam = name[1] == 's'; xt, xb = lam ? parse.(Float64, split(TOML.parsefile(f)["trip"], ',')) : (1e-4, .05); J = jx(A, xt, xb, :rfoil); K = jx(A, xt, xb, :xfoil); R = sst(f)
    @printf("\nangle %.0f, %s: JXfoil lift %.4f drag %.5f (transition %.4f, %.4f, converged %s); with XFOIL's equations %.4f %.5f; solver %.4f %.5f\n", A, name, J.cl, J.cd, J.tr..., J.ok, K.cl, K.cd, R.cl, R.cd)
    s0 = lam ? .8*li(J.x[argmin(J.x):end], J.s[argmin(J.x):end], xt) : .01; (g, T) = thick(R.s, R.U, R.cf, J, s0); (g2, T2) = thick(J.s, J.U, J.cf, J, s0)
    println("   x/c    speed JX/solver   friction x1000 JX/solver   shape factor   T x 1e5: JXfoil  again  solver  solver/JXfoil")
    m = argmin(J.x); for x in (.005, .01, .0125, .015, .0175, .02, .025, .03, .04, .06, .1, .2, .3, .5, .7, .9); s = li(J.x[m:end], J.s[m:end], x); s > s0 || continue; r = li(g, T, s); t = li(J.s, J.T, s)
        @printf("  %.4f   %.3f %.3f       %6.2f %6.2f            %.2f        %7.2f %7.2f %7.2f   %.3f\n", x, li(J.s, J.U, s), li(R.s, R.U, s), 1e3li(J.s, J.cf, s), 1e3li(R.s, R.cf, s), li(J.s, J.H, s), 1e5t, 1e5li(g2, T2, s), 1e5r, r/t); end
end
