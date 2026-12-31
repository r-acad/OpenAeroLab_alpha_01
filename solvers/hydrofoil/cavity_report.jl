# The cavity of a saved state: where the vapour sits along the suction side (void fraction of the wall cells and of the whole
# column), its length by two thresholds, its largest thickness, the wall pressure in it, and the loads.
#   julia --startup-file=no --threads=4 --project=src cavity_report.jl <tag> ...
include(joinpath(@__DIR__, "cav_lin.jl"))
for tag in ARGS
    S = deserialize(joinpath(RESULTS, tag, "state.jls")); P = S.par; G = Geo(S.X, S.Y, S.NIW, S.NIF, S.kind); q = S.q
    foreach(println, follow_wall_keys!(S))                              # (W1.12 step 2, cav_lin.jl wall_keys) a state made under a wall key: its options
    xs = [G.X[i, 1] for i in G.NIW+1:G.NIW+G.NIF+1]; ile = argmin(xs) + G.NIW                      # first foil cell of the suction side
    voidof(i, j) = q[4, i, j] > 0 ? void(P, eos(P, q[1, i, j], q[4, i, j])[1], q[4, i, j]) : 0.0
    cols = ile:G.NIW+G.NIF; xc = [0.5 * (G.X[i, 1] + G.X[i+1, 1]) for i in cols]
    wall = [voidof(i, 1) for i in cols]; colmax = [maximum(voidof(i, j) for j in 1:G.NJ) for i in cols]
    thick(i, th) = (js = [j for j in 1:G.NJ if voidof(i, j) > th]; isempty(js) ? 0.0 : G.wd[i, maximum(js)] + 0.5 * G.vol[i, maximum(js)] / hypot(G.Sjx[i, maximum(js)], G.Sjy[i, maximum(js)]))
    span(v, th) = (k = findall(>(th), v); isempty(k) ? (NaN, NaN, 0) : (xc[first(k)], xc[last(k)], length(k)))
    cp = [(eos(P, q[1, i, 1], q[4, i, 1])[1] - P.pref) / P.qinf for i in cols]
    wall_keys() && (pw = wall_fluxes(Cav(G, P), q).pw; cp = [(pw[i-G.NIW] - P.pref) / P.qinf for i in cols])   # (wall keys) the residual's own wall pressure
    a1, b1, n1 = span(colmax, 0.1); a5, b5, n5 = span(colmax, 0.5); aw, bw, nw = span(wall, 0.5)
    tmax = maximum(thick(i, 0.1) for i in cols); L = S.loads
    @printf("%s: sigma %.3f, ratio %.0f, mach %.3g; C_L %.5f C_D %.6f vapour volume %.3e\n", tag, P.sigma, P.ratio, P.mach, L.cl, L.cd, L.vapour)
    @printf("   cavity (void fraction above 0.1 anywhere in the column): x/c %.4f to %.4f, length %.4f chord over %d cells; above 0.5: %.4f to %.4f (%d cells); wall cells above 0.5: %.4f to %.4f (%d cells)\n",
        a1, b1, b1 - a1, n1, a5, b5, n5, aw, bw, nw)
    @printf("   largest thickness (void above 0.1) %.5f chord; largest void fraction %.3f; lowest wall Cp %.4f (-sigma = %.4f); Cp of the wall cells inside the cavity: %.4f to %.4f\n",
        tmax, maximum(colmax), minimum(cp), -P.sigma, n1 > 0 ? minimum(cp[findall(>(0.1), colmax)]) : NaN, n1 > 0 ? maximum(cp[findall(>(0.1), colmax)]) : NaN)
end
