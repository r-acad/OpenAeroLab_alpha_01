# stress.jl <name[_2|_3]> [from] [to] : the eddies' shear and strength over the hump in the free layer beside the tunnel's: at each station the greatest -uw, its height, and uu, ww there (x 1000, over U^2), the layer's thickness DU/(du/dz) there; a run's patches are read as runs of their own (h300q_3)
include("read_hump.jl"); const A = parse(Float64, get(ARGS, 2, "10")); const B = parse(Float64, get(ARGS, 3, "20")); r = load(ARGS[1]); S, _ = means(r, A, B); const LAST = endswith(ARGS[1], "_2") || endswith(ARGS[1], "_3") ? 3 : 0
println(ARGS[1], ": ", r.nx, " x ", r.nz, " cells of 1/", r.M, ", x ", round(r.x0, digits=3), " to ", round(r.x0 + r.nx/r.M, digits=3)); println("   x     ours: -uw    at     uu     ww  thickness |  tunnel: -uw   at     uu     ww  thickness")
thick(z, u) = (g = maximum((u[i+2] - u[i-2])/(z[i+2] - z[i-2]) for i in 3:length(z)-2); (maximum(u) - minimum(u))/g)
for x in (.6, .65, .66, .67, .68, .69, .7, .72, .75, .8, .85, .9, 1., 1.1, 1.2, 1.3)
    i = round(Int, (x - r.x0)*r.M + .5); 3 + LAST <= i <= r.nx - 2 - LAST || continue; K = [k for k in 1:r.nz-LAST if r.vol[i, k] > 0 && (k - .5 - r.base)/r.M < .2]; length(K) > 8 || continue; K = K[3:end]; w = max(1, round(Int, .004r.M)); J = max(1, i-w):min(r.nx, i+w)
    av(f, k) = (V = [f(a, k) for a in J if r.vol[a, k] > 0]; sum(V)/length(V)/r.U^2); uw = [-av((a, k) -> S[a, k, 8] - S[a, k, 1]*S[a, k, 3], k) for k in K]; q = argmax(uw); k = K[q]
    e = haskey(EXP, x) ? EXP[x] : nothing; s = e === nothing ? "" : (o = sort(e; by=p -> p[2]); p = o[argmax([-p[7] for p in o])]; @sprintf("%10.1f %6.3f %6.1f %6.1f  %6.4f", -1e3p[7], p[2], 1e3p[5], 1e3p[6], thick([p[2] for p in o], [p[3] for p in o])))
    @printf("%5.2f %11.1f %6.3f %6.1f %6.1f  %6.4f   |%s\n", x, 1e3uw[q], (k - .5 - r.base)/r.M, 1e3av((a, k) -> S[a, k, 5] - S[a, k, 1]^2, k), 1e3av((a, k) -> S[a, k, 7] - S[a, k, 3]^2, k), thick([(k - .5 - r.base)/r.M for k in K], [S[i, k, 1]/r.U for k in K]), s)
end
