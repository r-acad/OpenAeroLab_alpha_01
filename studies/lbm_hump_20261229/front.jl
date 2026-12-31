# front.jl [from] [to] : the layer over the hump's front on both sides of the patch's edge (x 0.35): k300 (300 cells a chord), p300a in the box and in its patch, k600. Heights over the wall in chords; all speeds over U.
include("read_hump.jl"); a, b = parse(Float64, get(ARGS, 1, "7.5")), parse(Float64, get(ARGS, 2, "20"))
R = [(n, (r = load(f); (r, means(r, a, b)...))) for (n, f) in (("k300", "k300"), ("p box", "p300a"), ("p fine", "p300a_2"), ("k600", "k600")) if isfile("results/runs/$f.bin")]
@printf("%-5s %-7s %8s %8s %8s %8s | speed at .0017 .0033 .005 .01 .02 .03 .05 | largest uu, ww, -uw (x 1000) and height of -uw\n", "x", "run", "cf*1000", "delta*", "theta", "u max")
for x in (.1, .2, .3, .33, .345, .355, .37, .4, .45, .5, .55, .6, .64), (n, (r, S, W)) in R
    r.x0 + 1/r.M < x < r.x0 + (r.nx - 1)/r.M || continue; cf = smooth(2 .* W[1:r.nx] ./ r.U^2, max(1, round(Int, .005r.M))); xs = [r.x0 + (i - .5)/r.M for i in 1:r.nx]
    zw = lin([r.x0 + i/r.M for i in 0:r.nx], (r.zl .- r.base) ./ r.M, x); g(q, w) = (c = column(r, S, x, q; w); (c[1] .- zw, c[2])); Y, u = g((S, i, k) -> S[i, k, 1], 1/r.U); I = findall(y -> y < .15, Y); y = Y[I]; v = u[I]; m = maximum(v)
    ds = v[1] < m ? y[1]*(1 - v[1]/m)*1. : 0.; th = 0.; e = argmax(v); for k in 1:e-1; h = y[k+1] - y[k]; f1 = v[k]/m; f2 = v[k+1]/m; ds += h*(2 - f1 - f2)/2; th += h*(f1*(1 - f1) + f2*(1 - f2))/2; end
    uu = g((S, i, k) -> S[i, k, 5] - S[i, k, 1]^2, 1/r.U^2)[2][I]; ww = g((S, i, k) -> S[i, k, 7] - S[i, k, 3]^2, 1/r.U^2)[2][I]; uw = -g((S, i, k) -> S[i, k, 8] - S[i, k, 1]*S[i, k, 3], 1/r.U^2)[2][I]; j = argmax(uw)
    @printf("%-5.3f %-7s %8.2f %8.5f %8.5f %8.3f | %s | %6.2f %6.2f %6.2f %.4f\n", x, n, 1000lin(xs, cf, x), ds, th, m, join([@sprintf("%.3f", lin(y, v, h)) for h in (.0017, .0033, .005, .01, .02, .03, .05)], " "), 1000maximum(uu), 1000maximum(ww), 1000uw[j], y[j])
end
