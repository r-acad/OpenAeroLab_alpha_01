# young.jl <run> <from> <to> : the free layer in its own units on the finest file that covers the station: D = speed difference over it, thickness = D/steepest slope, -uw, uu, vv, ww over D^2 at the height of the greatest -uw, growth of the thickness; the tunnel's beside it. The share of each stress across (vv) tells rows that move together (small vv) from free eddies (plane layer, grown: -uw 0.010 to 0.0135, uu 0.026 to 0.035, vv 0.021 to 0.025, ww 0.016 to 0.020)
include("read_hump.jl"); A = parse(Float64, ARGS[2]); B = parse(Float64, ARGS[3]); R = [(r = load(n); (r, means(r, A, B)[1])) for n in filter(n -> isfile("results/runs/$n.bin"), [ARGS[1]*"_3", ARGS[1]*"_2", ARGS[1]])]
last = (NaN, NaN)
println(ARGS[1], "   x   cells  thick  growth |    D    -uw    uu    vv    ww  x 1000/D^2 | corr uw | tunnel: thick    D    -uw    uu    ww")
for x in (.60, .63, .65, .66, .67, .68, .69, .70, .71, .72, .74, .76, .78, .80, .85, .89, 1., 1.1, 1.2, 1.3)
    q = findfirst(p -> p[1].x0 + .02 < x < p[1].x0 + p[1].nx/p[1].M - .005, R); r, S = R[q]; i = round(Int, (x - r.x0)*r.M + .5); K = [k for k in 1:r.nz if r.vol[i, k] > .99 && (k - .5 - r.base)/r.M < .16]; K = K[2:end]
    u = [S[i, k, 1]/r.U for k in K]; g(a, k) = S[i, k, a]/r.U^2; uw = [-(g(8, k) - S[i, k, 1]*S[i, k, 3]/r.U^2) for k in K]; j = argmax(uw); k = K[j]; s = maximum((u[n+1] - u[n-1])*r.M/2 for n in 2:length(u)-1); D = maximum(u) - minimum(u); th = D/s
    uu = g(5, k) - (S[i, k, 1]/r.U)^2; vv = g(6, k) - (S[i, k, 2]/r.U)^2; ww = g(7, k) - (S[i, k, 3]/r.U)^2; gr = (th - last[2])/(x - last[1]); global last = (x, th)
    t = ""; if haskey(EXP, x); o = sort(EXP[x]; by=p -> p[2]); ue = [p[3] for p in o]; z = [p[2] for p in o]; De = maximum(ue) - minimum(ue); se = maximum((ue[n+1] - ue[n-1])/(z[n+1] - z[n-1]) for n in 2:length(o)-1); m = argmax([-p[7] for p in o]); t = @sprintf("%7.4f %6.3f %6.1f %6.1f %6.1f", De/se, De, -1e3o[m][7]/De^2, 1e3o[m][5]/De^2, 1e3o[m][6]/De^2); end
    @printf("          %.2f  %5d  %.4f %6.2f | %5.3f %6.1f %6.1f %6.1f %6.1f          |  %.2f   | %s\n", x, r.M, th, gr, D, 1e3uw[j]/D^2, 1e3uu/D^2, 1e3vv/D^2, 1e3ww/D^2, uw[j]/sqrt(max(uu*ww, 1e-12)), t)
end
