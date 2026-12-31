# lee.jl <run> [from] [to] : the mean flow behind the hump's edge (or the drop, geo=drop): lowest speed along the wall in each column and where, height of the dividing streamline above the floor, wall pressure. Lengths in chords, speeds in U.
include("read_hump.jl")
r = load(ARGS[1]); T1 = r.nb*r.blk; a = length(ARGS) > 1 ? parse(Float64, ARGS[2]) : T1/2; b = length(ARGS) > 2 ? parse(Float64, ARGS[3]) : T1; S, W = means(r, a, b); x = [r.x0 + (i - .5)/r.M for i in 1:r.nx]; xp, p = pressure(r, S); cf = smooth(2 .* W[1:r.nx] ./ r.U^2, 1)
@printf("%s, %.1f to %.1f chords of travel, %d cells a chord\n   x     wall    lowest u  at height   u first cells                          back flow (U c)  pressure  friction x 1000\n", ARGS[1], a, b, r.M)
for X in (.6, .64, .66, .68, .7, .72, .75, .78, .8, .85, .9, .95, 1., 1.1, 1.2, 1.3, 1.4, 1.5)
    i = argmin(abs.(x .- X)); K = [k for k in 1:r.nz if r.vol[i, k] > 0]; z = [(k - 1 + r.loc[3, i, k] - r.base)/r.M for k in K]; u = [S[i, k, 1]/r.U for k in K]; w = (r.zl[i] + r.zl[i+1])/2 - r.base; m = argmin(u[z .< w/r.M + .12]); q = cumsum(u .* [r.vol[i, k] for k in K] ./ r.M)
    @printf(" %5.2f  %.4f   %7.3f    %.4f    %s   %8.5f       %6.3f   %6.2f\n", X, w/r.M, u[m], z[m] - w/r.M, join([@sprintf("%6.3f", v) for v in u[1:5]], " "), min(0., minimum(q)), lin(xp, p, X), 1000cf[i]); end
