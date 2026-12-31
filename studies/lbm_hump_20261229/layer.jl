# layer.jl <run> [from] [to] [last height] : the free shear layer behind the edge: speeds on its two sides, its thickness (difference of speed over the greatest slope), height of its middle, and the greatest resolved stresses,
# over the difference of speed squared. A plane layer between a stream and fluid at rest: thickness grows by about 0.16 to 0.18 per length, -uw/DU^2 about 0.010 to 0.012, uu 0.028 to 0.032, ww 0.016 to 0.020.
include("read_hump.jl")
r = load(ARGS[1]); T1 = r.nb*r.blk; a = length(ARGS) > 1 ? parse(Float64, ARGS[2]) : T1/2; b = length(ARGS) > 2 ? parse(Float64, ARGS[3]) : T1; top = length(ARGS) > 3 ? parse(Float64, ARGS[4]) : .3; S, _ = means(r, a, b); x = [r.x0 + (i - .5)/r.M for i in 1:r.nx]
@printf("%s, %.1f to %.1f chords of travel, %d cells a chord\n   x    fastest  slowest   thickness  (cells)  middle at   uu/DU2 x 1000  vv/DU2  ww/DU2 x 1000  -uw/DU2 x 1000  -uw/U2 x 1000 at height\n", ARGS[1], a, b, r.M)
let last = (NaN, NaN)
for X in (.67, .68, .69, .7, .72, .74, .76, .78, .8, .84, .88, .92, .96, 1., 1.05, 1.1, 1.2, 1.3)
    i = argmin(abs.(x .- X)); w = ((r.zl[i] + r.zl[i+1])/2 - r.base)/r.M; K = [k for k in 1:r.nz if r.vol[i, k] >= .999 && (k - .5 - r.base)/r.M < top]; z = [(k - .5 - r.base)/r.M for k in K]; u = [S[i, k, 1]/r.U for k in K]
    g = [(u[m+1] - u[m])*r.M for m in 1:length(u)-1]; m = argmax([z[q] - w > .012 || X < .7 ? g[q] : -Inf for q in eachindex(g)]); hi = maximum(u); lo = minimum(u); D = hi - lo; t = D/g[m]
    f(q1, q2, q3) = [(S[i, k, q1] - S[i, k, q2]*S[i, k, q3])/r.U^2 for k in K]; uu = f(5, 1, 1); vv = f(6, 2, 2); ww = f(7, 3, 3); uw = -f(8, 1, 3); n = argmax(uw)
    @printf(" %5.2f  %6.3f   %6.3f    %.4f     %4.1f    %.4f      %6.1f    %6.1f         %6.1f         %6.1f         %6.1f    %.4f   growth %s\n", X, hi, lo, t, t*r.M, (z[m] + z[m+1])/2, 1000maximum(uu)/D^2, 1000maximum(vv)/D^2, 1000maximum(ww)/D^2, 1000uw[n]/D^2, 1000uw[n], z[n], isnan(last[1]) ? "" : @sprintf("%.3f", (t - last[2])/(X - last[1]))); last = (X, t)
end; end
