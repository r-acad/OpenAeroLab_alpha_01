# Check of the port's trip field (6 Dec 2026, cross-transfer plan item L1; cav_lin.jl TRIP_ON, trip_build): on a saved state's mesh, the
# nose node, which side of the wall order is the lower surface, and the factor of the wall faces around each trip.
#   julia --startup-file=no --project=src trip_check.jl <tag> <trip_upper> <trip_lower> [ramp]
include(joinpath(@__DIR__, "..", "cav_lin.jl"))
using Printf
tag = ARGS[1]; tu = parse(Float64, ARGS[2]); tl = parse(Float64, ARGS[3]); rw = length(ARGS) > 3 ? parse(Float64, ARGS[4]) : 0.02
S = deserialize(joinpath(RESULTS, tag, "state.jls")); X, Y = S.X, S.Y
g, le, lowerfirst = trip_build(X, Y, S.NIW, S.NIF, tu, tl, rw); fw = S.NIW + 1; lw = S.NIW + S.NIF + 1
tex = 0.5 * (X[fw, 1] + X[lw, 1]); tey = 0.5 * (Y[fw, 1] + Y[lw, 1]); cx, cy = tex - X[le, 1], tey - Y[le, 1]; c2 = cx^2 + cy^2
@printf("%s: %d foil faces (columns %d to %d), nose node %d at (%.5f, %.5f), chord %.5f at %.3f deg; the wall order runs the %s surface first\n", tag, S.NIF, fw, lw - 1, le, X[le, 1], Y[le, 1], sqrt(c2), -atand(cy, cx), lowerfirst ? "lower" : "upper")
@printf("columns outside the foil: factor %.1f to %.1f\n", extrema(vcat(g[1:fw-1], g[lw:end]))...)
for (name, r, xt) in ((lowerfirst ? "lower" : "upper", fw:le-1, lowerfirst ? tl : tu), (lowerfirst ? "upper" : "lower", le:lw-1, lowerfirst ? tu : tl))
    st = [(((0.5 * (X[i, 1] + X[i+1, 1]) - X[le, 1]) * cx + (0.5 * (Y[i, 1] + Y[i+1, 1]) - Y[le, 1]) * cy) / c2, g[i], 0.5 * (Y[i, 1] + Y[i+1, 1])) for i in r]
    n0 = count(s -> s[2] == 0, st); n1 = count(s -> s[2] == 1, st); mid = [s for s in st if 0 < s[2] < 1]
    @printf("%s surface (trip %.3f): %d laminar faces, %d in the ramp, %d turbulent; mean y of its faces %+.4f\n   ramp faces (x/c: factor): %s\n", name, xt, n0, length(mid), n1, sum(s[3] for s in st) / length(st),
        join([@sprintf("%.4f: %.3f", s[1], s[2]) for s in sort(mid; by=first)], ", "))
end
