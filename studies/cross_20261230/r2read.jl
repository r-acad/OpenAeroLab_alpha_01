# r2read.jl : option C at conditions 3 and 5 in the hydrofoil solver, read as ac75_angle_20261226/read2.jl reads the low-speed solver (rules in R2.md)
#   julia --startup-file=no --project=<public repository>/src r2read.jl [picture.csv folder]
using Printf
const V = normpath(joinpath(@__DIR__, "..")); include(joinpath(V, "cav_newton_20261122", "cav_adjoint.jl"))
const EDGE = [0, .006, .012, .02, .035, .07, .13, .21, .32, .45, .58, .68, .76, .84, .93]; const NW = 2(length(EDGE) - 1)
src = read(joinpath(V, "ac75_angle_20261226", "model.jl"), String); i = findfirst("function lows(", src).start; eval(Meta.parse(src[i:findfirst("out;end\n", src[i:end]).stop+i-1]))
function wall(tag)
    S = deserialize(joinpath(V, "cav_newton_20261122", "results", tag, "state.jls")); P = S.par; G = Geo(S.X, S.Y, S.NIW, S.NIF, S.kind); C = Cav(G, P)
    apply_options!(saved_options(S)); F = functionals(C, S.q); cp, _ = wall_cp(C, S.q); r = G.NIW+1:G.NIW+G.NIF
    x = [(G.X[k, 1] + G.X[k+1, 1])/2 for k in r]; y = [(G.Y[k, 1] + G.Y[k+1, 1])/2 for k in r]; l = argmin(x)
    sum(y[1:l])/l < sum(y[l:end])/(length(y) - l + 1) && (reverse!(x); reverse!(y); cp = reverse(cp))                     # upper side first, as lows() wants it
    m = match(r"residual/ref ([0-9.eE+-]+)", last(filter(startswith("DONE"), readlines(joinpath(@__DIR__, tag * ".out")))))
    (; alpha=P.alpha_deg, cl=F.cl, cd=F.cd, cp, x, y, res=parse(Float64, m[1]), low=lows(x, y, cp))
end
par(x, y, q) = sum(y[i]*prod((q - x[j])/(x[i] - x[j]) for j in 1:3 if j != i) for i in 1:3)
const LOW = Dict(3 => ((.0093, .0062, .0027), .007340), 5 => ((.0136, .0105, .0074), .007333))                                # the low-speed solver, 27 Dec
for (k, cl0, sig) in ((3, .19, .33), (5, .18, .33))
    tags = ["r2c$(k)_$s" for s in ("m", "0", "p")]; soft = "r2c$(k)_s"
    all(t -> isfile(joinpath(@__DIR__, t * ".out")) && any(startswith("DONE"), readlines(joinpath(@__DIR__, t * ".out"))), tags) || (println("condition $k: not complete"); continue)
    R = wall.(tags); a = [r.alpha for r in R]; for (t, r) in zip(tags, R); @printf("%-8s angle %+.4f  C_L %.5f  C_D %.6f  lowest Cp %.5f  residual %.1e\n", t, r.alpha, r.cl, r.cd, minimum(r.low), r.res); end
    q = wall(soft); @printf("%-8s angle %+.4f  C_L %.5f  C_D %.6f  lowest Cp %.5f  (softer liquid, Mach 0.15: not counted)\n", soft, q.alpha, q.cl, q.cd, minimum(q.low))
    lo, hi = a[1] - 1, a[3] + 1; for _ in 1:60; m = (lo + hi)/2; par(a, [r.cl for r in R], m) < cl0 ? (lo = m) : (hi = m); end; a0 = (lo + hi)/2
    M = map((-.25, 0., .25)) do e; v = [par(a, [r.low[i] for r in R], a0 + e) for i in 1:NW]; i = argmin(v); (v[i] + sig, (i > NW÷2 ? "lower " : "upper ") * string(EDGE[(i-1)%(NW÷2)+1])); end
    @printf("condition %d: lift %.2f at %.3f deg; margins %+.4f (%s) %+.4f (%s) %+.4f (%s); drag %.6f; low-speed solver %+.4f %+.4f %+.4f, drag %.6f; difference of the lowest Cp %+.4f %+.4f %+.4f\n",
        k, cl0, a0, M[1]..., M[2]..., M[3]..., par(a, [r.cd for r in R], a0), LOW[k][1]..., LOW[k][2], (M[i][1] - LOW[k][1][i] for i in 1:3)...)
    @printf("   X1 (within 0.010 at the required lift): %s   X2 (all three above 0): %s   converged: %s\n", abs(M[2][1] - LOW[k][1][2]) <= .010 ? "met" : "MISSED", all(m -> m[1] > 0, M) ? "met" : "MISSED", all(r -> r.res < 2e-9, R))
end
