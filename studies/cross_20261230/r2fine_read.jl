# r2fine_read.jl : condition 3 on the finer mesh against the standard one (rule X3 in R2.md); reads whatever of r2f3_m, _0, _p is there. Same functions as r2read.jl.
#   julia --startup-file=no --project=<public repository>/src r2fine_read.jl
src_ = read(joinpath(@__DIR__, "r2read.jl"), String); include_string(Main, replace(src_[1:findfirst("const LOW = Dict", src_).start-1], "@__DIR__" => repr(@__DIR__)))
have(t) = (f = joinpath(@__DIR__, t * ".out"); isfile(f) && any(startswith("DONE"), readlines(f)))
C_ = Dict(s => wall("r2c3_$s") for s in ("m", "0", "p")); F_ = Dict(s => wall("r2f3_$s") for s in ("m", "0", "p") if have("r2f3_$s"))
for s in ("m", "0", "p"); haskey(F_, s) || continue; c, f = C_[s], F_[s]; ic, i = argmin(c.low), argmin(f.low)
    @printf("%-2s angle %+.4f/%+.4f  C_L %.5f -> %.5f  C_D %.6f -> %.6f  lowest Cp %.5f -> %.5f (%+.5f) at %d/%d  residual %.1e\n", s, c.alpha, f.alpha, c.cl, f.cl, c.cd, f.cd, c.low[ic], f.low[i], f.low[i] - c.low[ic], ic, i, f.res); end
if length(F_) == 3
    for (nm, D) in (("standard", C_), ("finer", F_)); R = [D[s] for s in ("m", "0", "p")]; a = [r.alpha for r in R]; lo, hi = a[1] - 1, a[3] + 1; for _ in 1:60; m = (lo + hi)/2; par(a, [r.cl for r in R], m) < .19 ? (lo = m) : (hi = m); end; a0 = (lo + hi)/2
        M = [minimum(par(a, [r.low[i] for r in R], a0 + e) for i in 1:NW) + .33 for e in (-.25, 0., .25)]; @printf("%-8s lift 0.19 at %.3f deg; margins %+.4f %+.4f %+.4f; drag %.6f\n", nm, a0, M..., par(a, [r.cd for r in R], a0)); end
end
