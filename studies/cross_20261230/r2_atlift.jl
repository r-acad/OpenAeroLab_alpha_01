# r2_atlift.jl : flows of a section at three angles brought to a required lift plus an offset in angle (parabola through the three, as r2s_read.jl).   julia --startup-file=no r2_atlift.jl <in.jls> <out.jls> <lift> <offset deg> <set> ...   (tags <set>_m, _0, _p)
using Serialization, Printf
D = deserialize(ARGS[1]); cl0, off = parse.(Float64, ARGS[3:4]); out = Dict{String,Any}()
par(x, y, q) = sum(y[i]*prod((q - x[j])/(x[i] - x[j]) for j in 1:3 if j != i) for i in 1:3)
for s in ARGS[5:end]
    R = [D["$(s)_$e"] for e in ("m", "0", "p")]; a = [r.alpha for r in R]; lo, hi = a[1] - 1, a[3] + 1
    for _ in 1:60; m = (lo + hi)/2; par(a, [r.cl for r in R], m) < cl0 ? (lo = m) : (hi = m); end; q = (lo + hi)/2 + off
    w = [prod((q - a[j])/(a[i] - a[j]) for j in 1:3 if j != i) for i in 1:3]; mix(f) = sum(w[i]*getfield(R[i], f) for i in 1:3)
    out[s] = (; X=mix(:X), Y=mix(:Y), cp=mix(:cp), x=mix(:x), y=mix(:y), wall=mix(:wall), alpha=q, cl=mix(:cl), cd=mix(:cd))
    @printf("%s: lift %.2f at %.4f deg; at %.4f deg lift %.4f, lowest wall Cp %.4f; angles computed %s; largest shift of a mesh point between them %.1e\n", s, cl0, q - off, q, out[s].cl, minimum(out[s].wall), string(a), maximum(abs, R[1].X - R[3].X))
end
serialize(ARGS[2], out)
