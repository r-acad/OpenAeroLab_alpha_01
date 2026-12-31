# ours.jl <field tag> ...: the layer over the rear of the NACA 4412 at 13.87 degrees in our own flow fields, on the hot-wire lines of Coles and Wadcock, read as in profiles.jl (same lines, same edge rule), beside NASA's code
using Serialization, Printf
let s = read(joinpath(@__DIR__, "profiles.jl"), String); a = first(findfirst("const D =", s)); b = first(findfirst("E = zones", s)); include_string(Main, s[a:b-1]); end
const F = normpath(joinpath(@__DIR__, "..", "..", "TEMP_DELETEABLE", "sweep_fields"))
function sampler(tag)
    d = deserialize(joinpath(F, tag * ".jls")); ni, nj = maximum(d.ci), maximum(d.cj); M(v) = (A = fill(NaN, ni, nj); for c in eachindex(v); A[d.ci[c], d.cj[c]] = v[c]; end; A); X, Y, U, V = M(d.x), M(d.y), M(d.u), M(d.v)
    function f(x, y)
        k = argmin([(isnan(a) || isnan(b)) ? Inf : (a - x)^2 + (b - y)^2 for (a, b) in zip(X, Y)]); i0, j0 = Tuple(k)
        for i in max(1, i0-2):min(ni-1, i0+1), j in max(1, j0-2):min(nj-1, j0+1)                                             # the quadrilateral of cell centres that holds the point
            a, b, c, e = (X[i,j], Y[i,j]), (X[i+1,j], Y[i+1,j]), (X[i,j+1], Y[i,j+1]), (X[i+1,j+1], Y[i+1,j+1]); s = t = .5; ok = false
            for _ in 1:25; px = (1-s)*(1-t)*a[1] + s*(1-t)*b[1] + (1-s)*t*c[1] + s*t*e[1] - x; py = (1-s)*(1-t)*a[2] + s*(1-t)*b[2] + (1-s)*t*c[2] + s*t*e[2] - y
                xs = (1-t)*(b[1]-a[1]) + t*(e[1]-c[1]); xt = (1-s)*(c[1]-a[1]) + s*(e[1]-b[1]); ys = (1-t)*(b[2]-a[2]) + t*(e[2]-c[2]); yt = (1-s)*(c[2]-a[2]) + s*(e[2]-b[2]); D_ = xs*yt - xt*ys; abs(D_) < 1e-30 && break
                ds = (px*yt - py*xt)/D_; dt = (py*xs - px*ys)/D_; s -= ds; t -= dt; (abs(s) > 5 || abs(t) > 5) && break; abs(ds) + abs(dt) < 1e-9 && (ok = true; break); end
            ok && -1e-6 <= s <= 1 + 1e-6 && -1e-6 <= t <= 1 + 1e-6 && return ((1-s)*(1-t)*U[i,j] + s*(1-t)*U[i+1,j] + (1-s)*t*U[i,j+1] + s*t*U[i+1,j+1], (1-s)*(1-t)*V[i,j] + s*(1-t)*V[i+1,j] + (1-s)*t*V[i,j+1] + s*t*V[i+1,j+1], true); end
        (U[k], V[k], false); end
    f, Float64(d.cl), Float64(d.cd); end
E = zones(joinpath(D, "exp.profiles.new.dat")); C = zones(joinpath(D, "n4412_cfl3d_vel_sst.dat"))
for tag in ARGS; f, cl, cd = sampler(tag); @printf("%s  lift %.4f drag %.5f (measured lift 1.67)\n station   displacement x1e3 (measured, NASA SST, ours)   momentum x1e3 (measured, NASA SST, ours)   slowest speed (ours)   ours over measured: displacement, momentum\n", tag, cl, cd)
    for ((x, P), (_, Q)) in zip(E, C); hm = hypot(P[end][1] - P[1][1], P[end][2] - P[1][2]); a, b = layer(P, hm), layer(Q, hm); miss = 0
        O = [begin; h = hypot(p[1] - Q[1][1], p[2] - Q[1][2]); if h < 1e-9; [p[1], p[2], 0., 0.]; else; u, v, ok = f(p[1], p[2]); ok || (miss += 1); [p[1], p[2], u, v]; end; end for p in Q]; o = layer(O, hm)
        @printf("  %.4f   %7.2f %7.2f %7.2f    %6.2f %6.2f %6.2f    %+.3f    %+6.1f %% %+6.1f %%   (%d of %d points at the nearest cell, edge %.3f, ue %.3f, measured %.3f)\n", x, 1e3a.d, 1e3b.d, 1e3o.d, 1e3a.t, 1e3b.t, 1e3o.t, o.rev, 100(o.d/a.d - 1), 100(o.t/a.t - 1), miss, length(Q), o.edge, o.ue, a.ue); end; end
