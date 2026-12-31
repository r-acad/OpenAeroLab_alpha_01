using JXfoil, Printf
af = naca4_airfoil(6; n = 61); xh = 0.7; d = 5.0
hx, hy = flap_hinge(af, xh; yhinge = 0.0)
ile = argmin(af.x); xs = af.x[ile:end]; ys = af.y[ile:end]; m = length(xs)
dd = deg2rad(d); c = cos(dd); s = sin(dd)
rot(px, py) = (hx + (px - hx) * c + (py - hy) * s, hy - (px - hx) * s + (py - hy) * c)
F = [(xs[i], ys[i]) for i in 1:m]; R = [rot(q...) for q in F]
for i in 1:m-1, j in 1:m-1
    ok, p, t, u = JXfoil._seg_intersect(F[i], F[i+1], R[j], R[j+1])
    ok || continue
    @printf("crossing: i=%d t=%.17g  j=%d u=%.17g  i+t-(j+u)=%.3e  r=%.3e  accepted=%s\n", i, t, j, u, (i + t) - (j + u), hypot(p[1] - hx, p[2] - hy), i + t <= j + u)
end
r = try deflect_flap(af, xh, d; yhinge = 0.0, close = :intersect); "ok" catch e; sprint(showerror, e) end
println("deflect_flap: ", r)
