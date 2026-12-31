# bl_law.jl [RUN] : is the friction law at fault behind the hollow? The marched layer (bl_march.jl) is taken as the truth; from its speed at the height h the friction is found as the box does (equilibrium law, Spalding), and by two laws with the pressure gradient:
#  A: the law alone.  B: thin-layer balance between wall and h with the pressure gradient and the inertia at h, the latter falling off with (u/u_h)^2:  d/dy[(nu + nut) du/dy] = dp/ds + (u/u_h)^2 u_h du_h/ds.  C: the same with the pressure gradient alone.
include(joinpath(@__DIR__, "bl_march.jl")); const RUN = isempty(ARGS) ? "t200" : ARGS[1]
r = load(RUN); S, W = means(r, 15., 40.); cfr = smooth(2 .* W[1:r.nx] ./ r.U^2, max(1, round(Int, .005r.M))); xr = [r.x0 + (i - .5)/r.M for i in 1:r.nx]; (Y, V) = column(r, S, -.8, (S, i, k) -> S[i, k, 1]); ut0 = sqrt(lin(xr, cfr, -.8)/2); j4 = 4/r.M; prof(y) = y < j4 ? spald(y, ut0)*lin(Y, V, j4)/spald(j4, ut0) : lin(Y, V, y)
xp, p = pressure(r, S); g(x) = (q = 0.; for m in -5:5; q += lin(xp, p, x + m*.002)/11; end; q); D = Any[]; march(prof, g; each=(x, y, u, dp, f) -> push!(D, (x=x, y=y, u=copy(u), dp=dp, f=f)))
inv_law(uh, h) = (a = 0.; b = .3; for _ in 1:60; m = (a + b)/2; spald(h, m) < uh ? (a = m) : (b = m); end; (a + b)/2)
"Friction speed^2 (with sign) of the thin-layer balance: shear tau(y) = tw + P y + I int (u/uh)^2; found by bisection so that u(h) = uh."
function thin(uh, h, P, I; n=60); r = 1.12; y = [h*(r^i - 1)/(r^n - 1) for i in 0:n]; f(tw) = (u = 0.; q = 0.; ts = max(abs(tw), abs(P)*h/20); for i in 1:n; m = (y[i] + y[i+1])/2; dy = y[i+1] - y[i]; q += I*(u/uh)^2*dy; tau = tw + P*m + q; D = 1 - exp(-m*sqrt(ts)/(26NU)); l = KA*m*D; du = 2abs(tau)/(NU + sqrt(NU^2 + 4l^2*abs(tau)))*sign(tau); u = clamp(u + du*dy, -1., 3uh); end; u)
    a = -.002; b = .02; for _ in 1:60; m = (a + b)/2; f(m) < uh ? (a = m) : (b = m); end; (a + b)/2; end
println("friction x 1000 on the marched layer under the pressure of $RUN; heights h in chords (3.5 cells: 0.0175 at 200 cells a chord, 0.0117 at 300, 0.0088 at 400)"); HS = (.0025, .005, .00875, .0117, .0175)
println("   x/c  truth  run | A: ", join(HS, "  "), " | B: the same | C: the same")
for x in (-.4, -.1, 0., .05, .1, .15, .2, .3, .4, .5, .6, .65); k = argmin([abs(d.x - x) for d in D]); 2 < k < length(D) - 2 || continue; d = D[k]; e = D[k+2]; c = D[k-2]; ds = arc(e.x) - arc(c.x)
    A = [2inv_law(lin(d.y, d.u, h), h)^2 for h in HS]; B = [(uh = lin(d.y, d.u, h); I = uh*(lin(e.y, e.u, h) - lin(c.y, c.u, h))/ds; 2thin(uh, h, d.dp, I)) for h in HS]; C = [2thin(lin(d.y, d.u, h), h, d.dp, 0.) for h in HS]
    @printf("  %5.2f %6.2f %5.2f | %s | %s | %s\n", x, 1000d.f, 1000lin(xr, cfr, x), [join([@sprintf("%5.2f", 1000v) for v in Q], " ") for Q in (A, B, C)]...); end
