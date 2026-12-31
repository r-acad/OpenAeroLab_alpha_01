# Checks of spline_core.jl (development notes section 117, 30 Nov 2026): the basis against the Cox-de Boor recursion and finite differences,
# continuity of the derivatives across the knots, a fit of the NACA 0018 outline (closed trailing edge), the leading edge and its
# curvature, the curvature's design gradient against finite differences, the chord rescale. Prints PASS or FAIL per check.
#   julia --startup-file=no spline_core_test.jl
using Printf, Random
include(joinpath(@__DIR__, "spline_core.jl"))
Random.seed!(20261130)
nfail = Ref(0)
check(name, ok, detail) = (println(ok ? "PASS " : "FAIL ", name, ": ", detail); ok || (nfail[] += 1))

"Cox-de Boor recursion (direct), for the check."
function cdb(U, i, p, u)
    if p == 0
        return (U[i] <= u < U[i+1]) || (u == U[end] && U[i] < U[i+1] && U[i+1] == U[end]) ? 1.0 : 0.0
    end
    a = U[i+p] - U[i] > 0 ? (u - U[i]) / (U[i+p] - U[i]) * cdb(U, i, p - 1, u) : 0.0
    b = U[i+p+1] - U[i+1] > 0 ? (U[i+p+1] - u) / (U[i+p+1] - U[i+1]) * cdb(U, i + 1, p - 1, u) : 0.0
    a + b
end

# 1. basis on the airfoil knots
p = 5; U = nose_knots(2.04, 1.02, p); n = length(U) - p - 1
check("knots", issorted(U) && U[1] == 0 && U[end] == 1 && count(==(0.0), U) == p + 1 && count(==(1.0), U) == p + 1,
    @sprintf("%d knots, %d control points, smallest interior interval %.2e, largest %.2e", length(U), n, minimum(diff(unique(U))), maximum(diff(unique(U)))))
errs = Float64[]; pu = Float64[]
for u in vcat(rand(200), unique(U)[2:end-1] .+ 1e-9, 0.0, 1.0)
    D, k = basis_ders(U, p, n, u, 0)
    push!(pu, abs(sum(D[1, :]) - 1))
    for r in 0:p; push!(errs, abs(D[1, r+1] - cdb(U, k - p + r, p, u))); end
end
check("basis = Cox-de Boor; partition of unity", maximum(errs) < 1e-12 && maximum(pu) < 1e-13, @sprintf("largest difference %.1e, largest |sum - 1| %.1e", maximum(errs), maximum(pu)))
dmax = 0.0
for u in rand(100) .* 0.98 .+ 0.01, d in 1:4
    h = 1e-6; Dm, km = basis_ders(U, p, n, u - h, d - 1); Dp, kp = basis_ders(U, p, n, u + h, d - 1); D, k = basis_ders(U, p, n, u, d)
    km == k == kp || continue
    sc = maximum(abs, D[d+1, :]) + 1
    global dmax = max(dmax, maximum(abs, (Dp[d, :] .- Dm[d, :]) ./ (2h) .- D[d+1, :]) / sc)
end
check("basis derivatives = finite differences (orders 1-4)", dmax < 1e-4, @sprintf("largest relative difference %.1e", dmax))

# 2. a curve: continuity of derivatives 0-4 across every interior knot (C4 for degree 5 with simple knots)
S = SplineDesign(p, U, randn(n, 2))
jmp = zeros(6)
for kn in unique(U)[2:end-1]
    Cl = curve_ders(S, kn - 1e-12, 5); Cr = curve_ders(S, kn + 1e-12, 5)
    for d in 0:5; jmp[d+1] = max(jmp[d+1], maximum(abs, Cl[d+1, :] .- Cr[d+1, :]) / (maximum(abs, Cr[d+1, :]) + 1)); end
end
check("C4 across the knots", maximum(jmp[1:5]) < 1e-5, "largest relative jumps of derivatives 0-5: " * join([@sprintf("%.1e", j) for j in jmp], ", ") * " (order 5 may jump)")

# 3. the NACA 0018 outline (closed trailing edge, cosine spacing, 600 intervals per surface), as make_naca0018.jl
yt(x, t) = 5t * (0.2969 * sqrt(x) - 0.1260x - 0.3516x^2 + 0.2843x^3 - 0.1036x^4)
xs = [0.5 * (1 - cos(pi * k / 600)) for k in 0:600]
ox = vcat(reverse(xs), xs[2:end]); oy = vcat(-reverse(yt.(xs, 0.18)), yt.(xs[2:end], 0.18))   # lower TE -> nose -> upper TE
xd, yd = dense_resample(ox, oy)
Sf, dfit = spline_fit(xd, yd)
u = point_params(Sf, ox, oy); set_params!(Sf, u); qx, qy = spline_nodes(Sf)
dn = maximum(hypot.(qx .- ox, qy .- oy))
# distance of the spline from the analytic section at 4000 samples (the foot point's x, the section's y there)
dd = 0.0
for v in range(0.0, 1.0; length=4001)
    cx, cy = curve_point(Sf, v); cx < 0 && continue
    global dd = max(dd, abs(abs(cy) - yt(min(cx, 1.0), 0.18)))
end
check("NACA 0018 fit", dfit < 2e-6 && dn < 2e-6 && dd < 5e-6, @sprintf("%d control points; fit residual %.1e (dense points), %.1e (nodes); |y| against the section %.1e chord", ncp(Sf), dfit, dn, dd))
le = spline_le(Sf); kle = spline_kappa(Sf, le.u)
check("leading edge and its curvature", abs(le.x) < 1e-6 && abs(le.y) < 1e-6 && abs(1 / kle - 1.1019 * 0.18^2) / (1.1019 * 0.18^2) < 0.01,
    @sprintf("x %.2e, y %.2e; radius %.5f against 1.1019 t^2 = %.5f", le.x, le.y, 1 / kle, 1.1019 * 0.18^2))
um, km = kappa_max(Sf)
check("largest curvature at the nose", abs(um - le.u) < 0.002 && km > 0, @sprintf("at u %.5f (leading edge %.5f), radius %.5f", um, le.u, 1 / km))
cmin = minimum(spline_kappa(Sf, v) for v in range(0.01, 0.99; length=2001))
check("convex everywhere (NACA 0018)", cmin > -1e-6, @sprintf("smallest curvature %.2e", cmin))
# directions: outward normals of unit length, pointing away from the section's centre line on the two surfaces
ok = all(abs(hypot(Sf.E[j, 1], Sf.E[j, 2]) - 1) < 1e-12 for j in 2:ncp(Sf)-1) &&
     all(sign(Sf.E[j, 2]) == sign(curve_point(Sf, sum(Sf.U[j+1:j+p]) / p)[2]) for j in 2:ncp(Sf)-1 if abs(curve_point(Sf, sum(Sf.U[j+1:j+p]) / p)[2]) > 0.01)
check("design directions outward", ok, "unit length; y component of the sign of y on both surfaces")

# 4. curvature gradient against finite differences at the nose and on both surfaces
gerr = 0.0
for v in (le.u, le.u + 0.003, le.u - 0.01, 0.25, 0.8)
    g = spline_kappa_grad(Sf, v)
    for j in [k for k in 2:ncp(Sf)-1 if abs(g[k]) > 1e-8 * maximum(abs, g)]
        h = 1e-7; Pp = copy(Sf.P); Pm = copy(Sf.P); Pp[j, :] .+= h .* Sf.E[j, :]; Pm[j, :] .-= h .* Sf.E[j, :]
        fdv = (spline_kappa(with_P(Sf, Pp), v) - spline_kappa(with_P(Sf, Pm), v)) / (2h)
        global gerr = max(gerr, abs(fdv - g[j]) / maximum(abs, g))
    end
end
check("curvature gradient = finite differences", gerr < 1e-5, @sprintf("largest difference over the largest entry %.1e", gerr))

# 5. rescale: a scaled copy comes back to unit chord
P1, sc1 = rescale_P(Sf, Sf.P)                       # the fit's own chord (1 + a few 1e-8) brought to one
P2 = copy(P1); xt = (P2[1, 1] + P2[end, 1]) / 2; yt0 = (P2[1, 2] + P2[end, 2]) / 2
P2[:, 1] .= xt .+ 0.97 .* (P2[:, 1] .- xt); P2[:, 2] .= yt0 .+ 0.97 .* (P2[:, 2] .- yt0)
P3, sc = rescale_P(Sf, P2); le3 = spline_le(with_P(Sf, P3))
check("chord rescale", abs(sc - 1 / 0.97) < 1e-12 && maximum(abs, P3 .- P1) < 1e-12 && abs(le3.x - (xt - 1)) < 1e-12,
    @sprintf("fit's chord scale %.10f; scale %.12f (1/0.97 = %.12f), control points back to %.1e, leading edge at x %.2e", sc1, sc, 1 / 0.97, maximum(abs, P3 .- P1), le3.x))

# 6. (2 Dec 2026) sp_dropup: the sp_ncp layout with one upper-surface knot removed
U15 = nose_knots(2.04, 1.03, 4; ratio=3.0, ncp=15); U15d0 = nose_knots(2.04, 1.03, 4; ratio=3.0, ncp=15, dropup=0)
U14 = nose_knots(2.04, 1.03, 4; ratio=3.0, ncp=15, dropup=1); ule = 1.03 / 2.04
up15 = sort(filter(u -> 0 < u < 1 && u > ule, U15)); lo15 = filter(u -> 0 < u < 1 && u < ule, U15)
up14 = sort(filter(u -> 0 < u < 1 && u > ule, U14)); lo14 = filter(u -> 0 < u < 1 && u < ule, U14)
check("sp_dropup=0 is the old layout", U15d0 == U15, "identical knot vectors")
check("sp_dropup=1 removes the first upper knot only", length(U14) == length(U15) - 1 && lo14 == lo15 && up14 == up15[2:end] &&
    length(U14) - 4 - 1 == 14, @sprintf("%d control points; upper knots %s -> %s", length(U14) - 5,
    join([@sprintf("%.5f", u) for u in up15], " "), join([@sprintf("%.5f", u) for u in up14], " ")))
U14b = nose_knots(2.04, 1.03, 4; ratio=3.0, ncp=15, dropup=2); up14b = sort(filter(u -> 0 < u < 1 && u > ule, U14b))
check("sp_dropup=2 removes the second upper knot", up14b == up15[[1; 3:end]], "upper knots " * join([@sprintf("%.5f", u) for u in up14b], " "))
refused = try nose_knots(2.04, 1.03, 4; ratio=3.0, dropup=1); false catch; true end
refused2 = try nose_knots(2.04, 1.03, 4; ratio=3.0, ncp=15, dropup=6); false catch; true end
check("sp_dropup refused without sp_ncp or beyond the upper knots", refused && refused2, "both refused")
S14, d14 = spline_fit(xd, yd; p=4, ratio=3.0, ncp=15, dropup=1); S15, d15 = spline_fit(xd, yd; p=4, ratio=3.0, ncp=15)
check("NACA 0018 fitted with the 14-point layout", ncp(S14) == 14 && d14 < 1e-3, @sprintf("14 points: largest distance %.2e chord (15 points %.2e)", d14, d15))

println(nfail[] == 0 ? "ALL PASS" : "$(nfail[]) FAILED")
