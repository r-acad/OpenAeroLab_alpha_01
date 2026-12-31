# Stage 21 (development notes section 117, 30 Nov 2026): how smooth an optimiser outline is round the nose. For each stored design
# (iter_NN.jls: px, py ordered lower trailing edge, leading edge, upper trailing edge) it prints
#   - the largest convex turn at one node within x/c 0.02, and where (a corner shows as one node turning tens of degrees);
#   - the total turn over the nodes with x/c < 0.002, and their number;
#   - the nodes within x/c 0.02 whose concave turn lies between 0.5 and 1 degree (runs held at the 1-degree cap of key kink);
#   - the number of local extrema of the discrete (Menger) curvature on each surface within x/c 0.05 (a smooth nose has none
#     on either side, its single peak being at the leading edge);
#   - the node spacing at the leading edge.
# Then the analytic NACA 4-digit nose (x = v^2, y = sign(v) y_t(|v|)): the derivative of curvature along the arc at the leading
# edge from either side. Unequal values mean the nose is G2 but not G3 (its -0.1260 x term is v|v| across the nose).
#   julia nose_check.jl opt/<run>/iter_NN.jls ...
using Serialization, Printf

turn(px, py, k) = (ax = px[k] - px[k-1]; ay = py[k] - py[k-1]; bx = px[k+1] - px[k]; by = py[k+1] - py[k];
                   atand(ax * by - ay * bx, ax * bx + ay * by))
function menger(px, py, k)
    ax = px[k] - px[k-1]; ay = py[k] - py[k-1]; bx = px[k+1] - px[k]; by = py[k+1] - py[k]; cx = px[k+1] - px[k-1]; cy = py[k+1] - py[k-1]
    2 * (ax * by - ay * bx) / (hypot(ax, ay) * hypot(bx, by) * hypot(cx, cy))
end

for f in ARGS
    r = deserialize(f); px, py = r.px, r.py; n = length(px); ile = argmin(px)
    ks = [k for k in 2:n-1 if px[k] < 0.02]; t = [turn(px, py, k) for k in ks]; cv = -sign(sum(t))     # cv * turn > 0: concave
    j = argmax(-cv .* t); nose = [k for k in ks if px[k] < 0.002]
    capped = count(x -> 0.5 < cv * x < 1.0, t)
    kap = [menger(px, py, k) for k in 2:n-1]; kap .*= sign(kap[ile-1])
    ext = map((filter(k -> px[k] < 0.05 && k < ile, 2:n-1), filter(k -> px[k] < 0.05 && k > ile, 2:n-1))) do side
        kk = [kap[k-1] for k in side]; count(i -> (kk[i] - kk[i-1]) * (kk[i+1] - kk[i]) < 0, 2:length(kk)-1)
    end
    @printf("%-24s corner %6.2f deg at x/c %.6f y %+.6f | turn over x/c<0.002 %5.1f deg (%d nodes) | concave 0.5-1 deg: %d | curvature extrema lower %d upper %d | nose spacing %.2e\n",
        basename(dirname(f)) * "/" * basename(f), -cv * t[j], px[ks[j]], py[ks[j]], abs(sum(turn(px, py, k) for k in nose)), length(nose),
        capped, ext[1], ext[2], hypot(px[ile] - px[ile-1], py[ile] - py[ile-1]))
end

a = (0.2969, -0.1260, -0.3516, 0.2843, -0.1015)
for tau in (0.18, 0.12, 0.06)
    y1(u) = 5tau * (a[1] + 2a[2] * u + 4a[3] * u^3 + 6a[4] * u^5 + 8a[5] * u^7)
    y2(u) = 5tau * (2a[2] + 12a[3] * u^2 + 30a[4] * u^4 + 56a[5] * u^6)
    kv(v) = (u = abs(v); yp = y1(u); ypp = v >= 0 ? y2(u) : -y2(u); (2v * ypp - 2yp) / (4v^2 + yp^2)^1.5)
    h = 1e-7; dsdv = 5tau * a[1]
    @printf("NACA 00%02d nose: radius %.5f; d(curvature)/ds at the leading edge %+.1f from below, %+.1f from above (per chord^2)\n",
        round(Int, 100tau), 1 / abs(kv(0.0)), (kv(-h) - kv(-2h)) / h / dsdv, (kv(2h) - kv(h)) / h / dsdv)
end
