# Reviewer's adversarial check of close = :intersect (11 Dec 2026).
#   julia --project=<pkg_new> rev_adversarial.jl
# For every case: the corner from an independent construction (ray casting from the hinge in polar angle: r(th) = r(th + delta),
# the root nearest the hinge, found by a scan and bisection, no segment-pair search), the structure of the closing side (original
# nodes up to the corner, then rotated nodes to the trailing edge), x monotonicity near the hinge, self-intersections, slivers.
using JXfoil, Printf
include(joinpath(@__DIR__, "rev_sections.jl"))
const PRIV = normpath(joinpath(@__DIR__, "..", ".."))
const BATT = joinpath(PRIV, "validation", "jxfoil_battery_20261211", "sections")

# ---- independent reference ------------------------------------------------------------------------------------------------
"First hit of the ray H + rho*(cos th, sin th), rho > 0, on the polyline (xs, ys): rho (Inf if none)."
function rayhit(xs, ys, hx, hy, th)
    cx, cy = cos(th), sin(th); best = Inf
    for k in 1:length(xs)-1
        ax, ay = xs[k] - hx, ys[k] - hy; bx, by = xs[k+1] - hx, ys[k+1] - hy
        ex, ey = bx - ax, by - ay
        den = cx * ey - cy * ex; den == 0 && continue
        rho = (ax * ey - ay * ex) / den; s = (ax * cy - ay * cx) / den
        (rho > 0 && -1e-14 <= s <= 1 + 1e-14) && (best = min(best, rho))
    end
    best
end
"The reference corner on the closing surface (xs, ys from the leading edge aft), hinge (hx, hy), deflection dd (rad, signed)."
function ref_corner(xs, ys, hx, hy, dd)
    # the foot: the nearest polyline point to the hinge
    bestd = Inf; thf = 0.0
    for k in 1:length(xs)-1
        ax, ay, bx, by = xs[k], ys[k], xs[k+1], ys[k+1]; l2 = (bx - ax)^2 + (by - ay)^2
        t = l2 > 0 ? clamp(((hx - ax) * (bx - ax) + (hy - ay) * (by - ay)) / l2, 0, 1) : 0.0
        px, py = ax + t * (bx - ax), ay + t * (by - ay); dd2 = hypot(px - hx, py - hy)
        dd2 < bestd && (bestd = dd2; thf = atan(py - hy, px - hx))
    end
    r(th) = rayhit(xs, ys, hx, hy, th)
    h(th) = r(th) - r(th + dd)
    lo = min(thf, thf - dd) - 0.05; hi = max(thf, thf - dd) + 0.05; N = 2000
    ths = range(lo, hi; length = N); hv = h.(ths)
    roots = Tuple{Float64,Float64}[]
    for k in 1:N-1
        (isfinite(hv[k]) && isfinite(hv[k+1])) || continue
        if hv[k] == 0
            push!(roots, (ths[k], r(ths[k])))
        elseif sign(hv[k]) != sign(hv[k+1]) && hv[k+1] != 0
            a, b, fa = ths[k], ths[k+1], hv[k]
            for _ in 1:200
                m = (a + b) / 2; fm = h(m); (isfinite(fm) && sign(fm) == sign(fa)) ? (a = m; fa = fm) : (b = m)
                b - a < 1e-15 && break
            end
            push!(roots, ((a + b) / 2, r((a + b) / 2)))
        end
    end
    isempty(roots) && return nothing
    th, rr = roots[argmin(last.(roots))]
    (hx + rr * cos(th), hy + rr * sin(th), length(roots))
end

# ---- outline checks -----------------------------------------------------------------------------------------------------------
function xrev(x, xh; w = 0.15)
    ile = argmin(x); n = 0
    for idx in (ile:-1:1, ile:length(x)), k in 2:length(idx)
        a = x[idx[k-1]]; b = x[idx[k]]
        (xh - w < a < xh + w || xh - w < b < xh + w) && b <= a && (n += 1)
    end
    n
end
function crosses(ax, ay, bx, by, cx, cy, dx, dy)
    o(px, py, qx, qy, rx, ry) = sign((qx - px) * (ry - py) - (qy - py) * (rx - px))
    (max(ax, bx) < min(cx, dx) || max(cx, dx) < min(ax, bx) || max(ay, by) < min(cy, dy) || max(cy, dy) < min(ay, by)) && return false
    o1 = o(ax, ay, bx, by, cx, cy); o2 = o(ax, ay, bx, by, dx, dy); o3 = o(cx, cy, dx, dy, ax, ay); o4 = o(cx, cy, dx, dy, bx, by)
    (o1 != o2 && o3 != o4)
end
function nself(x, y)
    n = length(x); c = 0
    for p in 1:n-1, q in p+2:n-1
        crosses(x[p], y[p], x[p+1], y[p+1], x[q], y[q], x[q+1], y[q+1]) && (c += 1)
    end
    c
end
minseg(x, y) = minimum(hypot(x[k+1] - x[k], y[k+1] - y[k]) for k in 1:length(x)-1)

"Check the closing side structure: original nodes up to the corner (exact), the corner, then rotated nodes (to 1e-14)."
function structure(af, f, xh, yh, dd, closing_upper)
    x0, y0 = af.x, af.y; ile0 = argmin(x0)
    xs = closing_upper ? x0[ile0:-1:1] : x0[ile0:end]; ys = closing_upper ? y0[ile0:-1:1] : y0[ile0:end]
    ile = argmin(f.x)
    fx = closing_upper ? f.x[ile:-1:1] : f.x[ile:end]; fy = closing_upper ? f.y[ile:-1:1] : f.y[ile:end]
    c = cos(dd); s = sin(dd)
    rot(px, py) = (xh + (px - xh) * c + (py - yh) * s, yh - (px - xh) * s + (py - yh) * c)
    k = 0
    while k < length(fx) && k < length(xs) && fx[k+1] == xs[k+1] && fy[k+1] == ys[k+1]; k += 1; end
    # node k+1 of the output is the corner; the rest must be rot(xs[j1:end])
    rest = length(fx) - (k + 1); m = length(xs)
    ok = rest >= 1
    if ok
        for q in 1:rest
            rx, ry = rot(xs[m-rest+q], ys[m-rest+q])
            (abs(rx - fx[k+1+q]) < 1e-13 && abs(ry - fy[k+1+q]) < 1e-13) || (ok = false; break)
        end
    end
    (ok, k, (fx[k+1], fy[k+1]))
end

secs = rev_sections()
push!(secs, ("n652415", load_airfoil(joinpath(BATT, "n652415.dat"))))
push!(secs, ("n66", load_airfoil(joinpath(BATT, "n66.dat"))))
push!(secs, ("n0012file", load_airfoil(joinpath(BATT, "n0012.dat"))))
push!(secs, ("n0006", naca4_airfoil(6)))

hinges = (0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.6, 0.75, 0.9, 0.95, 0.98)
defls = (-60.0, -45.0, -30.0, -20.0, -10.0, -3.0, -1.0, -0.3, -0.1, -0.01, 0.01, 0.1, 0.3, 1.0, 3.0, 10.0, 20.0, 30.0, 45.0, 60.0)
yhs = (0.5, 0.1, 0.9, 0.0, 1.0)
io = open(joinpath(@__DIR__, "out", "adversarial.txt"), "w"); pr(s) = (println(s); println(io, s); flush(io))
stats = Dict{String,Int}(); bump(k) = (stats[k] = get(stats, k, 0) + 1)
worst = Dict{String,Float64}()
for (lab, af) in secs, xh in hinges, d in defls, arc in (:xfoil, :inscribed), yht in yhs
    arc === :inscribed && yht != 0.5 && continue
    key = @sprintf("%-15s xh=%.2f d=%+6.2f %-9s yh=%.1f", lab, xh, d, arc, yht)
    bump("cases")
    f = try
        deflect_flap(af, xh, d; arc = arc, yhinge = yht, close = :intersect)
    catch e
        bump("error"); pr("ERROR  $key  " * first(sprint(showerror, e), 160)); continue
    end
    hx, hy = flap_hinge(af, xh; arc = arc, yhinge = yht)
    closing_upper = d < 0; ile0 = argmin(af.x)
    xs = closing_upper ? af.x[ile0:-1:1] : af.x[ile0:end]; ys = closing_upper ? af.y[ile0:-1:1] : af.y[ile0:end]
    dd = deg2rad(d)
    ok, k, corner = structure(af, f, hx, hy, dd, closing_upper)
    ok || (bump("structure"); pr("STRUCT $key  prefix $k"))
    ref = ref_corner(xs, ys, hx, hy, dd)
    if ref === nothing
        bump("noref"); pr("NOREF  $key")
    else
        dc = hypot(corner[1] - ref[1], corner[2] - ref[2])
        worst[lab] = max(get(worst, lab, 0.0), dc)
        dc > 1e-9 && (bump("corner_mismatch"); pr(@sprintf("CORNER %s  |jx - ref| %.2e  jx (%.6f %.6f) ref (%.6f %.6f) roots %d", key, dc, corner..., ref[1], ref[2], ref[3])))
    end
    nr = xrev(f.x, xh); ns = nself(f.x, f.y); ms = minseg(f.x, f.y)
    nr > 0 && (bump("xrev"); pr("XREV   $key  $nr"))
    ns > 0 && (bump("selfx"); pr("SELFX  $key  $ns"))
    ms < 1e-10 && (bump("sliver"); pr(@sprintf("SLIVER %s  min segment %.2e", key, ms)))
    all(isfinite, f.x) && all(isfinite, f.y) || (bump("nonfinite"); pr("NONFIN $key"))
end
pr("summary: " * join(["$k=$(stats[k])" for k in sort(collect(keys(stats)))], " "))
pr("largest |corner - reference| per section: " * join([@sprintf("%s %.1e", k, worst[k]) for k in sort(collect(keys(worst)))], ", "))
close(io)
