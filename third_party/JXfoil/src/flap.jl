# A plain flap (control surface) deflected about a hinge (2 Dec 2026). Two constructions of the hinge and the gap:
#
#   arc = :inscribed (the user, 2 Dec 2026: "draw an inscribed circle in the airfoil centered on the hinge line"): the hinge is the
#     centre of the circle inscribed in the section on the hinge line x = xhinge, tangent to both surfaces (its height chosen so
#     that its distances to the upper and lower surfaces are equal). The control surface's nose is that circle: on the side that
#     opens, the exposed contour runs along the circle from the tangent point to its rotated image, so it joins both surfaces with
#     a continuous tangent; on the side that closes, the main surface and the rotated control surface are cut at their
#     intersection (just ahead of the tangent point).
#   arc = :xfoil (the first version, as XFOIL's GDES FLAP): the hinge at the fraction yhinge of the local thickness above the lower
#     surface; on the opening side an arc about the hinge from the surface point on the hinge line (radius: their distance, so
#     neither inscribed nor tangent to the surfaces).
#   arc = :tangent (29 Dec 2026): the control as it is built, for a hinge at any height: the control's nose is round about the hinge and touches
#     each surface where the perpendicular from the hinge meets it, so its radius on that side is the hinge's distance from the surface. Turning
#     carries the nose along itself: the exposed part is that circle, without a corner at either end. The hinge height `yhinge` is the share of the
#     two distances that lies below the hinge (0 on the lower surface, 0.5 the inscribed circle, 1 on the upper surface).
#
# Generic in the number type: with dual coordinates the deflected outline carries their derivatives (the inscribed centre by its
# implicit equation; which nodes are cut and which segments hold the tangent points are discrete choices).

"Interpolated y of a surface polyline (xs, ys) at x (xs monotonic)."
function _surface_y_at(xs, ys, x)
    for k in 1:length(xs)-1
        if (xs[k] - x) * (xs[k+1] - x) <= 0 && xs[k] != xs[k+1]
            w = (x - xs[k]) / (xs[k+1] - xs[k])
            return ys[k] + w * (ys[k+1] - ys[k])
        end
    end
    throw(ArgumentError("hinge line x = $x outside the surface"))
end

"Intersection of segments p1-p2 and q1-q2: (found, point, parameter on p, parameter on q)."
function _seg_intersect(p1, p2, q1, q2)
    r = (p2[1] - p1[1], p2[2] - p1[2]); s = (q2[1] - q1[1], q2[2] - q1[2])
    den = r[1] * s[2] - r[2] * s[1]
    iszero(den) && return (false, p1, 0.0, 0.0)
    t = ((q1[1] - p1[1]) * s[2] - (q1[2] - p1[2]) * s[1]) / den
    u = ((q1[1] - p1[1]) * r[2] - (q1[2] - p1[2]) * r[1]) / den
    ok = 0 <= t <= 1 && 0 <= u <= 1
    return (ok, (p1[1] + t * r[1], p1[2] + t * r[2]), t, u)
end

"""Nearest point of the polyline (xs, ys) to (px, py): (distance, segment index k, parameter t on segment k, point)."""
function _nearest_on_polyline(xs, ys, px, py)
    best = (Inf, 1, 0.0); bk = 1
    for k in 1:length(xs)-1
        ax = _primal(xs[k]); ay = _primal(ys[k]); bx = _primal(xs[k+1]); by = _primal(ys[k+1])
        dx = bx - ax; dy = by - ay; l2 = dx * dx + dy * dy
        t = l2 > 0 ? clamp(((_primal(px) - ax) * dx + (_primal(py) - ay) * dy) / l2, 0.0, 1.0) : 0.0
        d = hypot(ax + t * dx - _primal(px), ay + t * dy - _primal(py))
        d < best[1] && (best = (d, k, t))
    end
    k = best[2]; ax, ay, bx, by = xs[k], ys[k], xs[k+1], ys[k+1]
    dx = bx - ax; dy = by - ay; l2 = dx * dx + dy * dy
    t = best[3] <= 0 ? zero(l2) : best[3] >= 1 ? one(l2) : ((px - ax) * dx + (py - ay) * dy) / l2      # generic in the number type
    qx = ax + t * dx; qy = ay + t * dy
    return (hypot(qx - px, qy - py), k, t, (qx, qy))
end

"""The circle inscribed in the section on the line x = xh, tangent to the upper polyline U and the lower L (both from the leading
edge aft): (centre y, radius, upper tangent (point, segment, parameter), lower tangent (point, segment, parameter))."""
function _inscribed_on_line(xu, yu, xl, yl, xh)
    yu_h = _primal(_surface_y_at(xu, yu, xh)); yl_h = _primal(_surface_y_at(xl, yl, xh))
    f(y) = _nearest_on_polyline(xu, yu, xh, y)[1] - _nearest_on_polyline(xl, yl, xh, y)[1]
    lo = yl_h; hi = yu_h                                                        # f(lo) < 0 < f(hi)... in distances: f(lo) > 0
    flo = _primal(f(lo)); fhi = _primal(f(hi))
    for _ in 1:80
        mid = (lo + hi) / 2; fm = _primal(f(mid))
        (fm > 0) == (flo > 0) ? (lo = mid; flo = fm) : (hi = mid; fhi = fm)
        hi - lo < 1e-14 && break
    end
    y0 = (lo + hi) / 2; h = 1e-7; fp = (_primal(f(y0 + h)) - _primal(f(y0 - h))) / (2h)
    yc = y0 - f(y0) / fp                         # one Newton step on the generic f: the exact first-order dependence on the nodes
    du = _nearest_on_polyline(xu, yu, xh, yc); dl = _nearest_on_polyline(xl, yl, xh, yc)
    return (yc, (du[1] + dl[1]) / 2, (du[4], du[2], du[3]), (dl[4], dl[2], dl[3]))
end

"""The hinge on the line x = xh whose distance from the lower surface is the share `w` of its distances from both: (centre y, upper radius, upper foot
(point, segment, parameter), lower radius, lower foot). The feet are where the perpendiculars from the hinge meet the surfaces."""
function _hinge_between(xu, yu, xl, yl, xh, w)
    0 <= w <= 1 || throw(ArgumentError("yhinge between 0 (lower surface) and 1 (upper surface)"))
    yc = if w == 0
        _surface_y_at(xl, yl, xh)
    elseif w == 1
        _surface_y_at(xu, yu, xh)
    else
        f(y) = (1 - w) * _nearest_on_polyline(xl, yl, xh, y)[1] - w * _nearest_on_polyline(xu, yu, xh, y)[1]        # rises with y
        lo = _primal(_surface_y_at(xl, yl, xh)); hi = _primal(_surface_y_at(xu, yu, xh))
        for _ in 1:80
            mid = (lo + hi) / 2; _primal(f(mid)) < 0 ? (lo = mid) : (hi = mid)
            hi - lo < 1e-14 && break
        end
        y0 = (lo + hi) / 2; h = min(1e-7, 0.1 * w * (1 - w) * (_primal(_surface_y_at(xu, yu, xh)) - _primal(_surface_y_at(xl, yl, xh))))
        y0 - f(y0) * 2h / (_primal(f(y0 + h)) - _primal(f(y0 - h)))                # one Newton step: the exact first-order dependence on the nodes
    end
    u = _nearest_on_polyline(xu, yu, xh, yc); l = _nearest_on_polyline(xl, yl, xh, yc)
    return (yc, u[1], (u[4], u[2], u[3]), l[1], (l[4], l[2], l[3]))
end

"""
    flap_nose(af, xhinge; yhinge=0.5) -> (; hinge, upper_radius, lower_radius, upper_foot, lower_foot)

The nose of the control surface of `deflect_flap(af, xhinge, delta; arc=:tangent, yhinge)`: the hinge (x, y), the nose's radius of curvature on each side
(the hinge's distance from that surface; equal for `yhinge = 0.5`) and the points where the nose touches the surfaces of the section.
"""
function flap_nose(af::Airfoil, xhinge::Real; yhinge::Real = 0.5)
    x, y = af.x, af.y; n = length(x); ile = argmin([_primal(v) for v in x])
    yc, ru, u, rl, l = _hinge_between(x[ile:-1:1], y[ile:-1:1], x[ile:n], y[ile:n], xhinge, yhinge)
    return (; hinge = (xhinge, yc), upper_radius = ru, lower_radius = rl, upper_foot = u[1], lower_foot = l[1])
end

"""
    deflect_flap(af, xhinge, delta_deg; arc=:xfoil, yhinge=0.5, narc=12, merge=0.0, close=:intersect) -> Airfoil

The airfoil `af` with a plain flap deflected by `delta_deg` degrees (positive: trailing edge down) about a hinge on the line
x = `xhinge`. `arc = :inscribed`: the hinge at the centre of the circle inscribed in the section on that line, the opening side
following that circle (tangent to both surfaces). `arc = :xfoil`: the hinge at `yhinge` of the local thickness above the lower
surface, an arc from the surface point on the hinge line (XFOIL's GDES FLAP). `arc = :tangent`: the control as it is built, for a hinge at any
height: `yhinge` is the share of the hinge's two distances from the surfaces that lies below it, and the opening side follows the control's round
nose, a circle about the hinge that touches the surface (`flap_nose` gives its radius). `narc` points close the opening side.

`merge` (default 0: off): a node of `af` closer to an inserted point (with `arc = :inscribed` or `:tangent` a tangent point; with either arc and
either `close` the intersection on the closing side) than `merge` times the length of the segment it bounds is left out. Why
(6 Dec 2026): a node that lands within 4e-6 chord of the intersection leaves a sliver segment, and the derivatives of the
repanelled solution with respect to the nodes then grow by an order of magnitude (they no longer predict finite changes); 0.1 is a
usable value.

`close` selects the cut on the side that closes (the lower surface for `delta_deg > 0`, the upper for `delta_deg < 0`):
- `:legacy` (the default until 29 Dec 2026, for repeating earlier results): the surface ahead of the break point (`arc = :xfoil`: the surface
  point on the hinge line; `:inscribed`: the tangent point) is cut with the rotated surface behind it, at a crossing searched near
  the break point; where there is none, the two parts are joined as they are. With `arc = :xfoil` the crossing usually lies aft of
  the hinge line, out of reach, so the outline keeps a notch and, at some deflections, folds back on itself (x reverses: defect D-1
  of 11 Dec 2026; hinge 0.75: XFOIL's 280-node NACA 0012 at +-9..+-11 deg, the NACA 65(2)-415 at -3..-24 deg).
- `:intersect` (default): the whole surface (fixed) is cut with its rotated image (the flap) at their crossing nearest the hinge whose fixed
  point lies ahead of the flap point along the surface, as XFOIL's GDES FLAP does (FLAP in xgdes.f; its SSS in xgeom.f: the two
  surface points equally far from the hinge that subtend the deflection). The outline keeps the fixed surface up to the crossing
  and the rotated surface from it, and the crossing is inserted, wherever it lies: aft of the hinge line (small and moderate
  deflections) the fixed nodes between the hinge line and the crossing stay; ahead of it (large deflections) the fixed nodes
  between the crossing and the hinge line are dropped. It does not depend on the break point. The hinge must lie inside the
  section or on the closing surface (then the cut is at the hinge, as XFOIL's). Beyond the closing surface no crossing has the
  fixed point ahead, and beyond the opening surface the cut has no meaning; near the nose (hinge x below about 0.05) it can fail.
  An `ArgumentError` if no crossing passes (also at deflections near 180 deg). With `arc = :inscribed` and `merge = 0` it equals
  `:legacy` to rounding; with `merge > 0` the legacy split also drops a closing-side node near the tangent point, so at merge 0.1
  the two differ by up to 8e-5 chord on sections of 100-280 nodes, 2e-4 on a 57-node table and 8e-4 on a 17-node outline (more
  at larger merge). The search skips segment pairs by their distance from the hinge (about 0.02 s at 6000 nodes).
"""
function deflect_flap(af::Airfoil, xhinge::Real, delta_deg::Real; arc::Symbol = :xfoil, yhinge::Real = 0.5, narc::Int = 12, merge::Real = 0.0,
                      close::Symbol = :intersect)
    iszero(delta_deg) && return af
    arc in (:xfoil, :inscribed, :tangent) || throw(ArgumentError("arc = :xfoil, :inscribed or :tangent"))
    0 <= merge < 0.5 || throw(ArgumentError("merge between 0 and 0.5"))
    close in (:legacy, :intersect) || throw(ArgumentError("close = :legacy or :intersect"))
    dist(p, q) = hypot(_primal(p[1]) - _primal(q[1]), _primal(p[2]) - _primal(q[2]))
    x, y = af.x, af.y; n = length(x); ile = argmin([_primal(v) for v in x])
    # upper surface: nodes 1..ile (trailing edge -> leading edge, counter-clockwise outline), lower: ile..n
    xu = x[ile:-1:1]; yu = y[ile:-1:1]; xl = x[ile:n]; yl = y[ile:n]             # both from the leading edge aft
    if arc === :inscribed
        ycc, r, tu, tl = _inscribed_on_line(xu, yu, xl, yl, xhinge)
        T = promote_type(eltype(x), typeof(ycc), typeof(float(delta_deg)))
        xh = T(xhinge); yh = T(ycc)
    elseif arc === :tangent
        ycc, _, tu, _, tl = _hinge_between(xu, yu, xl, yl, xhinge, yhinge)
        T = promote_type(eltype(x), typeof(ycc), typeof(float(delta_deg)))
        xh = T(xhinge); yh = T(ycc)
    else
        yhu = _surface_y_at(xu, yu, xhinge); yhl = _surface_y_at(xl, yl, xhinge)
        T = promote_type(eltype(x), typeof(yhu), typeof(float(delta_deg)))
        xh = T(xhinge); yh = yhl + T(yhinge) * (yhu - yhl)
    end
    d = T(deg2rad(float(delta_deg))); c = cos(d); s = sin(d)
    rot(px, py) = (xh + (px - xh) * c + (py - yh) * s, yh - (px - xh) * s + (py - yh) * c)   # clockwise by d (TE down for d > 0)
    # each surface split at its break point (inscribed, tangent: the tangent point; xfoil: the hinge-line point), included in both parts
    function split_at(xs, ys, k, p)
        k1 = k; k2 = k + 1
        if merge > 0                                                             # a node almost on the break point is left out
            l = dist((xs[k], ys[k]), (xs[k+1], ys[k+1]))
            k > 1 && dist((xs[k], ys[k]), p) < merge * l && (k1 = k - 1)
            k + 1 < length(xs) && dist((xs[k+1], ys[k+1]), p) < merge * l && (k2 = k + 2)
        end
        fwd = vcat([(xs[i], ys[i]) for i in 1:k1], [p])
        aft = vcat([p], [(xs[i], ys[i]) for i in k2:length(xs)])
        fwd, [rot(q...) for q in aft]
    end
    function split_x(xs, ys, yhs)
        k = findfirst(>=(xhinge), xs) - 1
        aft = [(xs[i], ys[i]) for i in k+1:length(xs) if xs[i] > xhinge]
        vcat([(xs[i], ys[i]) for i in 1:k], [(xh, yhs)]), [rot(q...) for q in vcat([(xh, yhs)], aft)]
    end
    if arc !== :xfoil
        fu, au = split_at(xu, yu, tu[2], tu[1]); fl, al = split_at(xl, yl, tl[2], tl[1])
    else
        fu, au = split_x(xu, yu, _surface_y_at(xu, yu, xhinge)); fl, al = split_x(xl, yl, _surface_y_at(xl, yl, xhinge))
    end
    # the side that closes: cut forward and rotated parts at their intersection (searched near the break point)
    function cut(fwd, aft)
        for i in length(fwd)-1:-1:max(1, length(fwd) - 60), j in 1:min(length(aft) - 1, 60)
            ok, p, _, _ = _seg_intersect(fwd[i], fwd[i+1], aft[j], aft[j+1])
            ok || continue
            i1 = i; j1 = j + 1
            if merge > 0                                                         # a node almost on the intersection is left out
                i > 1 && dist(fwd[i], p) < merge * dist(fwd[i], fwd[i+1]) && (i1 = i - 1)
                j + 1 < length(aft) && dist(aft[j+1], p) < merge * dist(aft[j], aft[j+1]) && (j1 = j + 2)
            end
            return vcat(fwd[1:i1], [p]), vcat([p], aft[j1:end])
        end
        return fwd, aft                                                          # no crossing found: leave as is
    end
    # close = :intersect (11 Dec 2026, D-1): the side that closes as XFOIL's FLAP cuts it. The whole surface xs, ys (leading edge aft)
    # is the fixed part, its image rotated about the hinge the flap; every crossing of a fixed segment i (parameter t) with a flap
    # segment j (parameter u) is a pair of surface points equally far from the hinge that the rotation joins, and the one wanted has
    # the fixed point ahead of the flap point (i + t <= j + u: the rotation carries the flap point forward onto it) and lies nearest
    # the hinge (at small deflections a second one can appear near the nose, where the distance from the hinge has a maximum; with
    # the hinge inside the section the polar angle about it grows along the surface, so the ordering test rejects nothing there).
    # The search compares plain values; the point is computed in the number type.
    # The ordering test allows 1e-9 (in segments; F1 of the review, 11 Dec 2026): with the hinge on the closing surface the only
    # crossing is the hinge itself, where t = u and rounding can leave i + t a few 1e-15 above j + u. A crossing admitted only by
    # the tolerance has its two surface points within 1e-9 of a segment length L of each other, so its distance from the hinge is at
    # most 1e-9 L / (2 sin(|d|/2)): the hinge is on the surface. Rounding of i + t is below m * eps (1e-12 at m = 6000).
    function cut_whole(xs, ys)
        m = length(xs); F = [(xs[i], ys[i]) for i in 1:m]; R = [rot(q...) for q in F]
        fp = [(_primal(q[1]), _primal(q[2])) for q in F]; rp = [(_primal(q[1]), _primal(q[2])) for q in R]
        hx = _primal(xh); hy = _primal(yh); best = (Inf, 0, 0)
        # F2 of the review: the rotation keeps distances from the hinge, so a segment and its image share the range [lo, hi] of
        # those distances. A pair whose ranges lie more than 1e-9 apart cannot cross, and one whose nearer bound exceeds the best
        # distance so far by more than 1e-9 cannot replace it (1e-9 is far above rounding), so both are skipped untested: the
        # pairs that are tested, their order and the answer are those of the full search, at a fraction of its cost.
        lo = zeros(m - 1); hi = zeros(m - 1)
        for k in 1:m-1
            ax = fp[k][1] - hx; ay = fp[k][2] - hy; bx = fp[k+1][1] - hx; by = fp[k+1][2] - hy; ex = bx - ax; ey = by - ay
            l2 = ex^2 + ey^2; w = l2 > 0 ? clamp(-(ax * ex + ay * ey) / l2, 0.0, 1.0) : 0.0
            lo[k] = hypot(ax + w * ex, ay + w * ey); hi[k] = max(hypot(ax, ay), hypot(bx, by))
        end
        for i in 1:m-1, j in 1:m-1
            (lo[i] > hi[j] + 1e-9 || lo[j] > hi[i] + 1e-9 || max(lo[i], lo[j]) > best[1] + 1e-9) && continue
            ok, p, t, u = _seg_intersect(fp[i], fp[i+1], rp[j], rp[j+1])
            (ok && i + t <= j + u + 1e-9) || continue
            r = hypot(p[1] - hx, p[2] - hy)
            r < best[1] && (best = (r, i, j))
        end
        best[2] > 0 || throw(ArgumentError("deflect_flap(close = :intersect): the rotated flap surface does not cross the fixed surface"))
        _, i, j = best
        p = _seg_intersect(F[i], F[i+1], R[j], R[j+1])[2]
        i1 = i; j1 = j + 1                    # a node on the intersection (with merge > 0: almost on it) is left out: no zero-length segment
        i > 1 && dist(F[i], p) <= merge * dist(F[i], F[i+1]) && (i1 = i - 1)
        j + 1 < m && dist(R[j+1], p) <= merge * dist(R[j], R[j+1]) && (j1 = j + 2)
        return vcat(F[1:i1], [p]), vcat([p], R[j1:end])
    end
    # the side that opens: the circle about the hinge from the forward break point to its rotated image
    function arcpts(pf, pa)
        rr = hypot(pf[1] - xh, pf[2] - yh); a0 = atan(pf[2] - yh, pf[1] - xh); a1 = atan(pa[2] - yh, pa[1] - xh)
        da = a1 - a0; da > pi && (da -= 2pi); da < -pi && (da += 2pi)
        [(xh + rr * cos(a0 + da * k / narc), yh + rr * sin(a0 + da * k / narc)) for k in 1:narc-1]
    end
    # about a hinge on the surface that opens, or all but on it, the control's round nose is a point: one node, not narc + 1 almost on top of
    # each other, through which no spline can be drawn (an arc under 1e-6: the outline moves by less than that)
    opened(f, a) = arc === :tangent && dist(f[end], (xh, yh))*abs(_primal(d)) <= 1e-6 ? vcat(f, a[2:end]) : vcat(f, arcpts(f[end], a[1]), a)
    if delta_deg > 0                                                             # trailing edge down: upper opens, lower closes
        fl, al = close === :intersect ? cut_whole(xl, yl) : cut(fl, al); upper = opened(fu, au)
        lower = vcat(fl, al[2:end])
    else                                                                         # trailing edge up: lower opens, upper closes
        fu, au = close === :intersect ? cut_whole(xu, yu) : cut(fu, au); upper = vcat(fu, au[2:end])
        lower = opened(fl, al)
    end
    # back to the counter-clockwise outline: upper trailing edge -> leading edge -> lower trailing edge
    pts = vcat(reverse(upper), lower[2:end])
    return Airfoil(string(af.name, "_flap", round(Float64(_primal(float(delta_deg))); digits=2)), [p[1] for p in pts], [p[2] for p in pts])
end
