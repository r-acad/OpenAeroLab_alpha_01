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

"""
    deflect_flap(af, xhinge, delta_deg; arc=:xfoil, yhinge=0.5, narc=12) -> Airfoil

The airfoil `af` with a plain flap deflected by `delta_deg` degrees (positive: trailing edge down) about a hinge on the line
x = `xhinge`. `arc = :inscribed`: the hinge at the centre of the circle inscribed in the section on that line, the opening side
following that circle (tangent to both surfaces). `arc = :xfoil`: the hinge at `yhinge` of the local thickness above the lower
surface, an arc from the surface point on the hinge line (XFOIL's GDES FLAP). `narc` points close the opening side.

`merge` (default 0: off; `arc = :inscribed` only): a node of `af` closer to an inserted point (a tangent point, or the intersection
on the closing side) than `merge` times the length of the segment it bounds is left out. Why (6 Dec 2026): a node that lands
within 4e-6 chord of the intersection leaves a sliver segment, and the derivatives of the repanelled solution with respect to the
nodes then grow by an order of magnitude (they no longer predict finite changes); 0.1 is a usable value.
"""
function deflect_flap(af::Airfoil, xhinge::Real, delta_deg::Real; arc::Symbol = :xfoil, yhinge::Real = 0.5, narc::Int = 12, merge::Real = 0.0)
    iszero(delta_deg) && return af
    arc in (:xfoil, :inscribed) || throw(ArgumentError("arc = :xfoil or :inscribed"))
    0 <= merge < 0.5 || throw(ArgumentError("merge between 0 and 0.5"))
    dist(p, q) = hypot(_primal(p[1]) - _primal(q[1]), _primal(p[2]) - _primal(q[2]))
    x, y = af.x, af.y; n = length(x); ile = argmin([_primal(v) for v in x])
    # upper surface: nodes 1..ile (trailing edge -> leading edge, counter-clockwise outline), lower: ile..n
    xu = x[ile:-1:1]; yu = y[ile:-1:1]; xl = x[ile:n]; yl = y[ile:n]             # both from the leading edge aft
    if arc === :inscribed
        ycc, r, tu, tl = _inscribed_on_line(xu, yu, xl, yl, xhinge)
        T = promote_type(eltype(x), typeof(ycc), typeof(float(delta_deg)))
        xh = T(xhinge); yh = T(ycc)
    else
        yhu = _surface_y_at(xu, yu, xhinge); yhl = _surface_y_at(xl, yl, xhinge)
        T = promote_type(eltype(x), typeof(yhu), typeof(float(delta_deg)))
        xh = T(xhinge); yh = yhl + T(yhinge) * (yhu - yhl)
    end
    d = T(deg2rad(float(delta_deg))); c = cos(d); s = sin(d)
    rot(px, py) = (xh + (px - xh) * c + (py - yh) * s, yh - (px - xh) * s + (py - yh) * c)   # clockwise by d (TE down for d > 0)
    # each surface split at its break point (inscribed: the tangent point; xfoil: the hinge-line point), included in both parts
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
    if arc === :inscribed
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
    # the side that opens: the circle about the hinge from the forward break point to its rotated image
    function arcpts(pf, pa)
        rr = hypot(pf[1] - xh, pf[2] - yh); a0 = atan(pf[2] - yh, pf[1] - xh); a1 = atan(pa[2] - yh, pa[1] - xh)
        da = a1 - a0; da > pi && (da -= 2pi); da < -pi && (da += 2pi)
        [(xh + rr * cos(a0 + da * k / narc), yh + rr * sin(a0 + da * k / narc)) for k in 1:narc-1]
    end
    if delta_deg > 0                                                             # trailing edge down: upper opens, lower closes
        fl, al = cut(fl, al); upper = vcat(fu, arcpts(fu[end], au[1]), au)
        lower = vcat(fl, al[2:end])
    else                                                                         # trailing edge up: lower opens, upper closes
        fu, au = cut(fu, au); upper = vcat(fu, au[2:end])
        lower = vcat(fl, arcpts(fl[end], al[1]), al)
    end
    # back to the counter-clockwise outline: upper trailing edge -> leading edge -> lower trailing edge
    pts = vcat(reverse(upper), lower[2:end])
    return Airfoil(string(af.name, "_flap", round(Float64(_primal(float(delta_deg))); digits=2)), [p[1] for p in pts], [p[2] for p in pts])
end
