# A plain flap (control surface) deflected about a hinge (2 Dec 2026), in the manner of XFOIL's GDES FLAP: the part of the outline
# aft of the hinge line x = xhinge is rotated by delta (degrees, positive trailing edge down) about the hinge point, which lies at
# the fraction yhinge of the local thickness above the lower surface (XFOIL's default 0.5: mid-thickness). On the side that opens,
# the gap is closed by a circular arc about the hinge point; on the side that closes, the two surfaces are cut at their
# intersection. Generic in the number type: with dual coordinates the deflected outline carries their derivatives (the
# intersection point is a smooth function of the nodes; which nodes are cut is a discrete choice).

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

"""
    deflect_flap(af, xhinge, delta_deg; yhinge=0.5, narc=12) -> Airfoil

The airfoil `af` with a plain flap deflected by `delta_deg` degrees (positive: trailing edge down) about the hinge at x = `xhinge`,
`yhinge` of the local thickness above the lower surface. `narc` points close the opening side with a circular arc about the hinge.
"""
function deflect_flap(af::Airfoil, xhinge::Real, delta_deg::Real; yhinge::Real = 0.5, narc::Int = 12)
    iszero(delta_deg) && return af
    x, y = af.x, af.y; n = length(x); ile = argmin(x)
    # upper surface: nodes 1..ile (trailing edge -> leading edge, counter-clockwise outline), lower: ile..n
    xu = x[ile:-1:1]; yu = y[ile:-1:1]; xl = x[ile:n]; yl = y[ile:n]             # both from the leading edge aft
    yhu = _surface_y_at(xu, yu, xhinge); yhl = _surface_y_at(xl, yl, xhinge)
    T = promote_type(eltype(x), typeof(yhu), typeof(float(delta_deg)))
    xh = T(xhinge); yh = yhl + T(yhinge) * (yhu - yhl)
    d = T(deg2rad(float(delta_deg))); c = cos(d); s = sin(d)
    rot(px, py) = (xh + (px - xh) * c + (py - yh) * s, yh - (px - xh) * s + (py - yh) * c)   # clockwise by d (TE down for d > 0)
    # each surface split at the hinge line, the hinge-line point included in both parts
    function split(xs, ys, yhs)
        k = findfirst(>=(xhinge), xs)
        fwd = vcat([(xs[i], ys[i]) for i in 1:k-1], [(xh, yhs)])
        aft = vcat([(xh, yhs)], [(xs[i], ys[i]) for i in k:length(xs) if xs[i] > xhinge])
        fwd, [rot(p...) for p in aft]
    end
    fu, au = split(xu, yu, yhu); fl, al = split(xl, yl, yhl)
    # the side that closes: cut forward and rotated parts at their intersection (searched near the hinge)
    function cut(fwd, aft)
        for i in length(fwd)-1:-1:max(1, length(fwd) - 60), j in 1:min(length(aft) - 1, 60)
            ok, p, _, _ = _seg_intersect(fwd[i], fwd[i+1], aft[j], aft[j+1])
            ok && return vcat(fwd[1:i], [p]), vcat([p], aft[j+1:end])
        end
        return fwd, aft                                                          # no crossing found: leave as is
    end
    # the side that opens: a circular arc about the hinge from the forward hinge-line point to the rotated one
    function arc(pf, pa)
        r = hypot(pf[1] - xh, pf[2] - yh); a0 = atan(pf[2] - yh, pf[1] - xh); a1 = atan(pa[2] - yh, pa[1] - xh)
        da = a1 - a0; da > pi && (da -= 2pi); da < -pi && (da += 2pi)
        [(xh + r * cos(a0 + da * k / narc), yh + r * sin(a0 + da * k / narc)) for k in 1:narc-1]
    end
    if delta_deg > 0                                                             # trailing edge down: upper opens, lower closes
        fl, al = cut(fl, al); upper = vcat(fu, arc(fu[end], au[1]), au)
        lower = vcat(fl, al[2:end])
    else                                                                         # trailing edge up: lower opens, upper closes
        fu, au = cut(fu, au); upper = vcat(fu, au[2:end])
        lower = vcat(fl, arc(fl[end], al[1]), al)
    end
    # back to the counter-clockwise outline: upper trailing edge -> leading edge -> lower trailing edge
    pts = vcat(reverse(upper), lower[2:end])
    return Airfoil(string(af.name, "_flap", round(Float64(_primal(float(delta_deg))); digits=2)), [p[1] for p in pts], [p[2] for p in pts])
end
