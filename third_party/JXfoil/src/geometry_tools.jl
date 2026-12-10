# Geometry tools (8 Dec 2026): XFOIL's GDES commands that change or measure a section, as functions from an airfoil to an airfoil
# (or to numbers). Ports of xgeom.f (XLFIND, SOPPS, NORM, GEOPAR, AECALC, TCCALC, LERSCL, CANG, IJSECT, INTER), xtcam.f (GETCAM,
# GETMAX, THKCAM, TCSET, HIPNT), xgdes.f (TGAP, LERAD, the ADEG/TRAN/SCAL/DERO/UNIT commands) and sort.f (SORTOL).
#
#   XFOIL command          here
#   TSET, TFAC             set_thickness_camber, scale_thickness_camber
#   HIGH                   set_highpoints
#   LERA                   scale_le_radius
#   TGAP                   set_te_gap
#   UNIT, DERO             normalize_airfoil, derotate_airfoil
#   ADEG, TRAN, SCAL       rotate_airfoil, translate_airfoil, scale_airfoil
#   CANG                   corner_angles
#   BEND                   bending_properties
#   (the geometry panel)   geometry_parameters, thickness_camber
#   INTE (top level)       interpolate_airfoils
#
# Every function keeps the points of the airfoil it is given (their number and order): XFOIL changes its buffer airfoil in place
# and so do these. `tol` is the stopping tolerance of the search for the point opposite a given point (XFOIL's SOPPS), relative
# to the outline's length. The default, 1e-12, finds the opposite point to rounding. XFOIL stops at 1e-5, some points before a
# Newton step and some after one, which leaves the ten to twenty points nearest the leading edge of its changed sections uneven
# by 1e-5 to 4e-5 chord from one point to the next (measured: validation record, stage 5); `tol = 1e-5` reproduces the
# executable's coordinates to its seven printed digits.

const _XFOIL_SOPPS_TOL = 1.0e-5
const _GEOM_TOL = 1.0e-12

"Outline nodes, arc length and the two spline derivative arrays (XFOIL's SCALC and SEGSPL)."
function _geom_spline(af::Airfoil)
    x, y = _xfoil_buffer_nodes(af)
    s = _scalc(x, y)
    return x, y, s, _segspl(x, s), _segspl(y, s)
end
_geom_spline(x, y) = (s = _scalc(x, y); (s, _segspl(x, s), _segspl(y, s)))

"Leading-edge point, trailing-edge midpoint, chord and the unit chord vector, as every GDES routine sets them."
function _chord_frame(x, xp, y, yp, s, sle)
    n = length(x)
    xle = _seval(sle, x, xp, s); yle = _seval(sle, y, yp, s)
    xte = 0.5 * (x[1] + x[n]); yte = 0.5 * (y[1] + y[n])
    chord = sqrt((xte - xle)^2 + (yte - yle)^2)
    return xle, yle, xte, yte, chord, (xte - xle) / chord, (yte - yle) / chord
end

"Arc length of the leftmost point, where dx/ds = 0 (XFOIL's XLFIND)."
function _xlfind(x, xp, y, yp, s)
    n = length(x); dslen = s[n] - s[1]; dseps = _primal(dslen) * 1.0e-5
    i = n - 1
    for k in 3:(n - 2)
        if _primal(x[k + 1] - x[k]) > 0
            i = k; break
        end
    end
    sle = s[i] + zero(x[1])
    _primal(s[i]) == _primal(s[i - 1]) && return sle                 # sharp leading edge
    for _ in 1:50
        dsle = -_deval(sle, x, xp, s) / _d2val(sle, x, xp, s)
        lim = 0.01 * abs(_primal(dslen))
        _primal(dsle) < -lim && (dsle = -lim + zero(dsle)); _primal(dsle) > lim && (dsle = lim + zero(dsle))
        sle += dsle
        abs(_primal(dsle)) < dseps && return sle
    end
    return s[i] + zero(x[1])
end

"Arc length of the point opposite `si`: the same chordwise position on the other surface (XFOIL's SOPPS)."
function _sopps(si, x, xp, y, yp, s, sle; tol::Real = _GEOM_TOL)
    n = length(x); slen = _primal(s[n] - s[1])
    xle, yle, _, _, _, dxc, dyc = _chord_frame(x, xp, y, yp, s, sle)
    in, inopp = _primal(si) < _primal(sle) ? (1, n) : (n, 1)
    sfrac = (si - sle) / (s[in] - sle)
    sopp0 = sle + sfrac * (s[inopp] - sle) + zero(xle)
    abs(_primal(sfrac)) <= 1.0e-5 && return sle + zero(sopp0)
    xbar = (_seval(si, x, xp, s) - xle) * dxc + (_seval(si, y, yp, s) - yle) * dyc
    sopp = sopp0
    for _ in 1:12
        res = (_seval(sopp, x, xp, s) - xle) * dxc + (_seval(sopp, y, yp, s) - yle) * dyc - xbar
        resd = _deval(sopp, x, xp, s) * dxc + _deval(sopp, y, yp, s) * dyc
        abs(_primal(res)) / slen < tol && return sopp
        iszero(_primal(resd)) && break
        dsopp = -res / resd
        sopp += dsopp
        abs(_primal(dsopp)) / slen < tol && return sopp
    end
    # not converged to `tol` in XFOIL's 12 steps: the last iterate if it meets XFOIL's own test, else XFOIL's fallback
    res = (_seval(sopp, x, xp, s) - xle) * dxc + (_seval(sopp, y, yp, s) - yle) * dyc - xbar
    return abs(_primal(res)) / slen < _XFOIL_SOPPS_TOL ? sopp : sopp0
end

"Sort (s, w) by s and drop near-duplicate points (XFOIL's SORTOL, its passes kept)."
function _sortol!(tol, s::Vector, w::Vector)
    kk = length(s)
    for _ in 1:1234
        done = true
        for k in 1:(kk - 1)
            if _primal(s[k + 1]) < _primal(s[k])
                s[k], s[k + 1] = s[k + 1], s[k]; w[k], w[k + 1] = w[k + 1], w[k]; done = false
            end
        end
        done && break
    end
    while true
        kks = kk; done = true
        for k in 1:kks
            k >= kk && continue
            dsq = _primal(s[k] - s[k + 1])^2 + _primal(w[k] - w[k + 1])^2
            dsq >= tol * tol && continue
            kk -= 1
            for kt in (k + 1):kk
                s[kt] = s[kt + 1]; w[kt] = w[kt + 1]
            end
            done = false
        end
        done && break
    end
    resize!(s, kk); resize!(w, kk)
    return s, w
end

"Camber line and half-thickness against x, sorted from the leftmost point (XFOIL's GETCAM)."
function _getcam(x, xp, y, yp, s; tol::Real = _GEOM_TOL)
    n = length(x)
    sl = _xlfind(x, xp, y, yp, s)
    xl = _seval(sl, x, xp, s); yl = _seval(sl, y, yp, s)
    T = typeof(xl + yl + s[1])
    xcm = Vector{T}(undef, n + 1); ycm = similar(xcm); xtk = similar(xcm); ytk = similar(xcm)
    for i in 1:n
        sopp = _sopps(s[i], x, xp, y, yp, s, sl; tol = tol)
        xopp = _seval(sopp, x, xp, s); yopp = _seval(sopp, y, yp, s)
        xcm[i] = 0.5 * (x[i] + xopp); ycm[i] = 0.5 * (y[i] + yopp)
        xtk[i] = xcm[i]; ytk[i] = abs(0.5 * (y[i] - yopp))
    end
    told = 1.0e-5 * _primal(s[n] - s[1])
    xcm[n + 1] = xl; ycm[n + 1] = yl
    _sortol!(told, xcm, ycm)
    yof = ycm[1]
    ycm .-= yof
    xtk[n + 1] = xl; ytk[n + 1] = zero(T)
    _sortol!(told, xtk, ytk)
    return xcm, ycm, xtk, ytk, sl, xl, yl
end

"Position and value of the largest |y| of the splined y(x) (XFOIL's GETMAX)."
function _getmax(x, y)
    n = length(x); xlen = _primal(x[n] - x[1]); xtol = xlen * 1.0e-5
    yp = _segspl(y, x)
    ymax0 = y[1]; xmax0 = x[1] + zero(y[1]); ddx = zero(_primal(x[1]))
    for i in 2:n
        if abs(_primal(y[i])) > abs(_primal(ymax0))
            ymax0 = y[i]; xmax0 = 0.5 * (x[i - 1] + x[i]) + zero(y[1])
            ddx = 0.5 * abs(_primal(x[min(i + 1, n)] - x[i - 1]))    # XFOIL reads X(N+1) when the largest value is the last point
        end
    end
    xmax = xmax0
    for _ in 1:10
        ymax = _seval(xmax, y, yp, x)
        res = _deval(xmax, y, yp, x); resp = _d2val(xmax, y, yp, x)
        abs(xlen * _primal(resp)) < 1.0e-6 && return xmax, ymax
        dx = -res / resp
        abs(_primal(dx)) > 0.5 * ddx && (dx = sign(_primal(dx)) * 0.5 * ddx + zero(dx))
        xmax += dx
        abs(_primal(dx)) < xtol && return xmax, ymax
    end
    return xmax0, ymax0 + zero(xmax0)
end

"""
    thickness_camber(af; tol = 1e-12)

Largest thickness and camber of the section and where they are, from the splined thickness and camber distributions (the two
lines XFOIL prints at TSET, TFAC and HIGH), with the distributions themselves:
`(thickness, xthickness, camber, xcamber, xc, yc, xt, yt)`; `yt` is the half-thickness. Measured along y at equal x, from the
leftmost point: for a section whose chord line is not along x, see `geometry_parameters`.
"""
function thickness_camber(af::Airfoil; tol::Real = _GEOM_TOL)
    x, y, s, xp, yp = _geom_spline(af)
    xcm, ycm, xtk, ytk, _, _, _ = _getcam(x, xp, y, yp, s; tol = tol)
    cx, cy = _getmax(xcm, ycm); tx, ty = _getmax(xtk, ytk)
    return (thickness = 2 * ty, xthickness = tx, camber = cy, xcamber = cx, xc = xcm, yc = ycm, xt = xtk, yt = ytk)
end

"Area properties of the outline (XFOIL's AECALC): itype 1 the solid section, 2 a skin of unit thickness."
function _aecalc(x, y, itype::Int)
    n = length(x); T = typeof(x[1] * y[1] + zero(x[1]))
    sint = zero(T); aint = zero(T); xint = zero(T); yint = zero(T); xxint = zero(T); xyint = zero(T); yyint = zero(T)
    for io in 1:n
        ip = io == n ? 1 : io + 1
        dx = x[io] - x[ip]; dy = y[io] - y[ip]; xa = 0.5 * (x[io] + x[ip]); ya = 0.5 * (y[io] + y[ip])
        ds = sqrt(dx * dx + dy * dy); sint += ds
        if itype == 1
            da = ya * dx
            aint += da; xint += xa * da; yint += ya * da / 2; xxint += xa * xa * da; xyint += xa * ya * da / 2; yyint += ya * ya * da / 3
        else
            da = ds
            aint += da; xint += xa * da; yint += ya * da; xxint += xa * xa * da; xyint += xa * ya * da; yyint += ya * ya * da
        end
    end
    hp = T(pi) / 2
    iszero(_primal(aint)) && return (area = aint, xcen = zero(T), ycen = zero(T), ei11 = zero(T), ei22 = zero(T), apx1 = zero(T), apx2 = hp)
    xcen = xint / aint; ycen = yint / aint
    eixx = yyint - ycen * ycen * aint; eixy = xyint - xcen * ycen * aint; eiyy = xxint - xcen * xcen * aint
    eisq = 0.25 * (eixx - eiyy)^2 + eixy^2
    sgn = _primal(eiyy - eixx) >= 0 ? 1 : -1
    ei11 = 0.5 * (eixx + eiyy) - sgn * sqrt(eisq); ei22 = 0.5 * (eixx + eiyy) + sgn * sqrt(eisq)
    if iszero(_primal(ei11)) || iszero(_primal(ei22)) || _primal(eisq / (ei11 * ei22)) < (0.001 * _primal(sint))^4
        apx1 = zero(T); apx2 = hp
    else
        s1 = eixx - ei11; s2 = eixx - ei22
        if abs(_primal(s1)) > abs(_primal(s2))
            apx1 = atan(s1, eixy); apx2 = apx1 + hp
        else
            apx2 = atan(s2, eixy); apx1 = apx2 - hp
        end
        _primal(apx1) < -pi / 2 && (apx1 += pi); _primal(apx1) > pi / 2 && (apx1 -= pi)
        _primal(apx2) < -pi / 2 && (apx2 += pi); _primal(apx2) > pi / 2 && (apx2 -= pi)
    end
    return (area = aint, xcen = xcen, ycen = ycen, ei11 = ei11, ei22 = ei22, apx1 = apx1, apx2 = apx2)
end

"Largest thickness and camber over the outline's points, normal to the chord line (XFOIL's TCCALC)."
function _tccalc(x, xp, y, yp, s; tol::Real = _GEOM_TOL)
    sle = _lefind(x, xp, y, yp, s)
    xle, yle, _, _, _, dxc, dyc = _chord_frame(x, xp, y, yp, s, sle)
    T = typeof(xle + dxc)
    thick = zero(T); xthick = zero(T); cambr = zero(T); xcambr = zero(T)
    for i in eachindex(x)
        ybar = (y[i] - yle) * dxc - (x[i] - xle) * dyc
        sopp = _sopps(s[i], x, xp, y, yp, s, sle; tol = tol)
        xopp = _seval(sopp, x, xp, s); yopp = _seval(sopp, y, yp, s)
        ybarop = (yopp - yle) * dxc - (xopp - xle) * dyc
        yc = 0.5 * (ybar + ybarop); yt = abs(ybar - ybarop)
        if abs(_primal(yc)) > abs(_primal(cambr))
            cambr = yc; xcambr = xopp + zero(T)
        end
        if abs(_primal(yt)) > abs(_primal(thick))
            thick = yt; xthick = xopp + zero(T)
        end
    end
    return thick, xthick, cambr, xcambr
end

"atan2 continued from a nearby angle (XFOIL's ATANC)."
function _atanc(y, x, thold)
    dthet = atan(y, x) - thold
    return thold + dthet - 2pi * trunc((_primal(dthet) + copysign(pi, _primal(dthet))) / (2pi))
end

"""
    geometry_parameters(af; tol = 1e-12)

The numbers of XFOIL's geometry panel (GEOPAR): leading-edge point and arc length, chord, area, leading-edge radius, trailing-edge
angle (radians), the largest thickness and camber over the outline's points measured normal to the chord line (the two lines
XFOIL prints after every change of the buffer airfoil), and the principal inertias and axis angles of the solid section and of
a skin of unit thickness. `(sle, xle, yle, xte, yte, chord, area, le_radius, te_angle, thickness, xthickness, camber, xcamber,
solid, skin)`; `solid` and `skin` are `(area, xcen, ycen, ei11, ei22, apx1, apx2)`.
"""
function geometry_parameters(af::Airfoil; tol::Real = _GEOM_TOL)
    x, y, s, xp, yp = _geom_spline(af); n = length(x)
    sle = _lefind(x, xp, y, yp, s)
    xle, yle, xte, yte, chord, _, _ = _chord_frame(x, xp, y, yp, s, sle)
    curvle = _curv(sle, x, xp, y, yp, s)
    radle = abs(_primal(curvle)) > 0.001 * _primal(s[n] - s[1]) ? 1 / curvle : zero(curvle)
    ang1 = atan(-yp[1], -xp[1]); angte = _atanc(yp[n], xp[n], ang1) - ang1
    solid = _aecalc(x, y, 1); skin = _aecalc(x, y, 2)
    thick, xthick, cambr, xcambr = _tccalc(x, xp, y, yp, s; tol = tol)
    return (sle = sle, xle = xle, yle = yle, xte = xte, yte = yte, chord = chord, area = solid.area, le_radius = radle,
            te_angle = angte, thickness = thick, xthickness = xthick, camber = cambr, xcamber = xcambr, solid = solid, skin = skin)
end

_same_points(af::Airfoil, x, y) = Airfoil(af.name, x, y)

"""
    scale_thickness_camber(af; tfac = 1, cfac = 1, tol = 1e-12)

The section with its thickness multiplied by `tfac` and its camber by `cfac`, both measured normal to the chord line (XFOIL's
TFAC; THKCAM). Each point moves with the point opposite it.
"""
function scale_thickness_camber(af::Airfoil; tfac::Real = 1, cfac::Real = 1, tol::Real = _GEOM_TOL)
    x, y, s, xp, yp = _geom_spline(af)
    sle = _lefind(x, xp, y, yp, s)
    _, _, _, _, _, dxc, dyc = _chord_frame(x, xp, y, yp, s, sle)
    T = typeof(dxc * tfac * cfac)
    xn = Vector{T}(undef, length(x)); yn = similar(xn)
    for i in eachindex(x)
        sopp = _sopps(s[i], x, xp, y, yp, s, sle; tol = tol)
        xo = _seval(sopp, x, xp, s); yo = _seval(sopp, y, yp, s)
        xcavg = 0.5 * (x[i] + xo) * dxc + 0.5 * (y[i] + yo) * dyc
        ycavg = cfac * (0.5 * (y[i] + yo) * dxc - 0.5 * (x[i] + xo) * dyc)
        xcdel = 0.5 * (x[i] - xo) * dxc + 0.5 * (y[i] - yo) * dyc
        ycdel = tfac * (0.5 * (y[i] - yo) * dxc - 0.5 * (x[i] - xo) * dyc)
        xn[i] = (xcavg + xcdel) * dxc - (ycavg + ycdel) * dyc
        yn[i] = (ycavg + ycdel) * dxc + (xcavg + xcdel) * dyc
    end
    return _same_points(af, xn, yn)
end

"""
    set_thickness_camber(af; thickness = nothing, camber = nothing, tol = 1e-12)

The section scaled to a given largest thickness and/or largest camber (XFOIL's TSET): the factors are the ratios to the values
of `thickness_camber(af)`, applied by `scale_thickness_camber`. A section without camber keeps none.
"""
function set_thickness_camber(af::Airfoil; thickness = nothing, camber = nothing, tol::Real = _GEOM_TOL)
    tc = thickness_camber(af; tol = tol)
    cfac = (isnothing(camber) || iszero(_primal(tc.camber))) ? one(tc.camber) : camber / tc.camber
    tfac = (isnothing(thickness) || iszero(_primal(tc.thickness))) ? one(tc.thickness) : thickness / tc.thickness
    (abs(_primal(tfac)) > 100 || abs(_primal(cfac)) > 100) &&
        throw(ArgumentError("implied factors $(_primal(tfac)) (thickness) and $(_primal(cfac)) (camber) are above 100 (XFOIL asks before applying such factors): a section with almost no camber or thickness cannot be scaled to a given one"))
    return scale_thickness_camber(af; tfac = tfac, cfac = cfac, tol = tol)
end

"Slopes by averaging the neighbouring segments' (XFOIL's SPLINA)."
function _splina(x, s)
    n = length(x); xs = similar(x, typeof(x[1] / s[1])); lend = true; xs1 = zero(eltype(xs))
    for i in 1:(n - 1)
        ds = s[i + 1] - s[i]
        if iszero(_primal(ds))
            xs[i] = xs1; lend = true; xs2 = xs1
        else
            xs2 = (x[i + 1] - x[i]) / ds
            xs[i] = lend ? xs2 : 0.5 * (xs1 + xs2); lend = false
        end
        xs1 = xs2
    end
    xs[n] = xs1
    return xs
end

"""
    set_highpoints(af; xthickness = nothing, xcamber = nothing, tol = 1e-12)

The section with the position of its largest thickness and/or largest camber moved to the given x (XFOIL's HIGH): the thickness
and camber distributions slide along x by a smooth map of the interval onto itself that takes the old position to the new one;
the points keep their x. For a section whose chord line is along x (XFOIL warns beyond one degree).
"""
function set_highpoints(af::Airfoil; xthickness = nothing, xcamber = nothing, tol::Real = _GEOM_TOL)
    x, y, s, xp, yp = _geom_spline(af)
    xcm, ycm, xtk, ytk, sl, _, yl = _getcam(x, xp, y, yp, s; tol = tol)
    cx, _ = _getmax(xcm, ycm); tx, _ = _getmax(xtk, ytk)
    function remap(xs, xold, xnew)
        (isnothing(xnew) || _primal(xnew) <= 0) && return xs
        xfn = [xs[1], xold + zero(xs[1]), xs[end]]; yfn = [xs[1], xnew + zero(xs[1]), xs[end]]
        yfnp = _splina(yfn, xfn)
        return [_seval(v, yfn, yfnp, xfn) for v in xs]
    end
    xtk = remap(xtk, tx, xthickness); xcm = remap(xcm, cx, xcamber)
    ytkp = _segspl(ytk, xtk); ycmp = _segspl(ycm, xcm)
    T = typeof(ytk[1] + ycm[1] + xtk[1] + xcm[1])
    yn = Vector{T}(undef, length(x))
    for i in eachindex(x)
        ycc = _seval(x[i], ycm, ycmp, xcm); ytt = _seval(x[i], ytk, ytkp, xtk)
        yn[i] = (_primal(s[i]) <= _primal(sl) ? ycc + ytt : ycc - ytt) + yl
    end
    return _same_points(af, x .+ zero(T), yn)
end

"""
    scale_le_radius(af, rfac; blend = 1.0, tol = 1e-12)

The section with its leading-edge radius multiplied by about `rfac` (XFOIL's LERA; LERSCL): the thickness is multiplied by
1 - (1 - sqrt(rfac)) exp(-(x/c)/`blend`), so the change dies out over the distance `blend` (in chords) from the leading edge.
"""
function scale_le_radius(af::Airfoil, rfac::Real; blend::Real = 1.0, tol::Real = _GEOM_TOL)
    x, y, s, xp, yp = _geom_spline(af)
    doc = max(blend, 0.001)
    sle = _lefind(x, xp, y, yp, s)
    xle, yle, _, _, chord, dxc, dyc = _chord_frame(x, xp, y, yp, s, sle)
    srfac = sqrt(abs(rfac))
    T = typeof(dxc * srfac)
    xn = Vector{T}(undef, length(x)); yn = similar(xn)
    for i in eachindex(x)
        xbar = (x[i] - xle) * dxc + (y[i] - yle) * dyc; ybar = (y[i] - yle) * dxc - (x[i] - xle) * dyc
        sopp = _sopps(s[i], x, xp, y, yp, s, sle; tol = tol)
        xo = _seval(sopp, x, xp, s); yo = _seval(sopp, y, yp, s)
        ybarop = (yo - yle) * dxc - (xo - xle) * dyc
        arg = xbar / chord / doc
        _primal(arg) > 15 && (arg = 15 + zero(arg))
        tfac = 1 - (1 - srfac) * exp(-arg)
        ybarct = 0.5 * (ybar + ybarop) + tfac * 0.5 * (ybar - ybarop)
        xn[i] = xle + xbar * dxc - ybarct * dyc; yn[i] = yle + ybarct * dxc + xbar * dyc
    end
    return _same_points(af, xn, yn)
end

"""
    le_radius(af)

Radius of the sharpest point of the middle half of the outline (the "New LE radius" XFOIL prints after LERA): one over the
largest curvature among the points from N/4 to 3N/4.
"""
function le_radius(af::Airfoil)
    x, y, s, xp, yp = _geom_spline(af); n = length(x)
    return 1 / maximum(abs(_curv(s[i], x, xp, y, yp, s)) for i in (n ÷ 4):((3n) ÷ 4))
end

"""
    set_te_gap(af, gap; blend = 1.0)

The section with its trailing-edge gap (the distance between its first and last points) set to `gap` (XFOIL's TGAP). The two
surfaces move apart along the direction of the gap by an amount growing with x/c and dying out forward over the distance
`blend` (in chords, 0 to 1; 1 = a change linear in x/c over the whole chord, 0 = only the two end points move).

A sharp trailing edge has no gap direction; XFOIL then uses half the difference of the two surfaces' unit tangents turned by a
right angle, a vector of length cos(half the trailing-edge angle), so the edge opens to `gap` times that (0.978 `gap` for an
edge of 24 degrees). Kept, for equality with XFOIL.
"""
function set_te_gap(af::Airfoil, gap::Real; blend::Real = 1.0)
    x, y, s, xp, yp = _geom_spline(af); n = length(x)
    sle = _lefind(x, xp, y, yp, s)
    xle, yle, xte, yte, _, _, _ = _chord_frame(x, xp, y, yp, s, sle)
    chsq = (xte - xle)^2 + (yte - yle)^2
    dxn = x[1] - x[n]; dyn = y[1] - y[n]; gap0 = sqrt(dxn^2 + dyn^2)
    if _primal(gap0) > 1.0e-12 * sqrt(_primal(chsq))             # XFOIL: > 0; a rounding residue has no direction
        dxu = dxn / gap0; dyu = dyn / gap0
    else
        dxu = -0.5 * (yp[n] - yp[1]); dyu = 0.5 * (xp[n] - xp[1]); gap0 = zero(dxu)
    end
    doc = min(max(blend, 0.0), 1.0)
    dgap = gap - gap0
    T = typeof(dgap * dxu)
    xn = Vector{T}(undef, n); yn = similar(xn)
    for i in 1:n
        xoc = ((x[i] - xle) * (xte - xle) + (y[i] - yle) * (yte - yle)) / chsq
        if iszero(doc)
            tfac = (i == 1 || i == n) ? one(T) : zero(T)
        else
            arg = (1 - xoc) * (1 / doc - 1)
            _primal(arg) > 15 && (arg = 15 + zero(arg))
            tfac = exp(-arg) + zero(T)
        end
        sg = _primal(s[i]) <= _primal(sle) ? 1 : -1
        xn[i] = x[i] + sg * 0.5 * dgap * xoc * tfac * dxu; yn[i] = y[i] + sg * 0.5 * dgap * xoc * tfac * dyu
    end
    return _same_points(af, xn, yn)
end

"""
    normalize_airfoil(af)

The section scaled and moved so that its leading-edge point is the origin and its trailing-edge midpoint is at x = 1 (XFOIL's
UNIT; NORM). The scale is the chord's extent along x; the section is not turned (see `derotate_airfoil`).
"""
function normalize_airfoil(af::Airfoil)
    x, y, s, xp, yp = _geom_spline(af); n = length(x)
    sle = _lefind(x, xp, y, yp, s)
    xmax = 0.5 * (x[1] + x[n]); xmin = _seval(sle, x, xp, s); ymin = _seval(sle, y, yp, s)
    fudge = 1 / (xmax - xmin)
    return _same_points(af, (x .- xmin) .* fudge, (y .- ymin) .* fudge)
end

"""
    rotate_airfoil(af, degrees)

The section turned about the origin by `degrees`, positive nose up (XFOIL's ADEG: x' = x cos a + y sin a, y' = y cos a - x sin a).
"""
function rotate_airfoil(af::Airfoil, degrees::Real)
    x, y = _xfoil_buffer_nodes(af); a = degrees * (pi / 180); sa = sin(a); ca = cos(a)
    return _same_points(af, ca .* x .+ sa .* y, ca .* y .- sa .* x)
end

"""
    derotate_airfoil(af)

The section turned about the origin so that its chord line (leading-edge point to trailing-edge midpoint) is along x (XFOIL's
DERO). Returns the airfoil; `chord_angle(af)` gives the angle removed, in degrees.
"""
function derotate_airfoil(af::Airfoil)
    return rotate_airfoil(af, chord_angle(af))
end

"Angle of the chord line above the x axis, in degrees (what DERO removes)."
function chord_angle(af::Airfoil)
    x, y, s, xp, yp = _geom_spline(af)
    sle = _lefind(x, xp, y, yp, s)
    xle, yle, xte, yte, _, _, _ = _chord_frame(x, xp, y, yp, s, sle)
    return atan(yte - yle, xte - xle) * (180 / pi)
end

"The section moved by (`dx`, `dy`) (XFOIL's TRAN)."
function translate_airfoil(af::Airfoil, dx::Real, dy::Real)
    x, y = _xfoil_buffer_nodes(af)
    return _same_points(af, x .+ dx, y .+ dy)
end

"""
    scale_airfoil(af, factor; yfactor = factor, origin = (0, 0))

The section scaled by `factor` along x and `yfactor` along y about `origin` (XFOIL's SCAL, and its scaling about a point):
`origin` is a point, `:le` (the leading-edge point) or `:te` (the trailing-edge midpoint). Factors of opposite sign mirror the
section; the order of the points is then reversed, as in XFOIL, to keep the outline counter-clockwise.
"""
function scale_airfoil(af::Airfoil, factor::Real; yfactor::Real = factor, origin = (0.0, 0.0))
    x, y = _xfoil_buffer_nodes(af)
    if origin isa Symbol
        origin in (:le, :te) || throw(ArgumentError("origin = a point, :le or :te"))
        s, xp, yp = _geom_spline(x, y)
        xle, yle, xte, yte, _, _, _ = _chord_frame(x, xp, y, yp, s, _lefind(x, xp, y, yp, s))
        xo, yo = origin === :le ? (xle, yle) : (xte, yte)
    else
        xo, yo = origin
    end
    xn = factor .* (x .- xo) .+ xo; yn = yfactor .* (y .- yo) .+ yo
    if _primal(factor) * _primal(yfactor) < 0
        reverse!(xn); reverse!(yn)
    end
    return _same_points(af, xn, yn)
end

"""
    corner_angles(af)

The turning angle of the outline at each interior point, in degrees (XFOIL's CANG), and the largest: `(angles, imax, amax)`;
`angles[i]` belongs to point i (the two end points have none and hold 0).
"""
function corner_angles(af::Airfoil)
    x, y = _xfoil_buffer_nodes(af); n = length(x)
    ang = zeros(typeof(x[1] * y[1] + 0.0), n); imax = 1; amax = zero(eltype(ang))
    for i in 2:(n - 1)
        dx1 = x[i] - x[i - 1]; dy1 = y[i] - y[i - 1]; dx2 = x[i] - x[i + 1]; dy2 = y[i] - y[i + 1]
        if iszero(_primal(dx1)) && iszero(_primal(dy1)) && i > 2
            dx1 = x[i] - x[i - 2]; dy1 = y[i] - y[i - 2]
        end
        if iszero(_primal(dx2)) && iszero(_primal(dy2)) && i < n - 1
            dx2 = x[i] - x[i + 2]; dy2 = y[i] - y[i + 2]
        end
        crossp = (dx2 * dy1 - dy2 * dx1) / sqrt((dx1^2 + dy1^2) * (dx2^2 + dy2^2))
        ang[i] = asin(crossp) * (180.0 / 3.1415926)                  # XFOIL's constant
        if abs(_primal(ang[i])) > abs(_primal(amax))
            amax = ang[i]; imax = i
        end
    end
    return (angles = ang, imax = imax, amax = amax)
end

"""
    bending_properties(af)

Area, perimeter, centroids and bending inertias of the solid section and of a thin skin, and the torsion constants (XFOIL's
BEND; IJSECT), about axes along x and y through the centroid: `(area, slen, xmin, xmax, ymin, ymax, xc, yc, ixx, iyy, j, xct,
yct, ixxt, iyyt, jt)`; the skin values are per unit skin thickness.
"""
function bending_properties(af::Airfoil)
    x, y = _xfoil_buffer_nodes(af); n = length(x); T = typeof(x[1] * y[1])
    xmin = x[1]; xmax = x[1]; ymin = y[1]; ymax = y[1]
    x_dy = zero(T); xx_dy = zero(T); xxx_dy = zero(T); x_ds = zero(T); xx_ds = zero(T)
    y_dx = zero(T); yy_dx = zero(T); yyy_dx = zero(T); y_ds = zero(T); yy_ds = zero(T); c_ds = zero(T)
    for i in 1:n
        im = i == 1 ? n : i - 1
        dx = x[i] - x[im]; dy = y[i] - y[im]; ds = sqrt(dx * dx + dy * dy)
        xavg = 0.5 * (x[i] + x[im]); yavg = 0.5 * (y[i] + y[im])
        x_dy += dy * xavg; xx_dy += dy * xavg^2; xxx_dy += dy * xavg^3; x_ds += ds * xavg; xx_ds += ds * xavg^2
        y_dx += dx * yavg; yy_dx += dx * yavg^2; yyy_dx += dx * yavg^3; y_ds += ds * yavg; yy_ds += ds * yavg^2; c_ds += ds
        _primal(x[i]) < _primal(xmin) && (xmin = x[i]); _primal(x[i]) > _primal(xmax) && (xmax = x[i])
        _primal(y[i]) < _primal(ymin) && (ymin = y[i]); _primal(y[i]) > _primal(ymax) && (ymax = y[i])
    end
    area = -y_dx; slen = c_ds
    iszero(_primal(area)) && throw(ArgumentError("the outline encloses no area"))
    xc = xx_dy / (2 * x_dy); xct = x_ds / c_ds
    iyy = xxx_dy / 3 - xx_dy * xc + x_dy * xc^2; iyyt = xx_ds - x_ds * xct * 2 + c_ds * xct^2
    yc = yy_dx / (2 * y_dx); yct = y_ds / c_ds
    ixx = -yyy_dx / 3 + yy_dx * yc - y_dx * yc^2; ixxt = yy_ds - y_ds * yct * 2 + c_ds * yct^2
    imid = n                                                         # XFOIL: the first point whose successor is not to its left
    for i in 1:(n - 1)
        if _primal(x[i + 1]) >= _primal(x[i])
            imid = i; break
        end
    end
    aj = zero(T)
    for i in 2:imid
        xavg = 0.5 * (x[i] + x[i - 1]); yavg = 0.5 * (y[i] + y[i - 1]); dx = x[i - 1] - x[i]
        yopp = y[imid] + zero(T)
        if _primal(xavg) > _primal(x[n])
            yopp = y[n] + zero(T)
        elseif _primal(xavg) > _primal(x[imid])
            for j in n:-1:(imid + 1)
                if _primal(xavg) > _primal(x[j - 1]) && _primal(xavg) <= _primal(x[j])
                    yopp = y[j - 1] + (y[j] - y[j - 1]) * (xavg - x[j - 1]) / (x[j] - x[j - 1]); break
                end
            end
        end
        aj += abs(yavg - yopp)^3 * dx / 3
    end
    return (area = area, slen = slen, xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax, xc = xc, yc = yc, ixx = ixx, iyy = iyy,
            j = aj, xct = xct, yct = yct, ixxt = ixxt, iyyt = iyyt, jt = 4 * area^2 / slen)
end

"""
    interpolate_airfoils(af0, af1, frac; name = "")

The section between two sections (XFOIL's INTE; INTER): each point of `af0` is paired with the point of `af1` at the same
fraction of the arc length from the leading-edge point to the trailing edge on its surface, and the result is the weighted mean
(1 - `frac`) `af0` + `frac` `af1` of each pair. It has the points of `af0`. `frac` outside 0 to 1 extrapolates.
"""
function interpolate_airfoils(af0::Airfoil, af1::Airfoil, frac::Real; name::AbstractString = "")
    x0, y0, s0, xp0, yp0 = _geom_spline(af0); x1, y1, s1, xp1, yp1 = _geom_spline(af1)
    n0 = length(x0); n1 = length(x1)
    sle0 = _lefind(x0, xp0, y0, yp0, s0); sle1 = _lefind(x1, xp1, y1, yp1, s1)
    f0 = 1 - frac; f1 = frac
    tops0 = s0[1] - sle0; tops1 = s1[1] - sle1; bots0 = s0[n0] - sle0; bots1 = s1[n1] - sle1
    T = typeof(f1 * (sle0 + sle1))
    xn = Vector{T}(undef, n0); yn = similar(xn)
    for i in 1:n0
        top = _primal(s0[i]) < _primal(sle0)
        sn = (s0[i] - sle0) / (top ? tops0 : bots0)
        st1 = sle1 + (top ? tops1 : bots1) * sn
        xn[i] = f0 * _seval(s0[i], x0, xp0, s0) + f1 * _seval(st1, x1, xp1, s1)
        yn[i] = f0 * _seval(s0[i], y0, yp0, s0) + f1 * _seval(st1, y1, yp1, s1)
    end
    return Airfoil(isempty(name) ? "$(af0.name) to $(af1.name), $(_primal(frac))" : String(name), xn, yn)
end
