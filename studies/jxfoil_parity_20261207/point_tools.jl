# Point commands of XFOIL on a section's own points (7 Dec 2026, stage 5c of the XFOIL parity work): corner refinement (GDES
# CADD, routine AREFINE), halving the number of points (HALF), the linearly varying y scale (GDES LINS), the removal of splinter
# segments (SCHECK, which XFOIL runs after its FLAP command), and the index forms of the cursor commands ADDP, MOVP and DELP.
# Every function returns a new Airfoil; none changes an existing function. XFOIL's CORN (a doubled point as a sharp corner) has
# no counterpart: this package drops repeated points when it reads an outline (`_xfoil_buffer_nodes`).

"""
    refine_corners(af; atol = nothing, spline = :uniform, xlimits = nothing) -> (airfoil, added)

Adds a point a third of a segment before and after every point where the outline turns by more than `atol` degrees (XFOIL's
CADD; routine AREFINE), for coarse coordinate files whose points are too few for a clean spline. `atol = nothing` is XFOIL's
default, half the largest corner angle (`corner_angles`). The new points lie on a spline through the points of `af`, whose
parameter is the point count (`spline = :uniform`, XFOIL's default) or the arc length (`:arclength`). Only new points with x
inside `xlimits = (x1, x2)` are added (default: everywhere). Returns the new section and the number of points added.
"""
function refine_corners(af::Airfoil; atol = nothing, spline::Symbol = :uniform, xlimits = nothing)
    spline in (:uniform, :arclength) || throw(ArgumentError("spline must be :uniform or :arclength"))
    x, y = _xfoil_buffer_nodes(af); n = length(x)
    n >= 3 || throw(ArgumentError("need at least 3 points"))
    tol = atol === nothing ? 0.5 * _primal(corner_angles(af).amax) : float(atol)
    tolr = tol * 3.14159 / 180.0                                       # XFOIL's constant
    x1, x2 = xlimits === nothing ? (-Inf, Inf) : (float(xlimits[1]), float(xlimits[2]))
    s = spline == :uniform ? collect(range(0.0, n - 1.0; length = n)) : _scalc(x, y)
    xs = _segspl(x, s); ys = _segspl(y, s)
    xn = eltype(x)[x[1]]; yn = eltype(y)[y[1]]
    for i in 2:(n - 1)
        dxm = x[i] - x[i - 1]; dym = y[i] - y[i - 1]; dxp = x[i + 1] - x[i]; dyp = y[i + 1] - y[i]
        crsp = _primal(dxm * dyp - dym * dxp); dotp = _primal(dxm * dxp + dym * dyp)
        aseg = (crsp == 0 && dotp == 0) ? 0.0 : atan(crsp, dotp)
        lref = abs(aseg) > tolr
        if lref
            sm = s[i] - 0.3333 * (s[i] - s[i - 1]); xk = _seval(sm, x, xs, s); yk = _seval(sm, y, ys, s)
            if x1 <= _primal(xk) <= x2
                push!(xn, xk); push!(yn, yk)
            end
        end
        push!(xn, x[i]); push!(yn, y[i])
        if lref
            sm = s[i] + 0.3333 * (s[i + 1] - s[i]); xk = _seval(sm, x, xs, s); yk = _seval(sm, y, ys, s)
            if x1 <= _primal(xk) <= x2
                push!(xn, xk); push!(yn, yk)
            end
        end
    end
    push!(xn, x[n]); push!(yn, y[n])
    return (airfoil = Airfoil(af.name, xn, yn), added = length(xn) - n)
end

"""
    halve_points(af) -> Airfoil

Every second point of the section, the two end points always kept (XFOIL's HALF): points 1, 3, 5, ... and the last.
"""
function halve_points(af::Airfoil)
    x, y = _xfoil_buffer_nodes(af); n = length(x)
    n >= 3 || throw(ArgumentError("need at least 3 points"))
    keep = collect(1:2:(n - 1)); push!(keep, n)
    return Airfoil(af.name, x[keep], y[keep])
end

"""
    scale_y_linear(af, xoc1, yfac1, xoc2, yfac2) -> Airfoil

Multiplies every y by a factor that varies linearly with x/c, `yfac1` at `xoc1` and `yfac2` at `xoc2` (XFOIL's LINS). x/c runs
from the leading edge (the outline's point farthest from the trailing edge) to the middle of the trailing edge, along x. The
factor multiplies y itself, not the distance from the chord line: put the section on its chord line first (`derotate_airfoil`,
`translate_airfoil`) for a pure thickness taper.
"""
function scale_y_linear(af::Airfoil, xoc1::Real, yfac1::Real, xoc2::Real, yfac2::Real)
    abs(_primal(xoc1) - _primal(xoc2)) >= 1.0e-5 || throw(ArgumentError("the two x/c locations must differ"))
    x, y, s, xp, yp = _geom_spline(af)
    sle = _lefind(x, xp, y, yp, s); xle = _seval(sle, x, xp, s); xte = 0.5 * (x[1] + x[end])
    yn = map(eachindex(x)) do i
        xoc = (x[i] - xle) / (xte - xle)
        y[i] * ((xoc2 - xoc) / (xoc2 - xoc1) * yfac1 + (xoc - xoc1) / (xoc2 - xoc1) * yfac2)
    end
    return _same_points(af, x, yn)
end

"""
    remove_short_segments(af; stol = 0.05) -> (airfoil, removed)

Replaces by their midpoint the two ends of every segment shorter than `stol` times one of its two neighbours (XFOIL's SCHECK,
which it runs with 0.2 after deflecting a flap, against splinter panels at the hinge). `stol` at most 0.3. The first and the
last segment are never removed. Returns the new section and the number of points removed.
"""
function remove_short_segments(af::Airfoil; stol::Real = 0.05)
    0 <= stol <= 0.3 || throw(ArgumentError("stol must lie between 0 and 0.3"))
    x, y = _xfoil_buffer_nodes(af); x = copy(x); y = copy(y); n0 = length(x)
    changed = true
    while changed
        changed = false; n = length(x)
        for i in 2:(n - 2)
            dsm = hypot(_primal(x[i] - x[i - 1]), _primal(y[i] - y[i - 1]))
            dsp = hypot(_primal(x[i + 1] - x[i]), _primal(y[i + 1] - y[i]))
            dsq = hypot(_primal(x[i + 2] - x[i + 1]), _primal(y[i + 2] - y[i + 1]))
            dsp == 0 && continue
            if dsp < stol * dsm || dsp < stol * dsq
                x[i] = 0.5 * (x[i] + x[i + 1]); y[i] = 0.5 * (y[i] + y[i + 1])
                deleteat!(x, i + 1); deleteat!(y, i + 1)
                changed = true
                break
            end
        end
    end
    return (airfoil = Airfoil(af.name, x, y), removed = n0 - length(x))
end

"""
    add_point(af, i, x, y) -> Airfoil

A new point (x, y) between points i - 1 and i of the section; it becomes point i (XFOIL's ADDP, by index instead of by cursor).
"""
function add_point(af::Airfoil, i::Integer, x::Real, y::Real)
    n = length(af.x); 2 <= i <= n || throw(ArgumentError("the new point must lie between two points: 2 <= i <= $(n)"))
    return Airfoil(af.name, vcat(af.x[1:(i - 1)], x, af.x[i:end]), vcat(af.y[1:(i - 1)], y, af.y[i:end]))
end

"""
    move_point(af, i, x, y) -> Airfoil

Point i of the section moved to (x, y) (XFOIL's MOVP, by index).
"""
function move_point(af::Airfoil, i::Integer, x::Real, y::Real)
    1 <= i <= length(af.x) || throw(ArgumentError("no point $(i)"))
    xn = vcat(af.x[1:(i - 1)], x, af.x[(i + 1):end]); yn = vcat(af.y[1:(i - 1)], y, af.y[(i + 1):end])
    return Airfoil(af.name, xn, yn)
end

"""
    delete_point(af, i) -> Airfoil

The section without its point i (XFOIL's DELP, by index).
"""
function delete_point(af::Airfoil, i::Integer)
    n = length(af.x); 1 <= i <= n || throw(ArgumentError("no point $(i)"))
    n > 3 || throw(ArgumentError("a section needs at least 3 points"))
    return Airfoil(af.name, vcat(af.x[1:(i - 1)], af.x[(i + 1):end]), vcat(af.y[1:(i - 1)], af.y[(i + 1):end]))
end
