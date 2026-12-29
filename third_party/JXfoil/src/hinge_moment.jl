# Flap hinge moment (7 Dec 2026): XFOIL's FMOM and FNEW (xoper.f MHINGE, xgdes.f GETXYF). The moment and the force of the surface
# pressure on the part of the section behind the hinge line, about a hinge point, from a finished inviscid or viscous result.
#
# Two sums:
#   rule = :xfoil    XFOIL's own, line by line, so that the numbers equal the executable's FMOM to its printed digits. It is not
#                    the integral over the flap: the panel that holds the hinge line is taken whole on each surface and its part
#                    behind the hinge line a second time, and the two cuts from the surface to the hinge point are loaded with the
#                    pressure of the neighbouring piece of surface (MHINGE's comment calls the second piece "missed in the loop";
#                    its loop does not miss it).
#   rule = :surface  the outer surface behind the hinge line, once: whole panels, the two pieces up to the hinge line with the
#                    pressure interpolated there, and the blunt base. No pressure on the cuts.
# Both are trapezoid sums of the node pressure coefficients, as XFOIL's. Signs as XFOIL's: the moment is positive anticlockwise
# for a flow from the left (the air raising the trailing edge), the opposite of the pitching moment's sign.

"s with x(s) = xi on the spline (x, xs, s), from the guess si (XFOIL's SINVRT, iterated further than its 1e-5)."
function _sinvrt(si, xi, x, xs, s)
    span = _primal(s[end] - s[1])
    for _ in 1:30
        ds = -(_seval(si, x, xs, s) - xi) / _deval(si, x, xs, s)
        si += ds
        abs(_primal(ds)) < 1.0e-13 * span && return si
    end
    throw(ArgumentError("hinge line x = $(_primal(xi)): no point of the surface found there"))
end

"The hinge of `deflect_flap(af, xhinge, delta; arc, yhinge)`: (x, y)."
function flap_hinge(af::Airfoil, xhinge::Real; arc::Symbol = :xfoil, yhinge::Real = 0.5)
    arc in (:xfoil, :inscribed, :tangent) || throw(ArgumentError("arc = :xfoil, :inscribed or :tangent"))
    arc === :tangent && return flap_nose(af, xhinge; yhinge).hinge
    x, y = af.x, af.y; n = length(x); ile = argmin([_primal(v) for v in x])
    xu = x[ile:-1:1]; yu = y[ile:-1:1]; xl = x[ile:n]; yl = y[ile:n]
    arc === :inscribed && return (xhinge, _inscribed_on_line(xu, yu, xl, yl, xhinge)[1])
    yhu = _surface_y_at(xu, yu, xhinge); yhl = _surface_y_at(xl, yl, xhinge)
    return (xhinge, yhl + yhinge * (yhu - yhl))
end

"Karman-Tsien pressure coefficient of the speed ratio q (XFOIL's CPCALC)."
function _kt_cp(q, mach::Real)
    cpinc = 1 - q * q
    iszero(mach) && return cpinc
    beta = sqrt(1 - mach^2); bfac = 0.5 * mach^2 / (1 + beta)
    return cpinc / (beta + bfac * cpinc)
end

"Node speeds of a viscous result: the edge speed of each surface station at its panel node (XFOIL's QVIS)."
function _result_node_speed(result)
    inv = result.inviscid; n = length(inv.xnode); nu = length(result.upper.ue); nl = length(result.lower.ue)
    nu + nl == n || throw(ArgumentError("the result's surface stations ($nu + $nl) are not its $n panel nodes"))
    for k in (1, nu)
        abs(result.upper.xc[k] - _primal(inv.xnode[nu - k + 1])) < 1.0e-6 || throw(ArgumentError("upper stations and panel nodes out of step"))
    end
    for k in (1, nl)
        abs(result.lower.xc[k] - _primal(inv.xnode[nu + k])) < 1.0e-6 || throw(ArgumentError("lower stations and panel nodes out of step"))
    end
    return vcat(reverse(result.upper.ue), result.lower.ue)
end

function _hinge_sums(x, y, s, cp, xof, yof, tops, bots, top, bot, rule::Symbol)
    n = length(x)
    T = promote_type(eltype(x), eltype(y), eltype(cp), typeof(xof), typeof(yof), typeof(tops), typeof(bots))
    hm = zero(T); fx = zero(T); fy = zero(T)
    function add(p, x1, y1, x2, y2)
        dx = x2 - x1; dy = y2 - y1
        hm += p * ((0.5 * (x1 + x2) - xof) * dx + (0.5 * (y1 + y2) - yof) * dy); fx -= p * dy; fy += p * dx
        nothing
    end
    it = findfirst(i -> s[i] > tops, 2:n) + 1                     # panel it-1..it holds the upper hinge-line point
    ib = findlast(i -> s[i - 1] < bots, 2:n) + 1                  # panel ib-1..ib holds the lower one
    for i in 2:n
        if rule === :xfoil
            s[i - 1] >= tops && s[i] <= bots && continue
        else
            (s[i] <= tops || s[i - 1] >= bots) || continue
        end
        add(0.5 * (cp[i] + cp[i - 1]), x[i - 1], y[i - 1], x[i], y[i])
    end
    frac = s[it] != s[it - 1] ? (tops - s[it - 1]) / (s[it] - s[it - 1]) : zero(T)
    topp = cp[it] * frac + cp[it - 1] * (1 - frac); pmid = 0.5 * (topp + cp[it - 1])
    add(pmid, x[it - 1], y[it - 1], top[1], top[2])
    rule === :xfoil && add(pmid, top[1], top[2], xof, yof)
    frac = s[ib] != s[ib - 1] ? (bots - s[ib - 1]) / (s[ib] - s[ib - 1]) : zero(T)
    botp = cp[ib] * frac + cp[ib - 1] * (1 - frac); pmid = 0.5 * (botp + cp[ib])
    add(pmid, bot[1], bot[2], x[ib], y[ib])
    rule === :xfoil && add(pmid, xof, yof, bot[1], bot[2])
    add(0.5 * (cp[1] + cp[n]), x[n], y[n], x[1], y[1])           # the base of a blunt trailing edge
    return hm, fx, fy
end

function _hinge_moment(x, y, cp, xhinge, yh, yt, rule::Symbol)
    rule in (:xfoil, :surface) || throw(ArgumentError("rule = :xfoil or :surface"))
    n = length(x); n == length(y) == length(cp) || throw(ArgumentError("node arrays of different lengths"))
    xmin = minimum(_primal, x)
    xmin < _primal(xhinge) < min(_primal(x[1]), _primal(x[n])) || throw(ArgumentError("hinge line x = $(_primal(xhinge)) outside the section"))
    s = _scalc(x, y); xs = _segspl(x, s); ys = _segspl(y, s)
    tops = _sinvrt(s[1] + (x[1] - xhinge), xhinge, x, xs, s)     # GETXYF's first guesses
    bots = _sinvrt(s[n] - (x[n] - xhinge), xhinge, x, xs, s)
    top = (_seval(tops, x, xs, s), _seval(tops, y, ys, s)); bot = (_seval(bots, x, xs, s), _seval(bots, y, ys, s))
    yof = isnothing(yh) ? top[2] * yt + bot[2] * (1 - yt) : yh
    hm, fx, fy = _hinge_sums(x, y, s, cp, xhinge, yof, tops, bots, top, bot, rule)
    return (moment = hm, fx = fx, fy = fy, x = xhinge, y = yof, top = top, bottom = bot)
end

"""
    hinge_moment(result, xhinge; y = nothing, yt = 0.5, rule = :xfoil, mach = 0.0)

Moment and force of the surface pressure on the part of the section behind the hinge line x = `xhinge`, about the hinge point
(XFOIL's FMOM after FNEW). `result` is an inviscid result (`solve_inviscid_case`) or a viscous one
(`solve_coupled_case_viscal` and the functions built on it); the section is the one that was solved, a deflected flap included.
The hinge point: `y` if given, otherwise the fraction `yt` of the way from the lower surface (0) to the upper (1) on the hinge
line. Returns `(moment, fx, fy, x, y, top, bottom)`: the moment per unit span in units of q c^2, the force in units of q c
(section axes), the hinge point and the two surface points on the hinge line.

The moment is positive anticlockwise with the flow from the left (the air raising the trailing edge), as in XFOIL: the opposite
of the pitching moment's sign.

`rule = :xfoil` is XFOIL's own sum and equals its FMOM; `rule = :surface` is the integral over the outer surface behind the
hinge line (see the header of hinge_moment.jl for what XFOIL's sum adds to it).

A viscous result does not carry its Mach number: pass the `mach` it was solved with (an inviscid result needs none; a wrong
value is refused).
"""
function hinge_moment(result::CaseResult, xhinge::Real; y = nothing, yt::Real = 0.5, rule::Symbol = :xfoil, mach = nothing)
    return _hinge_moment(result.xnode, result.ynode, result.cp, xhinge, y, yt, rule)
end

function hinge_moment(result::Union{CoupledCaseResult,ViscousCaseResult}, xhinge::Real; y = nothing, yt::Real = 0.5,
                      rule::Symbol = :xfoil, mach::Real = 0.0)
    0 <= mach < 1 || throw(ArgumentError("mach must be in [0, 1)"))
    inv = result.inviscid
    # the result's inviscid pressures tell the Mach number it was solved with
    k = argmax([abs(1 - _primal(q)^2) for q in inv.qnode])
    abs(_primal(inv.cp[k]) - _kt_cp(_primal(inv.qnode[k]), mach)) < 1.0e-4 * max(1.0, abs(_primal(inv.cp[k]))) ||
        throw(ArgumentError("this result was not solved at Mach $mach: pass the Mach number of the solve"))
    cp = [_kt_cp(q, mach) for q in _result_node_speed(result)]
    return _hinge_moment(inv.xnode, inv.ynode, cp, xhinge, y, yt, rule)
end
