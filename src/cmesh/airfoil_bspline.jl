# One airfoil section as an exact curve: a clamped B-spline (a NURBS curve whose weights are all 1) of degree p in the plane, running
# from the lower trailing edge round the nose to the upper trailing edge, in chord units. Included inside CMeshGen after AirfoilPts.
# Geometry only, Julia Base plus the Serialization standard library (no package).
#
# This is the ONE section parametrisation every solver reads (user, 11 Dec 2026: "We need to have exactly the same geometry
# parameterization in all the solvers"; plan memory/project_docs/2026-12-11_ONE_GEOMETRY_PLAN.md in the private tree). Meshers place
# their wall nodes ON this curve (marched_airfoil_mesh(::AirfoilBSpline)), instead of re-splining a list of points.
#
# Files read by read_airfoil_spline:
#   *.json  Airfoil Lab's record (schema "org.ludwig.airfoil-nurbs", apps/airfoil_web/src/geometry/nurbs_airfoil.jl): degree, knots,
#           control_points, optional weights (all 1), name; optionally "design": {"knots": [...], "free": [...]}, the design level of
#           a two-level definition (its knots a sub-multiset of the curve's, so the design form embeds exactly by knot refinement).
#   *.jls   the two-level definition of the private stage-21 tools (spline_define.jl / spline_multilevel.jl ml_definition): a
#           NamedTuple with spline = (p, U, P) and optionally design = (Uc, free).
# write_airfoil_spline_json writes the JSON record; every number is printed at full precision (shortest round-trip form), so a
# write-read round trip is exact.
# Algorithms: Piegl and Tiller, "The NURBS Book" (2nd ed., 1997), A2.1 (span) and A2.3 (basis functions and derivatives).
# Curvature is positive where the outline is convex, as in AirfoilNurbs and the stage-21 tools.
import Serialization

export AirfoilBSpline, read_airfoil_spline, write_airfoil_spline_json

"""A section curve: degree `p`, clamped knots `U` on [0, 1], control points `P` (n x 2, chord units; row 1 the lower trailing edge,
row n the upper), a `name`, the design level (`nothing`, or (Uc, free) of a two-level definition) and the `source` file. Every curve is
checked when it is made (the inner constructor; second review of 11 Dec: the default constructor had skipped every check)."""
struct AirfoilBSpline
    p::Int
    U::Vector{Float64}
    P::Matrix{Float64}
    name::String
    design::Union{Nothing,NamedTuple}
    source::String
    function AirfoilBSpline(p::Integer, U::AbstractVector, P::AbstractMatrix, name::AbstractString, design, source::AbstractString)
        Uf, Pf, des = _airfoil_spline_check(p, U, P, design)
        S = new(Int(p), Uf, Pf, String(name), des, String(source))
        _airfoil_spline_check_curve(S)
        S
    end
end
"Check degree, knots, control points and the design level; return the curve with its knots mapped to [0, 1]."
AirfoilBSpline(p::Integer, U::AbstractVector, P::AbstractMatrix; name::AbstractString="section", design=nothing, source::AbstractString="") =
    AirfoilBSpline(p, U, P, name, design, source)

"Clamped knots on [0, 1] (already mapped): p + 1 equal end knots, no interior knot on an end, none repeated more than p times."
function _airfoil_knot_check(U::Vector{Float64}, p::Int, n::Int, what::String)
    all(==(0.0), U[1:p+1]) && all(==(1.0), U[end-p:end]) ||
        throw(ArgumentError("airfoil spline: the $what must be clamped (the end knots repeated degree + 1 = $(p + 1) times)"))
    # no interior knot on an end of the range (review of 11 Dec: p + 2 equal knots at the start dropped P[1] from the curve and gave NaN
    # at u = 0), and none repeated more than p times (the curve would break there)
    n == p + 1 || (U[p+2] > 0 && U[n] < 1) || throw(ArgumentError("airfoil spline: an interior knot of the $what lies on an end of the knot range (more than degree + 1 equal end knots)"))
    for k in p+2:n
        U[k+p] > U[k] || throw(ArgumentError("airfoil spline: an interior knot of the $what is repeated more than $p times"))
    end
end

function _airfoil_spline_check(p::Integer, U::AbstractVector, P::AbstractMatrix, design)
    n = size(P, 1)
    2 <= p <= 9 || throw(ArgumentError("airfoil spline: the degree must be 2 to 9 (got $p)"))
    size(P, 2) == 2 || throw(ArgumentError("airfoil spline: the control points must be an n x 2 array"))
    p + 1 <= n || throw(ArgumentError("airfoil spline: a degree-$p curve needs at least $(p + 1) control points"))
    length(U) == n + p + 1 || throw(ArgumentError("airfoil spline: $n control points of degree $p need $(n + p + 1) knots (got $(length(U)))"))
    all(isfinite, U) && all(isfinite, P) || throw(ArgumentError("airfoil spline: non-finite knots or control points"))
    Ur = collect(Float64, U)
    all(diff(Ur) .>= 0) && Ur[end] > Ur[1] || throw(ArgumentError("airfoil spline: the knots must not decrease and must span a range"))
    Uf = (Ur .- Ur[1]) ./ (Ur[end] - Ur[1])
    _airfoil_knot_check(Uf, Int(p), n, "knots")
    Pf = collect(Float64, P)
    maximum(Pf[:, 1]) - minimum(Pf[:, 1]) > 0.01 || throw(ArgumentError("airfoil spline: the section's chord is degenerate"))
    des = nothing
    if design !== nothing
        Uc = collect(Float64, design.Uc); length(Uc) >= 2p + 2 || throw(ArgumentError("airfoil spline: the design knots are too few"))
        all(isfinite, Uc) && all(diff(Uc) .>= 0) || throw(ArgumentError("airfoil spline: the design knots must not decrease"))
        # the design knots span the curve's own range (second review of 11 Dec: each set had been mapped to [0, 1] on its own, so design
        # knots on [0, 2] passed against a curve on [0, 1]) and are mapped by the curve's map
        Uc[1] == Ur[1] && Uc[end] == Ur[end] || throw(ArgumentError("airfoil spline: the design knots must span the curve's knot range [$(Ur[1]), $(Ur[end])]"))
        Uc = (Uc .- Ur[1]) ./ (Ur[end] - Ur[1])
        nc = length(Uc) - p - 1
        _airfoil_knot_check(Uc, Int(p), nc, "design knots")
        _is_submultiset(Uc, Uf) || throw(ArgumentError("airfoil spline: the design knots are not a sub-multiset of the curve's knots"))
        free = collect(Int, design.free)
        allunique(free) && all(j -> 2 <= j <= nc - 1, free) ||
            throw(ArgumentError("airfoil spline: the design's free control points must be distinct numbers from 2 to $(nc - 1) (the ends are the trailing edge)"))
        des = (; Uc, free)
    end
    Uf, Pf, des
end

function _airfoil_spline_check_curve(S::AirfoilBSpline)
    # the direction (review of 11 Dec: a reversed sharp curve failed later as a non-positive cell area): lower trailing edge -> nose ->
    # upper trailing edge runs clockwise, so the closed polygon of 2001 samples has a negative signed area
    xs = [bspline_point(S, u) for u in range(0.0, 1.0; length=2001)]
    a2 = sum(xs[k][1] * xs[mod1(k + 1, end)][2] - xs[mod1(k + 1, end)][1] * xs[k][2] for k in eachindex(xs))
    a2 < 0 || throw(ArgumentError("airfoil spline: the curve must run lower trailing edge -> nose -> upper trailing edge (this one runs the other way, or encloses no area)"))
    # the curve must not stop (second review of 11 Dec: p coincident control points with simple knots make |C'(u)| vanish, a corner or a
    # cusp that the knot-multiplicity test cannot see): the speed stays above 1e-8 of the control polygon's length (which bounds the
    # curve's length, the mean speed over u in [0, 1])
    L = sum(hypot(S.P[i+1, 1] - S.P[i, 1], S.P[i+1, 2] - S.P[i, 2]) for i in 1:size(S.P, 1)-1)
    sm, um = bspline_min_speed(S; floor=1e-8 * L)
    sm >= 1e-8 * L || throw(ArgumentError("airfoil spline: the curve stops at u = $um (speed $sm, below 1e-8 of its control polygon's length $L): a corner or a cusp (coincident control points?)"))
    nothing
end

function _is_submultiset(a, b)
    c = copy(b)
    for v in a
        k = findfirst(w -> abs(w - v) <= 1e-14, c); k === nothing && return false; deleteat!(c, k)
    end
    true
end

_ncp(S::AirfoilBSpline) = size(S.P, 1)

"The largest multiplicity of an interior knot (0 when there is none); multiplicity m leaves the curve C^(p-m) there."
function _bspline_max_interior_multiplicity(S::AirfoilBSpline)
    U = S.U; p = S.p; n = _ncp(S); m = 0; k = p + 2
    while k <= n
        j = k; while j < n && U[j+1] == U[k]; j += 1; end
        m = max(m, j - k + 1); k = j + 1
    end
    m
end

"Knot span k (1-based) with U[k] <= u < U[k+1], p+1 <= k <= n; u at the end of the range gives n."
function _bs_span(U, p, n, u)
    u >= U[n+1] && return n
    u <= U[p+1] && return p + 1
    lo = p + 1; hi = n + 1
    while hi - lo > 1
        mid = (lo + hi) >>> 1
        u < U[mid] ? (hi = mid) : (lo = mid)
    end
    lo
end

"Values and derivatives up to order nd of the p + 1 basis functions that do not vanish at u: D[d+1, r+1] = N_{k-p+r}^(d)(u) (A2.3)."
function _bs_basis_ders(U, p, n, u, nd)
    k = _bs_span(U, p, n, u)
    ndu = zeros(p + 1, p + 1); left = zeros(p + 1); right = zeros(p + 1)
    ndu[1, 1] = 1.0
    for j in 1:p
        left[j+1] = u - U[k+1-j]; right[j+1] = U[k+j] - u
        saved = 0.0
        for r in 0:j-1
            ndu[j+1, r+1] = right[r+2] + left[j-r+1]
            temp = ndu[r+1, j] / ndu[j+1, r+1]
            ndu[r+1, j+1] = saved + right[r+2] * temp
            saved = left[j-r+1] * temp
        end
        ndu[j+1, j+1] = saved
    end
    D = zeros(nd + 1, p + 1)
    for j in 0:p; D[1, j+1] = ndu[j+1, p+1]; end
    a = zeros(2, p + 1)
    for r in 0:p
        s1 = 1; s2 = 2; a[1, 1] = 1.0
        for kk in 1:nd
            d = 0.0; rk = r - kk; pk = p - kk
            if r >= kk
                a[s2, 1] = a[s1, 1] / ndu[pk+2, rk+1]
                d = a[s2, 1] * ndu[rk+1, pk+1]
            end
            j1 = rk >= -1 ? 1 : -rk
            j2 = (r - 1 <= pk) ? kk - 1 : p - r
            for j in j1:j2
                a[s2, j+1] = (a[s1, j+1] - a[s1, j]) / ndu[pk+2, rk+j+1]
                d += a[s2, j+1] * ndu[rk+j+1, pk+1]
            end
            if r <= pk
                a[s2, kk+1] = -a[s1, kk] / ndu[pk+2, r+1]
                d += a[s2, kk+1] * ndu[r+1, pk+1]
            end
            D[kk+1, r+1] = d
            s1, s2 = s2, s1
        end
    end
    f = p
    for kk in 1:nd
        D[kk+1, :] .*= f; f *= (p - kk)
    end
    D, k
end

"Point and derivatives up to order nd (nd <= p) at u: row d+1 is the d-th derivative (x, y)."
function bspline_ders(S::AirfoilBSpline, u::Real, nd::Integer)
    D, k = _bs_basis_ders(S.U, S.p, _ncp(S), Float64(u), nd)
    C = zeros(nd + 1, 2)
    for d in 0:nd, r in 0:S.p
        C[d+1, 1] += D[d+1, r+1] * S.P[k-S.p+r, 1]; C[d+1, 2] += D[d+1, r+1] * S.P[k-S.p+r, 2]
    end
    # a clamped curve passes through its end control points: exact there (the basis sum right * (1 / right) can miss 1 by an ulp; a
    # blunt base corner must be the definition's point)
    u <= 0 && (C[1, 1] = S.P[1, 1]; C[1, 2] = S.P[1, 2]); u >= 1 && (C[1, 1] = S.P[end, 1]; C[1, 2] = S.P[end, 2])
    C
end
bspline_point(S::AirfoilBSpline, u::Real) = (C = bspline_ders(S, u, 0); (C[1, 1], C[1, 2]))

"Curvature at u, positive where the outline (lower trailing edge -> nose -> upper trailing edge) is convex."
function bspline_kappa(S::AirfoilBSpline, u::Real)
    C = bspline_ders(S, u, 2); xp, yp, xpp, ypp = C[2, 1], C[2, 2], C[3, 1], C[3, 2]
    v = (xp^2 + yp^2)^1.5
    v > 0 ? -(xp * ypp - yp * xpp) / v : 0.0
end

# 16-point Gauss-Legendre nodes and weights on [-1, 1] (computed once by Newton on the Legendre polynomial, to rounding)
const _GL16 = let n = 16, x = zeros(16), w = zeros(16)
    for i in 1:n
        z = cos(pi * (i - 0.25) / (n + 0.5))
        for _ in 1:100
            p1 = 1.0; p2 = 0.0
            for j in 1:n; p3 = p2; p2 = p1; p1 = ((2j - 1) * z * p2 - (j - 1) * p3) / j; end
            pp = n * (z * p1 - p2) / (z^2 - 1)
            dz = p1 / pp; z -= dz; abs(dz) < 1e-16 && break
        end
        p1 = 1.0; p2 = 0.0
        for j in 1:n; p3 = p2; p2 = p1; p1 = ((2j - 1) * z * p2 - (j - 1) * p3) / j; end
        pp = n * (z * p1 - p2) / (z^2 - 1)
        x[i] = z; w[i] = 2 / ((1 - z^2) * pp^2)
    end
    (x, w)
end
_speed(S, u) = (C = bspline_ders(S, u, 1); hypot(C[2, 1], C[2, 2]))
function _gl16(S, a, b)
    h = (b - a) / 2; m = (a + b) / 2; s = 0.0
    for i in 1:16; s += _GL16[2][i] * _speed(S, m + h * _GL16[1][i]); end
    s * h
end

"""The smallest speed |C'(u)| of the curve and its parameter. Per knot span: a certified lower bound from the hodograph's control points
Q_i = p (P_(i+1) - P_i) / (U_(i+p+1) - U_(i+1)) (C'(u) is a convex combination of the span's p active ones, so C'(u).d >= min_i Q_i.d for
the unit vector d along their sum); where that bound is below `floor`, 65 samples and safeguarded Newton on d|C'|^2/du = 0 from the
smallest give the minimum itself. Returns (s, u); where the bound decided, s is that bound (>= floor), not the minimum."""
function bspline_min_speed(S::AirfoilBSpline; floor::Real=Inf)
    p, U, P = S.p, S.U, S.P; n = _ncp(S)
    best = Inf; ubest = 0.0
    for k in p+1:n
        a, b = U[k], U[k+1]; b > a || continue
        dx = 0.0; dy = 0.0; Q = Tuple{Float64,Float64}[]
        for i in k-p:k-1
            den = U[i+p+1] - U[i+1]; den > 0 || continue
            q = (p * (P[i+1, 1] - P[i, 1]) / den, p * (P[i+1, 2] - P[i, 2]) / den); push!(Q, q); dx += q[1]; dy += q[2]
        end
        h = hypot(dx, dy)
        lb = h > 0 ? minimum(q[1] * dx / h + q[2] * dy / h for q in Q) : -Inf
        if lb >= floor
            lb < best && (best = lb; ubest = (a + b) / 2); continue
        end
        m = 64; us = [a + (b - a) * j / m for j in 0:m]
        sp = [_speed(S, u) for u in us]; j = argmin(sp); smin = sp[j]; umin = us[j]
        lo, hi = us[max(j - 1, 1)], us[min(j + 1, m + 1)]; u = umin; nd = min(3, p)
        for _ in 1:40                                                    # Newton on g = C'.C'' (g' = |C''|^2 + C'.C''') in the bracket
            C = bspline_ders(S, u, nd)
            g = C[2, 1] * C[3, 1] + C[2, 2] * C[3, 2]
            gp = C[3, 1]^2 + C[3, 2]^2 + (nd >= 3 ? C[2, 1] * C[4, 1] + C[2, 2] * C[4, 2] : 0.0)
            gp > 0 || break
            un = clamp(u - g / gp, lo, hi); done = abs(un - u) <= 4eps(max(abs(u), 1e-300)); u = un; done && break
        end
        su = _speed(S, u); su < smin && (smin = su; umin = u)
        smin < best && (best = smin; ubest = umin)
    end
    best, ubest
end

"""Arc-length table of the curve: breakpoints t (every knot span split until 16-point Gauss on a piece agrees with the sum over its
two halves to 1e-15 of the curve's length) and the cumulative arc length s at them; S the total length."""
struct BSplineArcTable
    t::Vector{Float64}
    s::Vector{Float64}
    S::Float64
end
function bspline_arc_table(B::AirfoilBSpline; rtol=1e-15)
    t = [0.0]; s = [0.0]
    ks = unique(B.U[B.p+1:end-B.p])
    Lrough = sum(_gl16(B, ks[i], ks[i+1]) for i in 1:length(ks)-1)
    tol = rtol * Lrough
    function piece!(a, b, whole, depth)
        mid = (a + b) / 2; l1 = _gl16(B, a, mid); l2 = _gl16(B, mid, b)
        if abs(l1 + l2 - whole) <= tol
            push!(t, mid); push!(s, s[end] + l1); push!(t, b); push!(s, s[end] + l2)
        elseif depth >= 30                                            # (second review of 11 Dec: no silent acceptance)
            throw(ArgumentError("airfoil spline: the arc length on [$a, $b] did not converge in 30 halvings"))
        else
            piece!(a, mid, l1, depth + 1); piece!(mid, b, l2, depth + 1)
        end
    end
    for i in 1:length(ks)-1
        piece!(ks[i], ks[i+1], _gl16(B, ks[i], ks[i+1]), 0)
    end
    BSplineArcTable(t, s, s[end])
end
"Arc length from the lower trailing edge to parameter u."
function bspline_arc(B::AirfoilBSpline, T::BSplineArcTable, u::Real)
    u = clamp(Float64(u), 0.0, 1.0)
    k = clamp(searchsortedlast(T.t, u), 1, length(T.t) - 1)
    T.s[k] + (u > T.t[k] ? _gl16(B, T.t[k], u) : 0.0)
end
"Parameter at arc length s (Newton on the arc-length function, safeguarded in the table's bracket); exact ends."
function bspline_u_at(B::AirfoilBSpline, T::BSplineArcTable, s::Real)
    s = Float64(s)
    s <= 0 && return 0.0
    s >= T.S && return 1.0
    k = clamp(searchsortedlast(T.s, s), 1, length(T.s) - 1)
    a0 = T.t[k]; lo, hi = T.t[k], T.t[k+1]                   # the integral always starts at the breakpoint a0; [lo, hi] brackets the root
    u = lo + (hi - lo) * (s - T.s[k]) / (T.s[k+1] - T.s[k])
    for _ in 1:60
        f = T.s[k] + (u > a0 ? _gl16(B, a0, u) : 0.0) - s
        abs(f) <= 2eps(T.S) && return u                          # the arc length is met to rounding
        f > 0 ? (hi = min(hi, u)) : (lo = max(lo, u))
        v = _speed(B, u)
        un = v > 0 ? u - f / v : (lo + hi) / 2
        (un <= lo || un >= hi) && (un = (lo + hi) / 2)          # Newton left the bracket: bisect
        (abs(un - u) <= 2eps(max(abs(u), 1e-300)) || hi - lo <= 2eps(max(abs(hi), 1e-300))) && return un
        u = un
    end
    u
end

"The leading edge: the parameter, x and y of the curve's smallest x (8001 samples, then Newton on x'(u) = 0 within the bracket)."
function bspline_leading_edge(S::AirfoilBSpline)
    us = range(0.0, 1.0; length=8001); xs = [bspline_point(S, u)[1] for u in us]; k = argmin(xs); u = us[k]
    lo, hi = us[max(k - 1, 1)], us[min(k + 1, length(us))]
    for _ in 1:60
        C = bspline_ders(S, u, 2); C[3, 1] <= 0 && break
        un = clamp(u - C[2, 1] / C[3, 1], lo, hi); abs(un - u) < 1e-16 && (u = un; break); u = un
    end
    x, y = bspline_point(S, u); (; u, x, y)
end

"Largest |curvature| where x <= xmax (20001 samples of u over the region, then golden-section refinement around the best)."
function bspline_kappa_max(S::AirfoilBSpline; xmax::Real)
    us = range(0.0, 1.0; length=20001)
    best = -1.0; ub = 0.0
    for u in us
        bspline_point(S, u)[1] <= xmax || continue
        k = abs(bspline_kappa(S, u)); k > best && (best = k; ub = u)
    end
    best < 0 && throw(ArgumentError("airfoil spline: no point with x <= $xmax"))
    a, b = max(ub - step(us), 0.0), min(ub + step(us), 1.0); g = (sqrt(5) - 1) / 2
    f(u) = abs(bspline_kappa(S, u))
    c = b - g * (b - a); d = a + g * (b - a); fc = f(c); fd = f(d)
    for _ in 1:80
        if fc > fd; b = d; d = c; fd = fc; c = b - g * (b - a); fc = f(c)
        else; a = c; c = d; fc = fd; d = a + g * (b - a); fd = f(d); end
    end
    max(best, fc, fd)
end

# ---- files ---------------------------------------------------------------------------------------------------------------------

"""Read a section curve: *.json (Airfoil Lab's record, schema org.ludwig.airfoil-nurbs, with an optional "design" block) or *.jls (the
stage-21 two-level definition). See the file header."""
function read_airfoil_spline(path::AbstractString)
    if endswith(lowercase(path), ".jls")
        d = Serialization.deserialize(path)
        hasproperty(d, :spline) || throw(ArgumentError("$path holds no `spline` (not a section definition)"))
        des = hasproperty(d, :design) && d.design !== nothing ? (; Uc=d.design.Uc, free=d.design.free) : nothing
        nm = hasproperty(d, :name) ? string(d.name) : splitext(basename(path))[1]
        return AirfoilBSpline(d.spline.p, d.spline.U, d.spline.P; name=nm, design=des, source=path)
    elseif endswith(lowercase(path), ".json")
        j = _json_parse(read(path, String))
        j isa AbstractDict || throw(ArgumentError("$path: the record must be a JSON object"))
        get(j, "schema", "org.ludwig.airfoil-nurbs") == "org.ludwig.airfoil-nurbs" || throw(ArgumentError("$path: not an airfoil-nurbs record"))
        isnum(v) = v isa Real && !(v isa Bool)
        p = get(j, "degree", nothing); p isa Integer && !(p isa Bool) || throw(ArgumentError("$path: the degree must be an integer"))
        kn = get(j, "knots", nothing); pts = get(j, "control_points", nothing)
        kn isa AbstractVector && all(isnum, kn) || throw(ArgumentError("$path: the knots must be a list of numbers"))
        # exactly two numbers per control point (review of 11 Dec: [x, y, w] triples were cut to two, a wrong curve without an error)
        pts isa AbstractVector && all(q -> q isa AbstractVector && length(q) == 2 && all(isnum, q), pts) ||
            throw(ArgumentError("$path: the control points must be a list of [x, y] pairs"))
        U = Float64.(kn); P = zeros(length(pts), 2); for (i, q) in enumerate(pts); P[i, 1] = q[1]; P[i, 2] = q[2]; end
        # as Airfoil Lab's reader (AirfoilNurbs.definition), except its editor limit of 200 control points (definitions made by the fairing
        # tools may be finer); and the declared units and order, when present, must be chord and degree + 1 (second review of 11 Dec)
        maximum(abs, P) <= 100 || throw(ArgumentError("$path: the control points must be in chord units"))
        get(j, "units", "chord") == "chord" || throw(ArgumentError("$path: the units must be chord (got $(repr(j["units"])))"))
        o = get(j, "order", nothing); o === nothing || (o isa Integer && !(o isa Bool) && o == p + 1) || throw(ArgumentError("$path: the order must be degree + 1 = $(p + 1)"))
        nm = get(j, "name", splitext(basename(path))[1]); nm isa AbstractString || throw(ArgumentError("$path: the name must be text"))
        w = get(j, "weights", nothing)
        w === nothing || (w isa AbstractVector && length(w) == length(pts) && all(isnum, w)) || throw(ArgumentError("$path: the weights must be one number per control point"))
        w === nothing || all(v -> abs(v - 1) <= 1e-12, w) || throw(ArgumentError("$path: rational weights are not supported (all weights must be 1)"))
        des = nothing
        if get(j, "design", nothing) !== nothing
            dj = j["design"]
            dj isa AbstractDict && get(dj, "knots", nothing) isa AbstractVector && all(isnum, dj["knots"]) &&
                get(dj, "free", nothing) isa AbstractVector && all(v -> v isa Integer && !(v isa Bool), dj["free"]) ||
                throw(ArgumentError("$path: the design block must hold a list of knots and a list of integer control-point numbers"))
            des = (; Uc=Float64.(dj["knots"]), free=Int.(dj["free"]))
        end
        return AirfoilBSpline(p, U, P; name=nm, design=des, source=path)
    end
    throw(ArgumentError("read_airfoil_spline: $path is neither *.json nor *.jls"))
end

_jnum(v::Float64) = (isfinite(v) || throw(ArgumentError("non-finite number")); repr(v))
"Write the JSON record of a curve (Airfoil Lab's schema, plus the design block when the curve has one). Exact round trip."
function write_airfoil_spline_json(path::AbstractString, S::AirfoilBSpline)
    gap = hypot(S.P[end, 1] - S.P[1, 1], S.P[end, 2] - S.P[1, 2])
    io = IOBuffer()
    print(io, "{\n  \"schema\": \"org.ludwig.airfoil-nurbs\",\n  \"version\": 1,\n  \"name\": ", _jstr(S.name), ",\n  \"degree\": ", S.p,
          ",\n  \"order\": ", S.p + 1, ",\n  \"units\": \"chord\",\n  \"direction\": \"lower trailing edge, leading edge, upper trailing edge\",\n")
    print(io, "  \"trailing_edge\": {\"closed\": ", gap <= 1e-9, ", \"thickness\": ", _jnum(gap <= 1e-9 ? 0.0 : gap), "},\n")
    print(io, "  \"knots\": [", join(_jnum.(S.U), ", "), "],\n")
    print(io, "  \"control_points\": [\n", join(["    [" * _jnum(S.P[i, 1]) * ", " * _jnum(S.P[i, 2]) * "]" for i in 1:_ncp(S)], ",\n"), "\n  ],\n")
    print(io, "  \"weights\": [", join(fill("1.0", _ncp(S)), ", "), "]")
    if S.design !== nothing
        print(io, ",\n  \"design\": {\"knots\": [", join(_jnum.(S.design.Uc), ", "), "], \"free\": [", join(S.design.free, ", "), "]}")
    end
    print(io, "\n}\n")
    write(path, take!(io)); path
end
function _jstr(s::AbstractString)
    b = IOBuffer(); print(b, '"')
    for c in s
        c == '"' ? print(b, "\\\"") : c == '\\' ? print(b, "\\\\") : c < ' ' ? print(b, "\\u", string(UInt16(c); base=16, pad=4)) : print(b, c)
    end
    print(b, '"'); String(take!(b))
end

# A strict JSON reader (RFC 8259): objects -> Dict{String,Any}, arrays -> Vector{Any}, numbers -> Int (no fraction or exponent) or
# Float64 (parsed exactly by Base.parse), strings with escapes, true / false / null. Enough for the section record; no package.
function _json_parse(s::AbstractString)
    c = collect(s); i = Ref(1)
    ws() = (while i[] <= length(c) && c[i[]] in (' ', '\t', '\n', '\r'); i[] += 1; end)
    peek() = (ws(); i[] <= length(c) ? c[i[]] : '\0')
    function expect(ch); peek() == ch || throw(ArgumentError("JSON: expected '$ch' at character $(i[])")); i[] += 1; end
    function value()
        ch = peek()
        if ch == '{'
            i[] += 1; d = Dict{String,Any}()
            peek() == '}' && (i[] += 1; return d)
            while true
                k = str(); haskey(d, k) && throw(ArgumentError("JSON: duplicate key \"$k\"")); expect(':'); d[k] = value()   # (second review of 11 Dec: the last one had won)
                peek() == ',' ? (i[] += 1) : (expect('}'); return d)
            end
        elseif ch == '['
            i[] += 1; a = Any[]
            peek() == ']' && (i[] += 1; return a)
            while true
                push!(a, value())
                peek() == ',' ? (i[] += 1) : (expect(']'); return a)
            end
        elseif ch == '"'
            return str()
        elseif ch == 't'; lit("true"); return true
        elseif ch == 'f'; lit("false"); return false
        elseif ch == 'n'; lit("null"); return nothing
        else
            j0 = i[]
            while i[] <= length(c) && (isdigit(c[i[]]) || c[i[]] in ('-', '+', '.', 'e', 'E')); i[] += 1; end
            t = String(c[j0:i[]-1]); isempty(t) && throw(ArgumentError("JSON: unexpected character at $(j0)"))
            occursin(r"^-?(0|[1-9][0-9]*)(\.[0-9]+)?([eE][-+]?[0-9]+)?$", t) || throw(ArgumentError("JSON: bad number '$t'"))
            return occursin(r"[.eE]", t) ? parse(Float64, t) : parse(Int, t)
        end
    end
    function lit(w); String(c[i[]:min(i[] + length(w) - 1, length(c))]) == w || throw(ArgumentError("JSON: bad literal at $(i[])")); i[] += length(w); end
    function hex4()
        i[] + 3 <= length(c) && all(isxdigit, c[i[]:i[]+3]) || throw(ArgumentError("JSON: bad \\u escape at $(i[])"))
        local h = parse(UInt32, String(c[i[]:i[]+3]); base=16); i[] += 4; h
    end
    function str()
        expect('"'); b = IOBuffer()
        while true
            i[] <= length(c) || throw(ArgumentError("JSON: unterminated string"))
            ch = c[i[]]; i[] += 1
            ch == '"' && break
            ch < ' ' && throw(ArgumentError("JSON: a raw control character in a string at $(i[] - 1)"))
            if ch == '\\'
                i[] <= length(c) || throw(ArgumentError("JSON: unterminated string"))
                e = c[i[]]; i[] += 1
                if e == 'u'
                    local cp = hex4()
                    if 0xd800 <= cp <= 0xdbff                                   # a surrogate pair: the low half must follow
                        (i[] + 1 <= length(c) && c[i[]] == '\\' && c[i[]+1] == 'u') || throw(ArgumentError("JSON: a lone high surrogate at $(i[])"))
                        i[] += 2; local lo = hex4(); 0xdc00 <= lo <= 0xdfff || throw(ArgumentError("JSON: a bad low surrogate at $(i[])"))
                        cp = 0x10000 + ((cp - 0xd800) << 10) + (lo - 0xdc00)
                    elseif 0xdc00 <= cp <= 0xdfff
                        throw(ArgumentError("JSON: a lone low surrogate at $(i[])"))
                    end
                    print(b, Char(cp))
                elseif e in ('"', '\\', '/'); print(b, e)
                elseif e in ('n', 't', 'r', 'b', 'f'); print(b, e == 'n' ? '\n' : e == 't' ? '\t' : e == 'r' ? '\r' : e == 'b' ? '\b' : '\f')
                else; throw(ArgumentError("JSON: an invalid escape \\$e at $(i[] - 1)"))
                end
            else
                print(b, ch)
            end
        end
        String(take!(b))
    end
    !isempty(c) && c[1] == '﻿' && (i[] = 2)                                # a byte-order mark is skipped
    res = value(); ws(); i[] <= length(c) && throw(ArgumentError("JSON: trailing characters at $(i[])")); res
end
