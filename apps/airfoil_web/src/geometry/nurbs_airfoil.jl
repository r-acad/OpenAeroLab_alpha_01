# The NURBS section model of Airfoil Lab's designer: one clamped B-spline curve (a NURBS curve whose weights are all 1) of degree p
# in the plane, running from the lower trailing edge round the nose to the upper trailing edge. It is the curve model of the adjoint
# section optimiser (same knot rule, same least-squares fit, same parameter convention), so a definition made here can start an
# optimisation and an optimised definition can be opened here. Algorithms of Piegl and Tiller, "The NURBS Book" (2nd ed., 1997):
# A2.1 (span), A2.3 (basis functions and derivatives), A9.1 (global interpolation), least-squares fitting with parameter correction.
# Pure Julia (LinearAlgebra, SparseArrays); no globals. Curvature is reported positive where the outline is convex.
module AirfoilNurbs
using LinearAlgebra, SparseArrays

export NurbsCurve, definition, definition_dict, fit_outline, refit, set_trailing_edge, normalised, outline, report, curvature_samples

const SCHEMA = "org.ludwig.airfoil-nurbs"
const MIN_DEGREE = 2
const MAX_DEGREE = 9
const MAX_CONTROL_POINTS = 200

"A section curve: degree p, clamped knots U on [0, 1], control points P (n x 2, chord units; row 1 the lower trailing edge, row n the upper)."
struct NurbsCurve
    p::Int
    U::Vector{Float64}
    P::Matrix{Float64}
    name::String
end
NurbsCurve(p, U, P) = NurbsCurve(p, U, P, "section")
ncp(S::NurbsCurve) = size(S.P, 1)
with_P(S::NurbsCurve, P) = NurbsCurve(S.p, S.U, P, S.name)

# ---- curve mathematics ----------------------------------------------------------------------------------------------------------

"Knot span k (1-based) with U[k] <= u < U[k+1], p+1 <= k <= n (n control points); u at the end of the knot range gives n."
function find_span(U, p, n, u)
    u >= U[n+1] && return n
    u <= U[p+1] && return p + 1
    lo = p + 1; hi = n + 1
    while hi - lo > 1
        mid = (lo + hi) >>> 1
        u < U[mid] ? (hi = mid) : (lo = mid)
    end
    lo
end

"""Values and derivatives up to order nd (nd <= p) of the p + 1 basis functions that do not vanish at u, and the span k:
D[d+1, r+1] is the d-th derivative of N_{k-p+r} at u (Piegl and Tiller A2.3, 1-based)."""
function basis_ders(U, p, n, u, nd)
    k = find_span(U, p, n, u)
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

"Point and derivatives up to order nd of the curve at u: row d+1 is the d-th derivative (x, y)."
function curve_ders(S::NurbsCurve, u, nd)
    D, k = basis_ders(S.U, S.p, ncp(S), u, nd)
    C = zeros(nd + 1, 2)
    for d in 0:nd, r in 0:S.p
        C[d+1, 1] += D[d+1, r+1] * S.P[k-S.p+r, 1]; C[d+1, 2] += D[d+1, r+1] * S.P[k-S.p+r, 2]
    end
    C
end
curve_point(S::NurbsCurve, u) = (C = curve_ders(S, u, 0); (C[1, 1], C[1, 2]))

"Sparse matrix of the d-th derivatives of the basis functions at the parameters us: M[i, j] = N_j^(d)(us[i])."
function basis_matrix(U, p, n, us; d=0)
    I_ = Int[]; J_ = Int[]; V_ = Float64[]
    for (i, u) in enumerate(us)
        D, k = basis_ders(U, p, n, u, d)
        for r in 0:p; push!(I_, i); push!(J_, k - p + r); push!(V_, D[d+1, r+1]); end
    end
    sparse(I_, J_, V_, length(us), n)
end

"Cumulative arc length of a polyline."
polyarc(x, y) = vcat(0.0, cumsum(hypot.(diff(x), diff(y))))

"Curvature at u, positive where the outline (running lower trailing edge -> nose -> upper trailing edge) is convex."
function kappa(S::NurbsCurve, u)
    C = curve_ders(S, u, 2); xp, yp, xpp, ypp = C[2, 1], C[2, 2], C[3, 1], C[3, 2]
    v = (xp^2 + yp^2)^1.5
    v > 0 ? -(xp * ypp - yp * xpp) / v : 0.0
end

"The leading edge of the curve: the parameter, x and y of its smallest x (8001 samples, then Newton on x'(u) = 0)."
function leading_edge(S::NurbsCurve)
    us = range(0.0, 1.0; length=8001); xs = basis_matrix(S.U, S.p, ncp(S), us) * S.P[:, 1]; k = argmin(xs); u = us[k]
    lo, hi = us[max(k - 1, 1)], us[min(k + 1, length(us))]
    if S.p >= 2
        for _ in 1:40
            C = curve_ders(S, u, 2); C[3, 1] <= 0 && break
            un = clamp(u - C[2, 1] / C[3, 1], lo, hi); abs(un - u) < 1e-16 && (u = un; break); u = un
        end
    end
    C = curve_ders(S, u, 0); (u=u, x=C[1, 1], y=C[1, 2])
end

"""Clamped knots of degree p on [0, 1] with exactly ncp control points for a curve of arc length Sl whose leading edge is at arc
length sle: the ncp - p - 1 interior knots lie symmetrically about the leading edge. When their number is odd, one is at the leading
edge and the others have intervals from the nose in the proportions 1, ratio, ratio^2, ...; when even, a central span straddles the
nose and the intervals are in the proportions 1/2 (half the central span), ratio, ratio^2, .... Each side is scaled to end at its
trailing edge, so the middle control point shapes the nose (its Greville abscissa is on the leading edge when the two sides have
the same length, and close to it otherwise). The parameter is arc length over Sl."""
function nose_knots(Sl, sle, p, ncp; ratio=3.0)
    ni = ncp - p - 1; ni >= 0 || throw(ArgumentError("$ncp control points are too few for degree $p (at least $(p + 1))"))
    ni == 0 && return vcat(zeros(p + 1), ones(p + 1))
    k = ni ÷ 2; atnose = isodd(ni)
    w = atnose ? ratio .^ (0:k) : vcat(0.5, ratio .^ (1:k))
    sideb(Ls) = cumsum(w .* (Ls / sum(w)))[1:end-1]
    lo = sideb(sle); hi = sideb(Sl - sle)
    br = vcat(reverse(sle .- lo), atnose ? [sle] : Float64[], sle .+ hi)
    vcat(zeros(p + 1), br ./ Sl, ones(p + 1))
end

"""The growth ratio used when none is given: 3 (the optimiser's setting with about 15 control points), reduced for larger counts
so that the knot interval at the nose does not fall below that of the 15-point quartic layout (denser nose knots than that let the
fitted nose oscillate)."""
function default_ratio(p, ncp)
    ni = ncp - p - 1; k = ni ÷ 2; k >= 1 || return 3.0
    total(r) = isodd(ni) ? sum(r .^ (0:k)) : 0.5 + sum(r .^ (1:k))
    T = 363.5                                                                  # 0.5 + 3 + 9 + 27 + 81 + 243: degree 4, 15 control points, ratio 3
    total(3.0) <= T && return 3.0
    lo, hi = 1.0, 3.0
    for _ in 1:60; mid = (lo + hi) / 2; total(mid) > T ? (hi = mid) : (lo = mid); end
    round((lo + hi) / 2; digits=3)
end

"Foot-point parameters of the points (x, y) on the curve by Newton's method from the parameters t0 (clamped to [0, 1])."
function foot_params(S::NurbsCurve, x, y, t0)
    t = collect(Float64, t0)
    for i in eachindex(t)
        u = t[i]
        for _ in 1:30
            C = curve_ders(S, u, 2); dx = C[1, 1] - x[i]; dy = C[1, 2] - y[i]
            f = dx * C[2, 1] + dy * C[2, 2]; fp = C[2, 1]^2 + C[2, 2]^2 + dx * C[3, 1] + dy * C[3, 2]
            fp <= 0 && break
            un = clamp(u - f / fp, 0.0, 1.0); abs(un - u) < 1e-16 && (u = un; break); u = un
        end
        t[i] = u
    end
    t
end

"""Dense points of the cubic B-spline interpolating the points (x, y) at their chord-length parameters (Piegl and Tiller A9.1, knots
by averaging): m uniform parameters plus 2001 within 0.015 of the parameter of the point of smallest x."""
function dense_resample(x, y; m=6000)
    N = length(x); q = 3; t = polyarc(x, y); t ./= t[end]
    U = vcat(zeros(q + 1), [sum(t[j+1:j+q]) / q for j in 1:N-q-1], ones(q + 1))
    B = basis_matrix(U, q, N, t); P = hcat(B \ collect(Float64, x), B \ collect(Float64, y))
    tle = t[argmin(x)]
    ts = sort(unique(vcat(collect(range(0.0, 1.0; length=m)), clamp.(collect(range(tle - 0.015, tle + 0.015; length=2001)), 0.0, 1.0))))
    Q = basis_matrix(U, q, N, ts) * P
    Q[:, 1], Q[:, 2]
end

"""Least-squares fit of a clamped B-spline of degree p with knots U to the points (x, y) ordered along a curve, the end control
points fixed at `ends`; parameters from the chord length, corrected to the foot points `its` times. Returns the control points and
the largest distance of a point from the curve."""
function fit_points(x, y, U, p; ends=((x[1], y[1]), (x[end], y[end])), its=5)
    n = length(U) - p - 1
    t = polyarc(x, y); t ./= t[end]
    P = zeros(n, 2); P[1, 1], P[1, 2] = ends[1]; P[n, 1], P[n, 2] = ends[2]
    for it in 0:its
        if n > 2
            B = basis_matrix(U, p, n, t); Bi = B[:, 2:n-1]
            F = cholesky(Symmetric(Matrix(Bi' * Bi)))
            P[2:n-1, 1] = F \ (Bi' * (x .- B[:, 1] .* P[1, 1] .- B[:, n] .* P[n, 1]))
            P[2:n-1, 2] = F \ (Bi' * (y .- B[:, 1] .* P[1, 2] .- B[:, n] .* P[n, 2]))
        end
        it == its && break
        t = foot_params(NurbsCurve(p, U, P), x, y, t); t[1] = 0.0; t[end] = 1.0
    end
    Q = basis_matrix(U, p, n, t) * P
    P, maximum(hypot.(Q[:, 1] .- x, Q[:, 2] .- y))
end

"Dense samples of a curve (lower trailing edge -> nose -> upper): m uniform parameters and 2001 within 0.01 of its leading edge's parameter."
function dense_samples(S::NurbsCurve; m=6000)
    ule = leading_edge(S).u
    ts = sort(unique(vcat(collect(range(0.0, 1.0; length=m)), clamp.(collect(range(ule - 0.01, ule + 0.01; length=2001)), 0.0, 1.0))))
    Q = basis_matrix(S.U, S.p, ncp(S), ts) * S.P
    Q[:, 1], Q[:, 2]
end

# ---- the definition (the record exchanged with the page, the study file and the optimiser) ---------------------------------------

_real(v) = v isa Real && !(v isa Bool) && isfinite(v)

"""Check a definition record and return its curve. The record: `degree`, `knots` (clamped, non-decreasing; any range, mapped to
[0, 1]), `control_points` ([[x, y], ...] in chord units, lower trailing edge -> nose -> upper trailing edge), optional `weights`
(all 1: the model has no rational weights) and `name`."""
function definition(data)
    data isa AbstractDict || throw(ArgumentError("The NURBS definition must be a map"))
    get(data, "schema", SCHEMA) == SCHEMA || throw(ArgumentError("This is not an Airfoil Lab NURBS definition (schema $(SCHEMA))"))
    p = get(data, "degree", nothing)
    p isa Integer && !(p isa Bool) && MIN_DEGREE <= p <= MAX_DEGREE ||
        throw(ArgumentError("The NURBS degree must be an integer from $MIN_DEGREE to $MAX_DEGREE (order = degree + 1)"))
    knots = get(data, "knots", nothing); pts = get(data, "control_points", nothing)
    knots isa AbstractVector && all(_real, knots) || throw(ArgumentError("The NURBS knots must be a list of finite numbers"))
    pts isa AbstractVector && all(q -> q isa AbstractVector && length(q) == 2 && all(_real, q), pts) ||
        throw(ArgumentError("The NURBS control points must be a list of [x, y] pairs"))
    n = length(pts)
    p + 1 <= n <= MAX_CONTROL_POINTS || throw(ArgumentError("A degree-$p curve needs $(p + 1) to $MAX_CONTROL_POINTS control points; this one has $n"))
    length(knots) == n + p + 1 || throw(ArgumentError("A degree-$p curve with $n control points needs $(n + p + 1) knots; this one has $(length(knots))"))
    U = Float64.(knots)
    all(diff(U) .>= 0) || throw(ArgumentError("The NURBS knots must not decrease"))
    U[end] > U[1] || throw(ArgumentError("The NURBS knot range is empty"))
    U = (U .- U[1]) ./ (U[end] - U[1])
    all(==(0.0), U[1:p+1]) && all(==(1.0), U[end-p:end]) ||
        throw(ArgumentError("The NURBS knots must be clamped: the first and the last knot repeated degree + 1 = $(p + 1) times"))
    n == p + 1 || (U[p+2] > 0 && U[n] < 1) || throw(ArgumentError("The NURBS knots must be clamped: an interior knot lies on an end of the range"))
    for k in p+2:n
        U[k+p] > U[k] || throw(ArgumentError("An interior knot is repeated more than $p times (the curve would break there)"))
    end
    w = get(data, "weights", nothing)
    if w !== nothing
        w isa AbstractVector && length(w) == n && all(_real, w) || throw(ArgumentError("The NURBS weights must be one number per control point"))
        all(v -> abs(v - 1) <= 1e-12, w) ||
            throw(ArgumentError("Rational weights are not supported: the section model, like the optimiser's, is a B-spline (all weights 1)"))
    end
    P = zeros(n, 2)
    for j in 1:n; P[j, 1] = pts[j][1]; P[j, 2] = pts[j][2]; end
    maximum(abs, P) <= 100 || throw(ArgumentError("The NURBS control points must be in chord units"))
    maximum(P[:, 1]) - minimum(P[:, 1]) > 0.01 || throw(ArgumentError("The NURBS section's chord is degenerate"))
    name = get(data, "name", "section")
    name isa AbstractString || throw(ArgumentError("The NURBS name must be text"))
    NurbsCurve(p, U, P, safe_name(name))
end

"A name made of letters, digits, '_', '.', '+' and '-' (at most 100 characters), safe in file names and CAD strings."
function safe_name(name::AbstractString)
    s = replace(strip(String(name)), r"\.(dat|json|stp|step|igs|iges)$"i => "")
    s = replace(s, r"[^A-Za-z0-9_.+-]" => "_")
    isempty(s) && (s = "section")
    first(s, 100)
end

"The trailing-edge gap of the curve: the distance between its two ends (0 for a closed, sharp edge)."
te_gap(S::NurbsCurve) = hypot(S.P[end, 1] - S.P[1, 1], S.P[end, 2] - S.P[1, 2])

"The definition record of a curve."
function definition_dict(S::NurbsCurve)
    gap = te_gap(S)
    Dict{String,Any}("schema"=>SCHEMA, "version"=>1, "name"=>S.name, "degree"=>S.p, "order"=>S.p + 1,
        "knots"=>copy(S.U), "control_points"=>[[S.P[j, 1], S.P[j, 2]] for j in 1:ncp(S)], "weights"=>ones(ncp(S)),
        "trailing_edge"=>Dict{String,Any}("closed"=>gap <= 1e-9, "thickness"=>gap <= 1e-9 ? 0.0 : gap),
        "direction"=>"lower trailing edge, leading edge, upper trailing edge", "units"=>"chord")
end

# ---- operations of the designer --------------------------------------------------------------------------------------------------

"""The curve of degree p with ncp control points (knots by `nose_knots`, intervals growing by `ratio` from the nose; `default_ratio` when none is given) fitted to the
points (x, y) ordered lower trailing edge -> nose -> upper trailing edge; its ends are the first and the last point. Returns the
curve and the largest distance of a point from it."""
function fit_ordered(x, y; degree=4, ncp=15, ratio=nothing, name="section")
    MIN_DEGREE <= degree <= MAX_DEGREE || throw(ArgumentError("The NURBS degree must be from $MIN_DEGREE to $MAX_DEGREE"))
    degree + 1 <= ncp <= MAX_CONTROL_POINTS || throw(ArgumentError("A degree-$degree curve needs $(degree + 1) to $MAX_CONTROL_POINTS control points"))
    ratio = ratio === nothing ? default_ratio(degree, ncp) : Float64(ratio)
    1.0 <= ratio <= 20.0 || throw(ArgumentError("The knot growth ratio must be from 1 to 20"))
    length(x) == length(y) && length(x) >= 8 || throw(ArgumentError("The outline needs at least 8 points"))
    s = polyarc(x, y); sle = s[argmin(x)]
    0.05 * s[end] < sle < 0.95 * s[end] ||
        throw(ArgumentError("The outline must run from the trailing edge round the leading edge and back to the trailing edge"))
    U = nose_knots(s[end], sle, degree, ncp; ratio=ratio)
    P, dmax = fit_points(x, y, U, degree)
    all(isfinite, P) && isfinite(dmax) || throw(ArgumentError("The fit failed: too many control points for this shape, or knots too close together"))
    NurbsCurve(degree, U, P, safe_name(name)), dmax
end

"""Fit a section outline that starts and ends at the trailing edge (the XFOIL order, upper surface first, or the reverse; told apart
by the sign of the enclosed area). The points are first interpolated densely by a cubic spline, as the meshers do."""
function fit_outline(x, y; kw...)
    length(x) == length(y) && length(x) >= 8 || throw(ArgumentError("The outline needs at least 8 points"))
    xs = Float64.(x); ys = Float64.(y)
    area = sum(xs[i] * ys[mod1(i + 1, end)] - xs[mod1(i + 1, end)] * ys[i] for i in eachindex(xs))
    abs(area) > 1e-10 || throw(ArgumentError("The outline has zero area"))
    area > 0 && (reverse!(xs); reverse!(ys))                                   # counter-clockwise input starts on the upper surface
    xd, yd = dense_resample(xs, ys)
    fit_ordered(xd, yd; kw...)
end

"The same shape on new knots (degree, number of control points and growth ratio of `nose_knots`): fitted to dense points of the curve."
function refit(S::NurbsCurve; degree=S.p, ncp=ncp(S), ratio=nothing)
    xd, yd = dense_samples(S)
    fit_ordered(xd, yd; degree=degree, ncp=ncp, ratio=ratio, name=S.name)
end

"""The curve with its trailing edge closed (thickness 0) or opened to `thickness` chords, measured between its two ends. The change
is a wedge: each control point moves normal to the chord line by half the change of the gap times its chordwise fraction, upper
side up and lower side down for an opening, so the mean line and the nose keep their shape and the two ends stay on the old
trailing-edge direction. A closed edge gets identical end points."""
function set_trailing_edge(S::NurbsCurve, thickness::Real)
    0 <= thickness <= 0.1 || throw(ArgumentError("The trailing-edge thickness must be from 0 to 0.1 chord"))
    n = ncp(S); P = copy(S.P); le = leading_edge(S)
    mid = ((P[1, 1] + P[n, 1]) / 2, (P[1, 2] + P[n, 2]) / 2)
    cx, cy = mid[1] - le.x, mid[2] - le.y; c = hypot(cx, cy)
    c > 0.01 || throw(ArgumentError("The section's chord is degenerate"))
    tx, ty = cx / c, cy / c; nx, ny = -ty, tx                                  # chord direction and its left normal (towards the upper side)
    g = te_gap(S)
    # the present direction from the lower to the upper end; the chord normal when the edge is closed
    dx, dy = g > 1e-12 ? ((P[n, 1] - P[1, 1]) / g, (P[n, 2] - P[1, 2]) / g) : (nx, ny)
    (dx * nx + dy * ny) < 0 && throw(ArgumentError("The trailing-edge ends are crossed (the upper end lies below the lower end)"))
    half = (thickness - g) / 2
    for j in 1:n
        gre = sum(S.U[j+1:j+S.p]) / S.p                                         # Greville abscissa: which side the control point shapes
        side = j == 1 ? -1.0 : j == n ? 1.0 : gre > le.u + 1e-12 ? 1.0 : gre < le.u - 1e-12 ? -1.0 : 0.0
        xi = clamp(((P[j, 1] - le.x) * tx + (P[j, 2] - le.y) * ty) / c, 0.0, 1.0)
        (j == 1 || j == n) && (xi = 1.0)
        P[j, 1] += side * half * xi * dx; P[j, 2] += side * half * xi * dy
    end
    if thickness == 0
        P[1, 1] = P[n, 1] = mid[1]; P[1, 2] = P[n, 2] = mid[2]
    end
    with_P(S, P)
end

"""The curve moved and scaled as an imported coordinate file is: the smallest x at 0, the largest x at 1 and the leading edge at
y = 0 (no rotation). The map is affine, so the shape is unchanged. Returns the curve and the scale applied."""
function normalised(S::NurbsCurve)
    us = range(0.0, 1.0; length=8001); xs = basis_matrix(S.U, S.p, ncp(S), us) * S.P[:, 1]
    le = leading_edge(S); xmax = maximum(xs); chord = xmax - le.x
    chord > 0.01 || throw(ArgumentError("The section's chord is degenerate"))
    P = similar(S.P); P[:, 1] .= (S.P[:, 1] .- le.x) ./ chord; P[:, 2] .= (S.P[:, 2] .- le.y) ./ chord
    with_P(S, P), 1 / chord
end

"""Points of the curve for the solvers, in the XFOIL order (upper trailing edge -> nose -> lower trailing edge): n intervals per
surface, cosine-spaced in arc length (clustered at the trailing and the leading edge), the leading edge itself a point."""
function outline(S::NurbsCurve; n=200)
    le = leading_edge(S); m = 4001
    function side(ua, ub)                                                      # parameters from ua to ub, cosine-spaced in arc length
        us = collect(range(ua, ub; length=m)); Q = basis_matrix(S.U, S.p, ncp(S), us) * S.P
        s = polyarc(Q[:, 1], Q[:, 2]); tgt = s[end] .* (1 .- cos.(pi .* (0:n) ./ n)) ./ 2
        map(tgt) do v
            k = clamp(searchsortedlast(s, v), 1, m - 1)
            s[k+1] > s[k] ? us[k] + (v - s[k]) / (s[k+1] - s[k]) * (us[k+1] - us[k]) : us[k]
        end
    end
    lower = side(0.0, le.u); upper = side(le.u, 1.0)
    u = vcat(lower[1:end-1], le.u, upper[2:end]); u[1] = 0.0; u[end] = 1.0
    Q = basis_matrix(S.U, S.p, ncp(S), u) * S.P
    reverse(Q[:, 1]), reverse(Q[:, 2])
end

"Curvature along the curve: m parameters, their arc length (from the lower trailing edge), x, y and curvature."
function curvature_samples(S::NurbsCurve; m=2001)
    us = collect(range(0.0, 1.0; length=m)); Q = basis_matrix(S.U, S.p, ncp(S), us) * S.P
    (u=us, s=polyarc(Q[:, 1], Q[:, 2]), x=Q[:, 1], y=Q[:, 2], kappa=[kappa(S, v) for v in us])
end

"Measures of the section: leading edge, chord, trailing-edge gap, nose radius, smallest radius of curvature, thickness and area."
function report(S::NurbsCurve)
    le = leading_edge(S); c = curvature_samples(S; m=8001)
    k = argmax(abs.(c.kappa)); kle = kappa(S, le.u)
    xu = Float64[]; yu = Float64[]; xl = Float64[]; yl = Float64[]
    for i in eachindex(c.u)
        c.u[i] >= le.u ? (push!(xu, c.x[i]); push!(yu, c.y[i])) : (push!(xl, c.x[i]); push!(yl, c.y[i]))
    end
    reverse!(xl); reverse!(yl)
    interp(xs, ys, x) = begin
        j = clamp(searchsortedlast(xs, x), 1, length(xs) - 1)
        xs[j+1] > xs[j] ? ys[j] + (x - xs[j]) / (xs[j+1] - xs[j]) * (ys[j+1] - ys[j]) : ys[j]
    end
    xmax = min(maximum(xu; init=le.x), maximum(xl; init=le.x)); tmax = 0.0; xt = le.x
    if issorted(xu) && issorted(xl) && length(xu) > 2 && length(xl) > 2
        for x in range(le.x, xmax; length=801)
            t = interp(xu, yu, x) - interp(xl, yl, x); t > tmax && (tmax = t; xt = x)
        end
    end
    area = 0.0; N = length(c.x)
    for i in 1:N
        j = i == N ? 1 : i + 1; area += c.x[i] * c.y[j] - c.x[j] * c.y[i]
    end
    Dict{String,Any}("degree"=>S.p, "order"=>S.p + 1, "control_points"=>ncp(S), "interior_knots"=>ncp(S) - S.p - 1,
        "leading_edge"=>Dict("u"=>le.u, "x"=>le.x, "y"=>le.y), "chord"=>maximum(c.x) - le.x,
        "te_thickness"=>te_gap(S), "te_closed"=>te_gap(S) <= 1e-9,
        "nose_radius"=>abs(kle) > 0 ? 1 / abs(kle) : nothing,
        "min_radius"=>abs(c.kappa[k]) > 0 ? 1 / abs(c.kappa[k]) : nothing, "min_radius_x"=>c.x[k],
        "min_curvature"=>minimum(c.kappa), "max_thickness"=>tmax, "max_thickness_x"=>xt, "area"=>abs(area) / 2,
        "monotone_surfaces"=>issorted(xu) && issorted(xl))
end

end # module
