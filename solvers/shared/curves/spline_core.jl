# Stage 21 (development notes section 117, 30 Nov 2026): the curve mathematics of param=spline (opt_spline.jl) and of export_step.jl. A clamped
# B-spline curve of degree p (a NURBS curve whose weights are all 1) in the plane, with the algorithms of Piegl and Tiller, "The NURBS
# Book" (2nd ed., 1997): A2.1 (span), A2.3 (basis functions and derivatives), A9.1 (global interpolation), least-squares fitting with
# parameter correction. Pure Julia (LinearAlgebra, SparseArrays); no globals. An airfoil outline runs from the lower trailing edge
# round the nose to the upper trailing edge (clockwise): the outward normal is the left normal of the tangent, and the curvature is
# reported positive where the outline is convex.
using LinearAlgebra, SparseArrays

"""A design curve: degree p, clamped knots U, control points P (n x 2), unit design directions E (n x 2; zero rows for fixed points),
the parameters u of the outline's nodes (empty when not set) and the basis matrix B at them (B[i, j] = N_j(u[i]))."""
mutable struct SplineDesign
    p::Int
    U::Vector{Float64}
    P::Matrix{Float64}
    E::Matrix{Float64}
    u::Vector{Float64}
    B::SparseMatrixCSC{Float64,Int}
end
SplineDesign(p, U, P) = SplineDesign(p, U, P, zeros(size(P)), Float64[], spzeros(0, size(P, 1)))
ncp(S::SplineDesign) = size(S.P, 1)
"The same curve with other control points (directions, parameters and basis matrix shared)."
with_P(S::SplineDesign, P) = SplineDesign(S.p, S.U, P, S.E, S.u, S.B)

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
function curve_ders(S::SplineDesign, u, nd)
    D, k = basis_ders(S.U, S.p, ncp(S), u, nd)
    C = zeros(nd + 1, 2)
    for d in 0:nd, r in 0:S.p
        C[d+1, 1] += D[d+1, r+1] * S.P[k-S.p+r, 1]; C[d+1, 2] += D[d+1, r+1] * S.P[k-S.p+r, 2]
    end
    C
end
curve_point(S::SplineDesign, u) = (C = curve_ders(S, u, 0); (C[1, 1], C[1, 2]))

"Sparse matrix of the d-th derivatives of the basis functions at the parameters us: M[i, j] = N_j^(d)(us[i])."
function basis_matrix(U, p, n, us; d=0)
    I_ = Int[]; J_ = Int[]; V_ = Float64[]
    for (i, u) in enumerate(us)
        D, k = basis_ders(U, p, n, u, d)
        for r in 0:p; push!(I_, i); push!(J_, k - p + r); push!(V_, D[d+1, r+1]); end
    end
    sparse(I_, J_, V_, length(us), n)
end

"Set the node parameters of a design curve and its basis matrix."
set_params!(S::SplineDesign, u) = (S.u = collect(Float64, u); S.B = basis_matrix(S.U, S.p, ncp(S), S.u); S)
"The outline's nodes: the curve at the node parameters (x, y)."
spline_nodes(S::SplineDesign) = (Q = S.B * S.P; (Q[:, 1], Q[:, 2]))

"Cumulative arc length of a polyline."
polyarc(x, y) = vcat(0.0, cumsum(hypot.(diff(x), diff(y))))

"""Clamped knots of degree p on [0, 1] for a curve of arc length Sl whose leading edge is at arc length sle (chords): intervals of
hnose within wnose of the leading edge, growing by `ratio` up to hmax outwards on both sides, each side scaled to end exactly at its
trailing-edge end. The parameter is the arc length of that curve over Sl.
With ncp > 0 (1 Dec 2026, key sp_ncp; hnose, wnose and hmax are then unused): exactly ncp control points. The ncp - p - 1 interior
knots lie symmetrically about the leading edge: when their number is odd, one at the leading edge and (ncp - p - 2)/2 per side with
intervals from the nose in the proportions 1, ratio, ratio^2, ...; when even, none at the leading edge and (ncp - p - 1)/2 per side,
a central span straddling the nose, intervals in the proportions 1/2 (half the central span), ratio, ratio^2, ...; each side scaled
to end at its trailing-edge end. Either way the middle control point's Greville abscissa is the leading edge.
With dropup = i > 0 (2 Dec 2026, key sp_dropup, only with ncp; the user: "remove one control point from the upper surface near the
nose to restrict the freedom to change concavity and reduce waviness"): that layout with the i-th upper-surface interior knot,
counted from the nose, removed (the other knots where they were): ncp - 1 control points, one fewer on the upper surface."""
function nose_knots(Sl, sle, p; hnose=0.0025, wnose=0.02, ratio=1.25, hmax=0.06, ncp=0, dropup=0)
    dropup == 0 || ncp > 0 || error("sp_dropup needs sp_ncp")
    if ncp > 0
        ni = ncp - p - 1; ni >= 1 || error("sp_ncp=$ncp is too few for degree $p (at least $(p + 2))")
        k = ni ÷ 2; atnose = isodd(ni)
        w = atnose ? ratio .^ (0:k) : vcat(0.5, ratio .^ (1:k))
        sideb(Ls) = cumsum(w .* (Ls / sum(w)))[1:end-1]
        lo = sideb(sle); hi = sideb(Sl - sle)
        if dropup > 0
            dropup <= length(hi) || error("sp_dropup=$dropup: the upper surface has only $(length(hi)) interior knots")
            ni - 1 >= 1 || error("sp_dropup: too few knots left")
            hi = hi[setdiff(eachindex(hi), dropup)]
        end
        br = vcat(reverse(sle .- lo), atnose ? [sle] : Float64[], sle .+ hi)
        return vcat(zeros(p + 1), br ./ Sl, ones(p + 1))
    end
    function side(Ls)
        hs = Float64[]; acc = 0.0; h = hnose
        while acc < Ls - 1e-12
            h = acc < wnose - 1e-12 ? hnose : min(h * ratio, hmax)
            push!(hs, h); acc += h
        end
        (length(hs) > 1 && acc - Ls > 0.5 * hs[end]) && (acc -= pop!(hs))
        hs .* (Ls / acc)
    end
    lo = side(sle); hi = side(Sl - sle)
    br = vcat(reverse(sle .- cumsum(lo))[2:end], sle, (sle .+ cumsum(hi))[1:end-1])
    vcat(zeros(p + 1), br ./ Sl, ones(p + 1))
end

"Foot-point parameters of the points (x, y) on the curve by Newton's method from the parameters t0 (clamped to [0, 1])."
function foot_params(S::SplineDesign, x, y, t0)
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

"""Parameters of the points (x, y), ordered along the curve, on the curve: the nearest of `m` uniform samples within `w` of the
point's chord-length position (so that a point beside a sharp trailing edge is not taken to the other surface), then the foot
point. The two ends are 0 and 1."""
function point_params(S::SplineDesign, x, y; m=20001, w=0.02)
    us = collect(range(0.0, 1.0; length=m)); Q = basis_matrix(S.U, S.p, ncp(S), us) * S.P
    c = polyarc(x, y); c ./= c[end]
    t0 = map(eachindex(x)) do i
        win = findall(v -> abs(v - c[i]) <= w, us)
        win[argmin((Q[win, 1] .- x[i]) .^ 2 .+ (Q[win, 2] .- y[i]) .^ 2)] |> j -> us[j]
    end
    t = foot_params(S, x, y, t0); t[1] = 0.0; t[end] = 1.0; t
end

"""Dense points of the cubic B-spline interpolating the points (x, y) at their chord-length parameters (Piegl and Tiller A9.1, knots
by averaging): m uniform parameters plus 2001 within 0.015 of the parameter of the point of smallest x."""
function dense_resample(x, y; m=6000)
    N = length(x); q = 3; t = polyarc(x, y); t ./= t[end]
    U = vcat(zeros(q + 1), [sum(t[j+1:j+q]) / q for j in 1:N-q-1], ones(q + 1))
    B = basis_matrix(U, q, N, t); S3 = SplineDesign(q, U, hcat(B \ collect(Float64, x), B \ collect(Float64, y)))
    tle = t[argmin(x)]
    ts = sort(unique(vcat(collect(range(0.0, 1.0; length=m)), clamp.(collect(range(tle - 0.015, tle + 0.015; length=2001)), 0.0, 1.0))))
    Q = basis_matrix(U, q, N, ts) * S3.P
    Q[:, 1], Q[:, 2]
end

"""Least-squares fit of a clamped B-spline of degree p with knots U to the points (x, y) ordered along a curve, the end control
points fixed at `ends` ((x1, y1), (xn, yn)); parameters from the chord length, corrected to the foot points `its` times. Returns
the control points, the parameters and the largest distance of a point from the curve."""
function fit_points(x, y, U, p; ends=((x[1], y[1]), (x[end], y[end])), its=5)
    N = length(x); n = length(U) - p - 1
    t = polyarc(x, y); t ./= t[end]
    P = zeros(n, 2); P[1, 1], P[1, 2] = ends[1]; P[n, 1], P[n, 2] = ends[2]
    for it in 0:its
        B = basis_matrix(U, p, n, t); Bi = B[:, 2:n-1]
        F = cholesky(Symmetric(Matrix(Bi' * Bi)))
        P[2:n-1, 1] = F \ (Bi' * (x .- B[:, 1] .* P[1, 1] .- B[:, n] .* P[n, 1]))
        P[2:n-1, 2] = F \ (Bi' * (y .- B[:, 1] .* P[1, 2] .- B[:, n] .* P[n, 2]))
        it == its && break
        t = foot_params(SplineDesign(p, U, P), x, y, t); t[1] = 0.0; t[end] = 1.0
    end
    S = SplineDesign(p, U, P); Q = basis_matrix(U, p, n, t) * P
    P, t, maximum(hypot.(Q[:, 1] .- x, Q[:, 2] .- y))
end

"Unit outward normals (left of the direction of travel) at the Greville abscissae of the control points; zero rows for the two end points."
function design_directions(S::SplineDesign)
    n = ncp(S); E = zeros(n, 2)
    for j in 2:n-1
        xi = sum(S.U[j+1:j+S.p]) / S.p; C = curve_ders(S, xi, 1); h = hypot(C[2, 1], C[2, 2])
        E[j, 1] = -C[2, 2] / h; E[j, 2] = C[2, 1] / h
    end
    E
end

"The leading edge of the curve: the parameter, x and y of its smallest x (8001 samples, then Newton on x'(u) = 0)."
function spline_le(S::SplineDesign)
    us = range(0.0, 1.0; length=8001); xs = (basis_matrix(S.U, S.p, ncp(S), us) * S.P[:, 1]); k = argmin(xs); u = us[k]
    lo, hi = us[max(k - 1, 1)], us[min(k + 1, length(us))]
    for _ in 1:40
        C = curve_ders(S, u, 2); C[3, 1] <= 0 && break
        un = clamp(u - C[2, 1] / C[3, 1], lo, hi); abs(un - u) < 1e-16 && (u = un; break); u = un
    end
    C = curve_ders(S, u, 0); (u=u, x=C[1, 1], y=C[1, 2])
end

"The control points scaled about the trailing edge (the mean of the end points) so that the leading edge is one chord ahead of it, and the scale."
function rescale_P(S::SplineDesign, P)
    le = spline_le(with_P(S, P)); xt = (P[1, 1] + P[end, 1]) / 2; yt = (P[1, 2] + P[end, 2]) / 2; sc = 1 / (xt - le.x)
    Pn = similar(P); Pn[:, 1] .= xt .+ sc .* (P[:, 1] .- xt); Pn[:, 2] .= yt .+ sc .* (P[:, 2] .- yt)
    Pn, sc
end

"Curvature at u, positive where the outline (running clockwise) is convex."
function spline_kappa(S::SplineDesign, u)
    C = curve_ders(S, u, 2); xp, yp, xpp, ypp = C[2, 1], C[2, 2], C[3, 1], C[3, 2]
    -(xp * ypp - yp * xpp) / (xp^2 + yp^2)^1.5
end

"Derivatives of the curvature at the fixed parameter u with respect to moves of every control point along its direction (length n)."
function spline_kappa_grad(S::SplineDesign, u)
    n = ncp(S); D, k = basis_ders(S.U, S.p, n, u, 2)
    C = curve_ders(S, u, 2); xp, yp, xpp, ypp = C[2, 1], C[2, 2], C[3, 1], C[3, 2]
    Nn = xp * ypp - yp * xpp; V = xp^2 + yp^2; g = zeros(n)
    for r in 0:S.p
        j = k - S.p + r; ex, ey = S.E[j, 1], S.E[j, 2]; d1 = D[2, r+1]; d2 = D[3, r+1]
        dN = d1 * ex * ypp + xp * d2 * ey - d1 * ey * xpp - yp * d2 * ex
        dV = 2 * (xp * d1 * ex + yp * d1 * ey)
        g[j] = -dN / V^1.5 + 1.5 * Nn * dV / V^2.5
    end
    g
end

"Largest |curvature| within w of the parameter u0 (41 samples, then golden section): (u, curvature)."
function local_kappa(S::SplineDesign, u0; w=0.0015)
    lo0, hi0 = max(0.0, u0 - w), min(1.0, u0 + w); us = range(lo0, hi0; length=41)
    a = [abs(spline_kappa(S, u)) for u in us]; k = argmax(a)
    lo, hi = us[max(k - 1, 1)], us[min(k + 1, length(us))]; g = (sqrt(5) - 1) / 2; f(u) = abs(spline_kappa(S, u))
    for _ in 1:50; c = hi - g * (hi - lo); d = lo + g * (hi - lo); f(c) > f(d) ? (hi = d) : (lo = c); end
    u = (lo + hi) / 2; (u, spline_kappa(S, u))
end

"""The local maxima of |curvature| along the curve (8001 parameters, each refined; the two ends included) whose value is at least
`level`, no two closer than `sep` in the parameter, the largest first: (u, curvature). (Review of 30 Nov 2026: sep 0.004 kept only one
of the NACA nose's two maxima 0.0037 apart; now 0.001, with local_kappa's window 0.0015 so that each tracks its own.)"""
function kappa_peaks(S::SplineDesign, level; sep=0.001, m=8001)
    us = collect(range(0.0, 1.0; length=m)); a = [abs(spline_kappa(S, u)) for u in us]
    cand = [k for k in 1:m if (k == 1 || a[k] >= a[k-1]) && (k == m || a[k] >= a[k+1]) && a[k] >= 0.98 * level]
    out = Tuple{Float64,Float64}[]
    for k in sort(cand; by=k -> -a[k])
        u, kap = local_kappa(S, us[k]; w=2 / (m - 1))
        abs(kap) >= level && all(abs(u - q[1]) >= sep for q in out) && push!(out, (u, kap))
    end
    out
end
"The largest |curvature| on the curve and where: (u, curvature)."
function kappa_max(S::SplineDesign; m=8001)
    us = collect(range(0.0, 1.0; length=m)); a = [abs(spline_kappa(S, u)) for u in us]; k = argmax(a)
    local_kappa(S, us[k]; w=2 / (m - 1))
end

"""The design curve fitted to the points (x, y) (ordered lower trailing edge -> nose -> upper trailing edge, dense), the end control
points at `ends`, with knots clustered at the points' leading edge (nose_knots; keys as there), the design directions set. Returns
the curve and the largest distance of a point from it."""
function spline_fit(x, y; p=5, ends=((x[1], y[1]), (x[end], y[end])), kw...)
    s = polyarc(x, y); U = nose_knots(s[end], s[argmin(x)], p; kw...)
    P, _, dmax = fit_points(x, y, U, p; ends=ends)
    S = SplineDesign(p, U, P); S.E = design_directions(S)
    S, dmax
end

"Dense samples of a curve: m uniform parameters and 2001 within 0.01 of its leading edge's parameter."
function spline_samples(S::SplineDesign; m=6000)
    ule = spline_le(S).u
    ts = sort(unique(vcat(collect(range(0.0, 1.0; length=m)), clamp.(collect(range(ule - 0.01, ule + 0.01; length=2001)), 0.0, 1.0))))
    Q = basis_matrix(S.U, S.p, ncp(S), ts) * S.P
    Q[:, 1], Q[:, 2]
end

"""(2 Dec 2026, control power) Fixed curve parameters for the outline sent to JXfoil: `n` intervals per surface, cosine-spaced in x
(clustered at the leading and trailing edges, as XFOIL's usual 160 panels), on the curve S with its control points rescaled to unit
chord: 2n + 1 parameters from u = 0 through the leading edge to u = 1. Fixed once (from the start curve), the outline B(u_k) P is
linear in the control points, so its directions are exact; JXfoil near the extreme lift with a deflected flap was multi-branched and
noisy on the 577 mesh nodes (clustered for the RANS mesh), smooth on XFOIL's own 160-panel NACA 0012."""
function jx_params(S::SplineDesign; n=80)
    Pn, _ = rescale_P(S, copy(S.P)); Sn = with_P(S, Pn); le = spline_le(Sn)
    us = collect(range(0.0, 1.0; length=40001)); xs = basis_matrix(S.U, S.p, ncp(S), us) * Pn[:, 1]
    function at(x, lo, hi)                                                   # the parameter of x on the monotone stretch [lo, hi]
        k = findfirst(i -> (xs[i] - x) * (xs[i+1] - x) <= 0, lo:hi-1); k === nothing && error("jx_params: x ", x, " not on the stretch")
        i = lo + k - 1; xs[i+1] == xs[i] ? us[i] : us[i] + (x - xs[i]) / (xs[i+1] - xs[i]) * (us[i+1] - us[i])
    end
    kle = searchsortedlast(us, le.u)
    u1 = [at(le.x + (Pn[1, 1] - le.x) * (1 + cos(pi * k / n)) / 2, 1, kle + 1) for k in 1:n-1]
    u2 = [at(le.x + (Pn[end, 1] - le.x) * (1 - cos(pi * k / n)) / 2, kle, length(us)) for k in 1:n-1]
    vcat(0.0, u1, le.u, u2, 1.0)
end

# (11 Dec 2026, moved here from spline_multilevel.jl: used by fit_faired and by tools/naca66mod_section.jl's fair thickness law)
"""Gram matrix of the q-th parameter derivatives of the B-spline basis on the knots U: G[i, j] = int_0^1 N_i^(q)(u) N_j^(q)(u) du, by
four-point Gauss-Legendre quadrature on every non-empty span (exact while 2(p - q) <= 7)."""
function deriv_gram(U, p, q)
    n = length(U) - p - 1; G = zeros(n, n)
    xg = (-0.8611363115940526, -0.3399810435848563, 0.3399810435848563, 0.8611363115940526)
    wg = (0.3478548451374538, 0.6521451548625461, 0.6521451548625461, 0.3478548451374538)
    for s in p+1:n
        a, b = U[s], U[s+1]; b > a || continue
        for g in 1:4
            u = 0.5 * (a + b) + 0.5 * (b - a) * xg[g]; w = 0.5 * (b - a) * wg[g]
            D, k = basis_ders(U, p, n, u, q)
            for r1 in 0:p, r2 in 0:p
                G[k-p+r1, k-p+r2] += w * D[q+1, r1+1] * D[q+1, r2+1]
            end
        end
    end
    G
end

