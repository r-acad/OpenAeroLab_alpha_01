# THE ONE AIRFOIL PARAMETRISATION, two levels (11 Dec 2026, lead; user: "We need to have exactly the same geometry parameterization in
# all the solvers ... Don't cut corners, go for a world class solution everywhere"). Needs spline_core.jl (included by the caller).
#
# Why two levels. The transonic optimiser's final form (degree 4, 15-point knot layout with sp_dropup 1 = 14 control points) is the DESIGN
# space the user chose (few variables, smooth designs). As the only representation it cannot hold every given section: the AC75 section
# (NACA 66(mod) t/c 0.10, a = 0.8) is missed by 6.8e-4 chord at its nose, outside Kulfan's wind-tunnel tolerance (4e-4 ahead of x/c 0.2;
# Masters et al. 2017: one count of lift and drag needs about 5e-5). So:
#   level 1, the BASE: one clamped B-spline of degree p on a FINE knot vector Uf that contains the design knots Uc, fitted to the section
#            by least squares with foot-point correction, knots inserted (midpoints of the spans that miss) only where the fit misses
#            half the tolerance, then FAIRED: the third-derivative energy added with the largest weight that keeps every point of the
#            section within the tolerance (default 1e-5 chord) (lofting practice: the fairest curve within a stated tolerance);
#   level 2, the DESIGN: the coarse control points of the design form, each moving along the base's outward normal at its Greville
#            abscissa. The displacement sum_j z_j E_j N_j^c(u) is written EXACTLY on the fine knots by knot refinement (N^c = N^f T),
#            so every design is ONE B-spline of degree p on Uf: P(z) = Pf + T (z .* E). Degree 4 with simple knots: curvature and
#            d(curvature)/ds continuous everywhere (C3), for every z.
# When the design form already fits the section to the tolerance, Uf = Uc, T = I and this is exactly the transonic optimiser's form.
#
# Functions: refine_matrix(p, Uc, Uf) -> T; fit_refined(x, y, Uc, p; ends, tol, ...) -> (S, report); fit_faired(...) -> (S, report)
# (the base: knots by position, then the fairest curve within tol; sequential QPs with a first-order stop); constraint_params; ml_build(...) -> MultiLevel;
# ml_P(ml, z), ml_curve(ml, z), ml_kappa_grad(ml, z, u) (exact curvature derivatives in the design variables); ml_definition(ml) -> NamedTuple
# for serialisation; ml_from_definition(nt). Pure Julia; no globals.
using LinearAlgebra, SparseArrays
isdefined(@__MODULE__, :qp_ipm) || include(joinpath(@__DIR__, "qp_ipm.jl"))   # the fairing's quadratic programmes

"""Knot-refinement matrix (Boehm's insertion, one knot at a time; Piegl and Tiller A5.1): the curve with control points Pc on the knots
Uc is identical to the curve with control points T * Pc on the knots Uf (Uc a sub-multiset of Uf, same end knots)."""
function refine_matrix(p, Uc, Uf)
    U = collect(Float64, Uc); ins = collect(Float64, Uf)
    for u in Uc                                                                  # the multiset difference Uf - Uc
        k = findfirst(==(u), ins); k === nothing && error("refine_matrix: knot $u of Uc is not in Uf"); deleteat!(ins, k)
    end
    nc = length(Uc) - p - 1; T = Matrix{Float64}(I, nc, nc)
    for ub in sort(ins)
        n = length(U) - p - 1; k0 = find_span(U, p, n, ub) - 1                    # 0-based span: U0[k0] <= ub < U0[k0+1]
        A = zeros(n + 1, n)
        for i in 0:n                                                             # 0-based new control point Q_i
            if i <= k0 - p
                A[i+1, i+1] = 1.0
            elseif i >= k0 + 1
                A[i+1, i] = 1.0
            else
                a = (ub - U[i+1]) / (U[i+p+1] - U[i+1]); A[i+1, i+1] = a; A[i+1, i] = 1 - a
            end
        end
        T = A * T; insert!(U, searchsortedlast(U, ub) + 1, ub)
    end
    U == collect(Float64, Uf) || error("refine_matrix: the refined knots differ from Uf")
    T
end

"""Fit of a clamped B-spline of degree p to the points (x, y) (dense, ordered along the curve) to the tolerance `tol` (largest distance
of a point from the curve), starting from the knots Uc and inserting the midpoint of every knot span whose points miss by more than tol
(at most `maxround` rounds, `maxcp` control points), the end control points at `ends`. Also scored against the source points (xs, ys)
(the section's own stations). Returns (S, report): S with the fine knots and the fitted control points, report = (rounds, dmax over the
dense points, dmax over the source points, number of control points, history of (control points, dmax)).
(A curvature criterion for the insertion was tried on 11 Dec 2026 and removed: against a section whose own interpolant is only C2, with
a trailing-edge curvature singularity, it never converges (204 control points, relative curvature error still 2.4-5.7). Fairness comes
from fit_faired instead.)"""
function fit_refined(x, y, Uc, p; ends=((x[1], y[1]), (x[end], y[end])), tol=1e-5, maxround=12, maxcp=160, xs=x, ys=y, its=8)
    U = collect(Float64, Uc); hist = Tuple{Int,Float64}[]; P = zeros(0, 2); t = Float64[]; dmax = Inf; rounds = 0
    for r in 0:maxround
        rounds = r; n = length(U) - p - 1
        P, t, dmax = fit_points(x, y, U, p; ends, its)
        Q = basis_matrix(U, p, n, t) * P; e = hypot.(Q[:, 1] .- x, Q[:, 2] .- y)
        push!(hist, (n, dmax))
        dmax <= tol && break
        (r == maxround || n >= maxcp) && break
        knots = unique(U); add = Float64[]
        for s in 1:length(knots)-1
            sel = findall(v -> knots[s] <= v < knots[s+1] || (s == length(knots) - 1 && v == knots[end]), t)
            !isempty(sel) && maximum(e[sel]) > tol && push!(add, 0.5 * (knots[s] + knots[s+1]))
        end
        isempty(add) && break
        U = sort(vcat(U, add))
    end
    S = SplineDesign(p, U, P)
    us = point_params(S, xs, ys); Qs = basis_matrix(U, p, ncp(S), us) * P; dsrc = maximum(hypot.(Qs[:, 1] .- xs, Qs[:, 2] .- ys))
    S, (; rounds, dmax, dsrc, ncp=ncp(S), hist)
end

"Fairness energy int |C'''(u)|^2 du of the control points P on the Gram matrix G."
fair_energy(P, G) = dot(P[:, 1], G * P[:, 1]) + dot(P[:, 2], G * P[:, 2])

"Gauss-Legendre (5 points) nodes and weights over the nonzero knot spans of U (degree p): the quadrature of the fairness integrals."
function span_quadrature(U, p)
    xg = (-0.9061798459386640, -0.5384693101056831, 0.0, 0.5384693101056831, 0.9061798459386640)
    wg = (0.2369268850561891, 0.4786286704993665, 0.5688888888888889, 0.4786286704993665, 0.2369268850561891)
    n = length(U) - p - 1; uq = Float64[]; wq = Float64[]
    for s in p+1:n
        a, b = U[s], U[s+1]; b > a || continue
        for g in 1:5; push!(uq, 0.5 * (a + b) + 0.5 * (b - a) * xg[g]); push!(wq, 0.5 * (b - a) * wg[g]); end
    end
    uq, wq
end

"""The minimum-variation residuals (Moreton and Sequin 1992, the geometric fairness of a curve): f_q = sqrt(w_q) (d kappa / ds)(u_q)
|C'(u_q)|^(1/2), so that sum f_q^2 = int (d kappa / ds)^2 ds over the curve, independent of its parametrisation (up to the quadrature);
and their exact Jacobian with respect to the interior control points (columns: x of control points 2..n-1, then y). With
N = x'y'' - y'x'', N' = x'y''' - y'x''', V = x'^2 + y'^2, V' = 2 (x'x'' + y'y''): d kappa / ds = N' / V^2 - 1.5 N V' / V^3. Degree 4 with
simple knots makes C''' continuous, so the integrand is continuous."""
function mvc_residuals(S::SplineDesign, uq, wq)
    p = S.p; n = ncp(S); m = n - 2; Q = length(uq); f = zeros(Q); J = zeros(Q, 2m)
    for q in 1:Q
        D, k = basis_ders(S.U, p, n, uq[q], 3)
        x1 = x2 = x3 = y1 = y2 = y3 = 0.0
        for r in 0:p
            i = k - p + r; x1 += D[2, r+1] * S.P[i, 1]; x2 += D[3, r+1] * S.P[i, 1]; x3 += D[4, r+1] * S.P[i, 1]
            y1 += D[2, r+1] * S.P[i, 2]; y2 += D[3, r+1] * S.P[i, 2]; y3 += D[4, r+1] * S.P[i, 2]
        end
        N = x1 * y2 - y1 * x2; N1 = x1 * y3 - y1 * x3; V = x1^2 + y1^2; V1 = 2 * (x1 * x2 + y1 * y2); sw = sqrt(wq[q])
        a175 = V^-1.75; a275 = V^-2.75; a375 = V^-3.75
        f[q] = sw * (N1 * a175 - 1.5 * N * V1 * a275)
        for r in 0:p
            i = k - p + r; (i == 1 || i == n) && continue; j = i - 1; d1 = D[2, r+1]; d2 = D[3, r+1]; d3 = D[4, r+1]
            dN = d1 * y2 - y1 * d2; dN1 = d1 * y3 - y1 * d3; dV = 2 * x1 * d1; dV1 = 2 * (d1 * x2 + x1 * d2)
            J[q, j] = sw * (dN1 * a175 - 1.75 * N1 * a275 * dV - 1.5 * (dN * V1 + N * dV1) * a275 + 4.125 * N * V1 * a375 * dV)
            dN = x1 * d2 - d1 * x2; dN1 = x1 * d3 - d1 * x3; dV = 2 * y1 * d1; dV1 = 2 * (d1 * y2 + y1 * d2)
            J[q, m+j] = sw * (dN1 * a175 - 1.75 * N1 * a275 * dV - 1.5 * (dN * V1 + N * dV1) * a275 + 4.125 * N * V1 * a375 * dV)
        end
    end
    f, J
end

"""Parameters of the constraint points (xc, yc) on S: point_params (nearest sample within w of the point's chord-length position, then the
foot point), except that an end point that is not the curve's end (`pinned1`/`pinnedn` false) keeps its own foot point instead of being
put at the curve's end parameter (11 Dec 2026, review finding 8)."""
function constraint_params(S::SplineDesign, xc, yc, pinned1::Bool, pinnedn::Bool; w=0.05, m=20001)
    t = point_params(S, xc, yc; w, m)
    (pinned1 && pinnedn) && return t
    us = collect(range(0.0, 1.0; length=m)); Q = basis_matrix(S.U, S.p, ncp(S), us) * S.P; c = polyarc(xc, yc); c ./= c[end]
    for (i, pin) in ((1, pinned1), (length(t), pinnedn))
        pin && continue
        win = findall(v -> abs(v - c[i]) <= w, us); j = win[argmin((Q[win, 1] .- xc[i]) .^ 2 .+ (Q[win, 2] .- yc[i]) .^ 2)]
        t[i] = foot_params(S, xc[i:i], yc[i:i], [us[j]])[1]
    end
    t
end

"""The Hessian of the offset c(P) = n . (C(t*) - X) of the point X = (X1, X2) from the curve S at its foot point t* (t the foot: t* moves
with P), in the interior control points that touch t (z = x of control points 2..n-1, then y). With b = B(t) delta (the motion of the
curve's point), beta = T . b, eta = n . b', |v| = |C'|, nw = n . C'' and the foot's shift dt = -(|v| beta + c eta) / (|v|^2 + c nw):
d^2 c[delta, delta] = -(eta + nw dt) beta / |v| + eta dt (exact; spline_multilevel_test.jl M8 checks it against second differences of
re-projected offsets). Returns (idx, Hc): the indices into z and the symmetric block (empty when only the end control points touch t)."""
function offset_hessian(S::SplineDesign, t, X1, X2)
    p = S.p; n = ncp(S); m = n - 2
    Dl, k = basis_ders(S.U, p, n, t, 1); C = curve_ders(S, t, 2)
    vn = hypot(C[2, 1], C[2, 2]); Tx = C[2, 1] / vn; Ty = C[2, 2] / vn; nxi = -Ty; nyi = Tx
    ci = nxi * (C[1, 1] - X1) + nyi * (C[1, 2] - X2); nw = nxi * C[3, 1] + nyi * C[3, 2]; Dd = vn^2 + ci * nw
    idx = Int[]; at = Float64[]; ae = Float64[]
    for r in 0:p
        j = k - p + r; (j == 1 || j == n) && continue
        push!(idx, j - 1); push!(at, Dl[1, r+1] * Tx); push!(ae, Dl[2, r+1] * nxi)
        push!(idx, m + j - 1); push!(at, Dl[1, r+1] * Ty); push!(ae, Dl[2, r+1] * nyi)
    end
    isempty(idx) && return idx, zeros(0, 0)
    adt = -(vn .* at .+ ci .* ae) ./ Dd
    X = -((ae .+ nw .* adt) * at') ./ vn .+ ae * adt'
    idx, (X .+ X') ./ 2
end

"""The faired fit (lofting practice: the fairest curve that holds the section to stated tolerances). Knots and a first curve: fit_refined
of the fill points (x, y) to refine * tol. Then, on those knots, the minimum of the fairness energy subject to every constraint point
(xc[i], yc[i]) lying within (1 - margin) tolc[i] of the curve: a nonlinear programme, solved by sequential quadratic programming
(qp_ipm.jl, qp_ipm_range with stop = :kkt, the component-wise first-order stop in the original units: 11 Dec 2026, review findings 1, 2
and 4). Each programme: the model of the Lagrangian (hessian = :newton, default: the energy's exact Hessian plus the band constraints'
curvature weighted by the last converged programme's multipliers; :lagrangian: Gauss-Newton plus that curvature; :gn: Gauss-Newton
alone, linear convergence, kept for comparison), made positive definite where it is not by sigma A_act'A_act on the active band rows
(which leaves the programme's solution unchanged while the active set holds); every constraint point's offset along the curve's normal
at its foot point within +-(1 - margin) tolc[i] (linearised); and the curve's point at that parameter moving along the tangent by at
most rho Delta_i, Delta_i = min(slide, sqrt(margin tolc[i] / |kappa_i|)) (a trust region on the reparametrisation; it keeps the
linearisation error of the offsets small but does NOT bound it: the normal also turns and the curvature changes, so the true distances
are measured after every pass, below); and every control-point coordinate moving by at most rho move (a box trust region: it bounds
the step where no row does, as on a lofted nose's stretch between its leading-edge circle and its first ordinates, where the exact
energy's model is not reliable far out; without it the AC75 passes after the first were all rejected, 11 Dec 2026). A rejected step is retried once with a second-order correction (the band rows shifted by the
trial's own nonlinearity; Nocedal and Wright 2006, section 15.6).
energy = :mvc (default): the minimum variation of curvature, int (d kappa / ds)^2 ds (mvc_residuals; geometric), plus a small anchor
mu sum_i (T0_i . (C(t0_i) - C0(t0_i)))^2 that ties the parametrisation to the first curve's (t0 its foot points, T0 its tangents;
mu = anchor x trace(J'J) / trace(A'A)): the geometric energy leaves the tangential slides free, the anchor fixes them without acting on
the shape. energy = :e3: the parametric third-derivative energy int |C'''(u)|^2 du (kept for comparison).
Acceptance (11 Dec 2026, review finding 2): an l1 exact-penalty merit, Phi = phi / phi_0 + nu sum_i max(0, d_i - (1 - margin) tolc_i) /
tolc_i (d_i the true distance of point i from the curve at its renewed foot point; nu at least 1.5 times the largest band multiplier of
the programmes so far, never lowered), a pass accepted when the merit falls by at least eta of the programme's predicted fall (so a
pass that restores feasibility at some cost in energy is accepted), and REFUSED whenever its true largest d_i / tolc_i exceeds ratio_max
(default 1, the tolerance itself; review finding 3; a lower ratio_max, between 1 - margin and 1, exists for the test that reaches the
refusal: second review, 11 Dec 2026); a refused or rejected pass halves rho, an accepted one halves it when the merit fell by less than 1/4 of the
prediction and doubles it (up to 1) when by more than 3/4 (Nocedal and Wright 2006, algorithm 4.1).
Stop (first-order): a converged programme with the full trust region (rho = 1) that moves no constraint point along its normal by more
than steptol of its tolerance and no sample of the curve (nsample uniform in the parameter) by more than steptol tol, and leaves the box
inactive (the tangential part of the step, a reparametrisation held only by the weak anchor, is recorded, not tested): stop =
:converged. When a pass at rho = 1 takes such a step, that pass's own programme (bands (1 - margin) tolc_i) is the test: the state is
then within steptol of a first-order point of the programme as posed. When a pass at rho < 1 takes one, and once more when the loop
ends, the test is the programme at rho = 1 with every band widened to max((1 - margin) tolc_i, the point's current offset), whose step
is non-ascent (the current state is feasible in it), so that a state a restoration left slightly outside its bands is not held for
it. Otherwise :cap (outer passes) or :collapse (rho below rhomin). The report records the stop
reason, the number of programmes not converged, the merit's history and the BLAS thread count.
Continuation (tests): start = (U, P, Pfirst) continues from the control points P on the knots U with the anchor of the first curve
Pfirst (the report's Pfirst); freeze = control-point indices (2..n-1) held fixed. The end control points stay at `ends`. A constraint
end point that is not at `ends` keeps its own foot point (constraint_params).
Returns (S, report): rounds, hist, ncp, refine_dmax, energy_ratio (phi / phi of the first curve), ratio (largest d_i / tolc_i at the
foot points), dmax, dsrc (over the source points xs, ys), outer (the passes), energy, stop, passes, accepted, rejected, refused,
qp_nonconverged, final_step (the first-order step of the last test), nu, mu, hessian, convexified (passes whose model needed it),
soc_tried, soc_accepted, steptol, ratio_max, Pfirst, t (the final foot parameters), threads; each pass of outer records ratio (the accepted
state's, or the trial's) and ratio_trial (the trial's before any second-order correction)."""
function fit_faired(x, y, Uc, p; ends=((x[1], y[1]), (x[end], y[end])), tol=1e-5, refine=0.5, maxround=14, maxcp=240,
                    xc=x, yc=y, tolc=fill(tol, length(xc)), xs=xc, ys=yc, energy=:mvc, outer=600, margin=0.02,
                    slide=2e-3, qptol=1e-9, anchor=1e-6, steptol=1e-3, eta=0.01, rhomin=1e-6, start=nothing, freeze=Int[], qpmaxit=300, hessian=:newton, move=1e-4, nsample=2001, ratio_max=1.0)
    energy in (:mvc, :e3) || error("fit_faired: energy must be :mvc or :e3")
    # degenerate keywords refused up front (second review S3: margin = 0 made zero-width tangential rows and died inside the programme)
    0 < margin < 1 || throw(ArgumentError("fit_faired: margin must lie in (0, 1) (the band is (1 - margin) tolc and the tangential trust region scales with margin); got $margin"))
    tol > 0 && all(>(0), tolc) || throw(ArgumentError("fit_faired: tol and every tolc must be positive"))
    slide > 0 && move > 0 && steptol > 0 && qptol > 0 && 0 < eta < 1 && 0 < rhomin < 1 && outer >= 0 && nsample >= 2 ||
        throw(ArgumentError("fit_faired: slide, move, steptol, qptol must be positive, eta and rhomin in (0, 1), outer >= 0, nsample >= 2"))
    1 - margin < ratio_max <= 1 || throw(ArgumentError("fit_faired: ratio_max must lie in (1 - margin, 1]; got $ratio_max"))
    length(tolc) == length(xc) == length(yc) || throw(ArgumentError("fit_faired: xc, yc and tolc must have the same length"))
    hessian in (:gn, :lagrangian, :newton) || error("fit_faired: hessian must be :gn, :lagrangian or :newton")
    if start === nothing
        S0, r0 = fit_refined(x, y, Uc, p; ends, tol=refine * tol, maxround, maxcp, xs=x, ys=y); P = copy(S0.P)
    else
        S0 = SplineDesign(p, collect(Float64, start.U), collect(Float64, start.Pfirst)); P = collect(Float64, start.P)
        r0 = (; rounds=0, hist=Tuple{Int,Float64}[], dmax=NaN)
        (size(P) == size(S0.P) && P[1, :] == S0.P[1, :] && P[end, :] == S0.P[end, :]) || error("fit_faired: start: P and Pfirst disagree")
    end
    U = S0.U; n = ncp(S0); m = n - 2
    all(j -> 2 <= j <= n - 1, freeze) && allunique(freeze) || error("fit_faired: freeze must hold distinct interior control-point indices")
    pinned1 = hypot(xc[1] - ends[1][1], yc[1] - ends[1][2]) < 1e-14; pinnedn = hypot(xc[end] - ends[2][1], yc[end] - ends[2][2]) < 1e-14
    t0 = constraint_params(S0, xc, yc, pinned1, pinnedn; w=0.05)
    N = length(t0); tb = (1 - margin) .* tolc; hist = NamedTuple[]
    zof(P) = vcat(P[2:n-1, 1], P[2:n-1, 2])
    endterm(B, P, c) = B[:, 1] .* P[1, c] .+ B[:, n] .* P[n, c]
    pin!(t) = (pinned1 && (t[1] = 0.0); pinnedn && (t[end] = 1.0); t)
    # energy-specific parts: the objective, the quadratic model's H and g at the current P (in z), scaled by sc (the model is (phi - c) / sc)
    G = deriv_gram(U, p, 3); Gi = G[2:n-1, 2:n-1]; gsc = maximum(abs, Gi)
    uq, wq = span_quadrature(U, p)
    B0 = basis_matrix(U, p, n, t0); C0 = B0 * S0.P; T0x = zeros(N); T0y = zeros(N)
    for i in 1:N
        C = curve_ders(S0, t0[i], 1); h = hypot(C[2, 1], C[2, 2]); T0x[i] = C[2, 1] / h; T0y[i] = C[2, 2] / h
    end
    B0i = B0[:, 2:n-1]; Aa = hcat(spdiagm(0 => T0x) * B0i, spdiagm(0 => T0y) * B0i)
    ac = T0x .* (endterm(B0, S0.P, 1) .- C0[:, 1]) .+ T0y .* (endterm(B0, S0.P, 2) .- C0[:, 2])        # anchor a(z) = Aa z + ac
    f0, J0 = mvc_residuals(S0, uq, wq); mu = anchor * sum(abs2, J0) / max(sum(abs2, Aa), 1e-300)
    phi(P) = energy == :mvc ? (sum(abs2, mvc_residuals(SplineDesign(p, U, P), uq, wq)[1]) + mu * sum(abs2, Aa * zof(P) .+ ac)) : fair_energy(P, G)
    # the energy's model at P: its gradient and Hessian in z (:mvc: Gauss-Newton, J'J and the anchor; :e3: exact)
    function model(P)
        zk = zof(P)
        if energy == :mvc
            f, J = mvc_residuals(SplineDesign(p, U, P), uq, wq)
            return 2 .* (J' * f .+ mu .* (Aa' * (Aa * zk .+ ac))), 2 .* (J' * J .+ mu .* Matrix(Aa' * Aa))
        end
        Hm = zeros(2m, 2m); Hm[1:m, 1:m] .= 2 .* Gi; Hm[m+1:end, m+1:end] .= 2 .* Gi
        Hm * zk .+ vcat(2 .* (G[2:n-1, 1] .* P[1, 1] .+ G[2:n-1, n] .* P[n, 1]), 2 .* (G[2:n-1, 1] .* P[1, 2] .+ G[2:n-1, n] .* P[n, 2])), Hm
    end
    # (hessian = :newton) the Hessian of the energy itself, J'J plus the residuals' own curvature sum f_q Hess(f_q), by central differences
    # (step 1e-7) of its exact gradient 2 (J'f + mu Aa'(Aa z + ac)): the minimum-variation residuals are large at the optimum, so Gauss-Newton
    # alone converges linearly (NACA 0012: the exact Hessian has eigenvalues down to -4e9 against 3e13, Gauss-Newton none below 0)
    function newton_hessian(P)
        zk = zof(P); hs = 1e-7; Hn = zeros(2m, 2m)
        function gr(z)
            Q = copy(P); Q[2:n-1, 1] = z[1:m]; Q[2:n-1, 2] = z[m+1:end]; f, J = mvc_residuals(SplineDesign(p, U, Q), uq, wq)
            2 .* (J' * f .+ mu .* (Aa' * (Aa * z .+ ac)))
        end
        for j in 1:2m
            zp = copy(zk); zp[j] += hs; zm = copy(zk); zm[j] -= hs; Hn[:, j] = (gr(zp) .- gr(zm)) ./ (2hs)
        end
        (Hn .+ Hn') ./ 2
    end
    # (hessian = :lagrangian or :newton) the constraints' curvature: sum_i lamc_i (Hessian of c_i), c_i(z) = n . (C(t_i*) - X_i) the offset
    # of point i at its foot t_i* (offset_hessian), lamc_i the last converged programme's multiplier of row i in energy units. Without it the
    # programmes miss the curvature of the band constraints and the passes converge linearly (NACA 0012, 11 Dec 2026: 600 passes, the
    # first-order step still falling by 0.5 % a pass).
    function lag_curvature(P, t, lamc)
        W = zeros(2m, 2m); S = SplineDesign(p, U, P)
        for i in 1:N
            lamc[i] == 0 && continue
            iv, Hc = offset_hessian(S, t[i], xc[i], yc[i]); isempty(iv) && continue
            W[iv, iv] .+= lamc[i] .* Hc
        end
        W
    end
    # the true distances at renewed foot points
    function feet(P, t)
        tn = pin!(foot_params(SplineDesign(p, U, P), xc, yc, t)); Q = basis_matrix(U, p, n, tn) * P
        tn, hypot.(Q[:, 1] .- xc, Q[:, 2] .- yc)
    end
    viol(d) = sum(max.(d .- tb, 0.0) ./ tolc)
    # frozen control points (freeze): their coordinates are eliminated from the programmes (fixed at the current values; rows left with no
    # free coordinate are constant and dropped; the multipliers are returned on the full rows, zero on the dropped ones). (Equality rows
    # z_j = zk_j instead made the programmes degenerate beside the box rows on the same coordinates: test F2, 11 Dec 2026.)
    cols = vcat(freeze .- 1, m .+ (freeze .- 1)); fz = setdiff(1:2m, cols)
    function qpsolve(H, g, A, lo, hi, zk, z0)
        isempty(cols) && return qp_ipm_range(H, g, A, lo, hi; tol=qptol, maxit=qpmaxit, z0, stop=:kkt)
        Af = A[:, fz]; sh = A[:, cols] * zk[cols]; keep = [i for i in 1:size(Af, 1) if any(!iszero, view(Af, i, :))]
        zr, rr = qp_ipm_range(H[fz, fz], g[fz] .+ H[fz, cols] * zk[cols], Af[keep, :], lo[keep] .- sh[keep], hi[keep] .- sh[keep];
                              tol=qptol, maxit=qpmaxit, z0=z0[fz], stop=:kkt)
        z = copy(zk); z[fz] = zr; llo = zeros(size(A, 1)); lhi = zeros(size(A, 1)); llo[keep] = rr.lam_lo; lhi[keep] = rr.lam_hi
        z, merge(rr, (; lam_lo=llo, lam_hi=lhi))
    end
    E0 = phi(start === nothing ? P : S0.P)
    t = start === nothing ? copy(t0) : pin!(foot_params(SplineDesign(p, U, P), xc, yc, t0))
    t, d = feet(P, t); Ecur = phi(P); vcur = viol(d)
    # the shape's samples for the step measure: uniform in the parameter, so that a stretch with no constraint point (a lofted nose's
    # gap between its leading-edge circle and its first ordinates) is measured too; their tolerance is tol
    us_s = collect(range(0.0, 1.0; length=nsample)); Bs = basis_matrix(U, p, n, us_s)[:, 2:n-1]
    nu = 0.0; rho = 1.0; stop = :cap; nqpfail = 0; nrej = 0; nref = 0; nacc = 0; final_step = NaN; lamc = zeros(N); nclip = 0; nsoc = 0; nsocok = 0
    # the programme of a pass at (P, t) with trust radius rho: its rows, its model and its solution
    function programme(P, t, rho; widen=false)
        S = SplineDesign(p, U, P); nx = zeros(N); ny = zeros(N); kap = zeros(N)
        for i in 1:N
            C = curve_ders(S, t[i], 2); h = hypot(C[2, 1], C[2, 2]); nx[i] = -C[2, 2] / h; ny[i] = C[2, 1] / h
            kap[i] = (C[2, 1] * C[3, 2] - C[2, 2] * C[3, 1]) / h^3
        end
        B = basis_matrix(U, p, n, t); Bi = B[:, 2:n-1]
        Rn = hcat(spdiagm(0 => nx) * Bi, spdiagm(0 => ny) * Bi); Rt = hcat(spdiagm(0 => ny) * Bi, spdiagm(0 => -nx) * Bi)   # tangent (ny, -nx)
        on = nx .* (xc .- endterm(B, P, 1)) .+ ny .* (yc .- endterm(B, P, 2))
        zk = zof(P); tk = Rt * zk
        D = rho .* min.(slide, sqrt.(margin .* tolc ./ max.(abs.(kap), 1e-12)))
        live = [any(!iszero, view(Bi, i, :)) for i in 1:N]                 # the pinned ends' rows are identically zero
        nl = count(live)
        bw = widen ? max.(tb, abs.(Rn * zk .- on)) : tb                   # (the first-order test) bands widened to the current offsets
        # rows: the bands (nl), the tangential trust region (nl), and the box trust region on every control-point move (2m: rho move; it
        # bounds the step where no row does, e.g. a stretch with no constraint point, where an indefinite energy's model is unreliable)
        A = vcat(Rn[live, :], Rt[live, :], sparse(1.0I, 2m, 2m))
        lo = vcat(on[live] .- bw[live], tk[live] .- D[live], zk .- rho * move); hi = vcat(on[live] .+ bw[live], tk[live] .+ D[live], zk .+ rho * move)
        gphi, Hphi = model(P)
        hessian === :newton && energy == :mvc && (Hphi = newton_hessian(P))
        if hessian !== :gn && any(!iszero, lamc)
            Hphi = Hphi .+ lag_curvature(P, t, lamc)
        end
        if hessian !== :gn && !issuccess(cholesky(Symmetric(Hphi); check=false))
            # convexified on the active rows: + sigma A_act'A_act (A_act the band rows with a multiplier; unchanged programme solution while
            # the active set holds, and positive definite for sigma large enough when the Hessian is positive definite on their null space),
            # sigma from 1e-10 of the Hessian's scale up by tens; failing that, eigenvalues below 1e-8 of the largest raised to it (a floor of
            # 1e-12 left programmes so ill-conditioned that a restart's first one, with no multipliers yet, did not converge: test F2)
            nclip += 1; act = findall(i -> live[i] && lamc[i] != 0, 1:N); okc = false
            if !isempty(act)
                Ra = hcat(spdiagm(0 => nx[act]) * Bi[act, :], spdiagm(0 => ny[act]) * Bi[act, :]); AtA = Matrix(Ra' * Ra)
                sg = 1e-10 * maximum(abs, Hphi) / max(maximum(abs, AtA), 1e-300)
                for _ in 1:16
                    W2 = Hphi .+ sg .* AtA
                    if issuccess(cholesky(Symmetric(W2); check=false)); Hphi = W2; okc = true; break; end
                    sg *= 10
                end
            end
            if !okc
                Ev = eigen(Symmetric(Hphi)); fl = 1e-8 * maximum(abs, Ev.values)
                Hphi = Ev.vectors * Diagonal(max.(Ev.values, fl)) * Ev.vectors'; Hphi = (Hphi + Hphi') / 2
            end
        end
        sc = maximum(abs, Hphi); H = Hphi ./ sc; g = (gphi .- Hphi * zk) ./ sc
        z, r = qpsolve(H, g, A, lo, hi, zk, zk)
        r.converged || (nqpfail += 1)
        # the step's size: the change of shape, the normal motion at every constraint point over its tolerance and at nsample uniform
        # samples of the curve over tol (first order; the tangential part, a reparametrisation held only by the weak anchor, is recorded as
        # step_t)
        dz = z .- zk
        nxs = zeros(nsample); nys = zeros(nsample)
        for k in 1:nsample
            C = curve_ders(S, us_s[k], 1); h = hypot(C[2, 1], C[2, 2]); nxs[k] = -C[2, 2] / h; nys[k] = C[2, 1] / h
        end
        steps = maximum(abs.(nxs .* (Bs * dz[1:m]) .+ nys .* (Bs * dz[m+1:end]))) / tol
        fall = sc * ((0.5 * dot(zk, H * zk) + dot(g, zk)) - (0.5 * dot(z, H * z) + dot(g, z))) / E0   # the model's fall (relative to phi_0)
        (; z, r, A, lo, hi, H, g, sc, on, zk, live, nl, step=max(maximum(abs.(Rn * dz) ./ tolc), steps), step_t=maximum(abs.(Rt * dz) ./ tolc), dP=maximum(abs, dz), fall)
    end
    # the first-order test (review test F1): the programme from (P, t) with the full trust region and every band widened to max(tb, the
    # point's current offset) converges, moves no constraint point or sample of the curve along its normal by more than steptol of its
    # tolerance, and leaves the box trust region inactive (a non-ascent step: the current point is feasible in it)
    firstorder(P, t) = (Q1 = programme(P, t, 1.0; widen=true); (Q1.r.converged && Q1.step <= steptol && Q1.dP < 0.5move, Q1))
    function stophist!(Q1, pass)
        push!(hist, (; pass, rho=1.0, step=Q1.step, step_t=Q1.step_t, dP=Q1.dP, ratio=maximum(d ./ tolc), ratio_trial=maximum(d ./ tolc), energy=Ecur / E0, ared=0.0, pred=Q1.fall, nu,
                     qp_iterations=Q1.r.iterations, qp_converged=Q1.r.converged, qp_merit=Q1.r.merit, accepted=false, refused=false, firstorder=true, soc=false))
    end
    for pass in 1:outer
        Q = programme(P, t, rho); z, r, A, lo, hi, H, g, sc, on, zk, live, nl = Q.z, Q.r, Q.A, Q.lo, Q.hi, Q.H, Q.g, Q.sc, Q.on, Q.zk, Q.live, Q.nl
        step, step_t = Q.step, Q.step_t
        if r.converged && step <= steptol && Q.dP < 0.5rho * move              # negligible: at rho = 1 this programme is the test (bands tb),
            fo, Q1 = rho == 1.0 ? (true, Q) : firstorder(P, t)                 # else the widened programme at rho = 1 decides
            if fo
                stop = :converged; final_step = Q1.step; stophist!(Q1, pass); break
            end
        end
        # the merit's prediction: the model's fall plus nu times the linearised violation's fall
        lamb = (r.lam_lo[1:nl] .+ r.lam_hi[1:nl]) .* sc .* tolc[live] ./ E0
        r.converged && (lamc .= 0.0; lamc[live] .= (r.lam_hi[1:nl] .- r.lam_lo[1:nl]) .* sc)   # the band rows' multipliers in energy units
        nu = max(nu, 1.5 * maximum(lamb; init=0.0), 1e-3)
        qk = 0.5 * dot(zk, H * zk) + dot(g, zk); qz = 0.5 * dot(z, H * z) + dot(g, z)
        vlin = sum(max.(abs.(A[1:nl, :] * z .- on[live]) .- tb[live], 0.0) ./ tolc[live])
        pred = sc * (qk - qz) / E0 + nu * (vcur - vlin)
        Pn = copy(P); Pn[2:n-1, 1] = z[1:m]; Pn[2:n-1, 2] = z[m+1:end]
        En = phi(Pn); tn, dn = feet(Pn, t); vn = viol(dn); ratio_n = maximum(dn ./ tolc)
        ared = (Ecur - En) / E0 + nu * (vcur - vn)
        ratio_trial = ratio_n; refused = ratio_n > ratio_max; ok = !refused && pred > 0 && ared >= eta * pred; socd = false
        if !ok && pred > 0
            # second-order correction (Nocedal and Wright, section 15.6): the same programme with the band rows shifted by the trial's own
            # nonlinearity (its true offsets at its renewed feet minus their linearisation), so that a step whose restoration of the bands is
            # undone at second order (the tangential slides along a curved outline) is not rejected for it; judged by the same prediction
            Sn = SplineDesign(p, U, Pn); li = findall(live); cn = zeros(nl)
            for (q, i) in enumerate(li)
                C = curve_ders(Sn, tn[i], 1); h = hypot(C[2, 1], C[2, 2]); cn[q] = (-C[2, 2] / h) * (C[1, 1] - xc[i]) + (C[2, 1] / h) * (C[1, 2] - yc[i])
            end
            e2 = cn .- (A[1:nl, :] * z .- on[live]); lo2 = copy(lo); hi2 = copy(hi); lo2[1:nl] .-= e2; hi2[1:nl] .-= e2
            z2, r2 = qpsolve(H, g, A, lo2, hi2, zk, z); nsoc += 1
            r2.converged || (nqpfail += 1)
            P2 = copy(P); P2[2:n-1, 1] = z2[1:m]; P2[2:n-1, 2] = z2[m+1:end]
            E2 = phi(P2); t2, d2 = feet(P2, t); v2 = viol(d2); ratio2 = maximum(d2 ./ tolc); ared2 = (Ecur - E2) / E0 + nu * (vcur - v2)
            if ratio2 <= ratio_max && ared2 >= eta * pred
                Pn, tn, dn, En, vn, ratio_n, ared = P2, t2, d2, E2, v2, ratio2, ared2; refused = false; ok = true; socd = true; nsocok += 1
            end
        end
        push!(hist, (; pass, rho, step, step_t, dP=Q.dP, ratio=ratio_n, ratio_trial, energy=En / E0, ared, pred, nu, qp_iterations=r.iterations,
                     qp_converged=r.converged, qp_merit=r.merit, accepted=ok, refused, firstorder=false, soc=socd))
        if ok
            # the trust radius by the agreement of the merit's fall with the prediction (Nocedal and Wright 2006, algorithm 4.1): halved on a
            # poor agreement (below 1/4), doubled up to 1 on a good one (above 3/4)
            P, t, d, Ecur, vcur = Pn, tn, dn, En, vn; nacc += 1; ag = ared / pred
            rho = ag < 0.25 ? rho / 2 : (ag > 0.75 ? min(1.0, 2rho) : rho)
            rho < rhomin && (stop = :collapse; break)
        else
            nrej += 1; nref += refused; rho /= 2
            rho < rhomin && (stop = :collapse; break)
        end
    end
    if stop !== :converged                                                   # the loop ended on the cap or a collapse: the first-order test decides
        fo, Q1 = firstorder(P, t); stophist!(Q1, length(hist) + 1)
        fo && (stop = :converged); final_step = Q1.step
    end
    S = SplineDesign(p, U, P)
    us = constraint_params(S, xs, ys, hypot(xs[1] - ends[1][1], ys[1] - ends[1][2]) < 1e-14, hypot(xs[end] - ends[2][1], ys[end] - ends[2][2]) < 1e-14; w=0.05)
    Qs = basis_matrix(U, p, n, us) * P; dsrc = maximum(hypot.(Qs[:, 1] .- xs, Qs[:, 2] .- ys))
    S, (; rounds=r0.rounds, hist=r0.hist, ncp=n, refine_dmax=r0.dmax, energy_ratio=Ecur / E0, ratio=maximum(d ./ tolc), dmax=maximum(d), dsrc,
        outer=hist, energy, hessian, convexified=nclip, soc_tried=nsoc, soc_accepted=nsocok, stop, passes=length(hist), accepted=nacc, rejected=nrej, refused=nref, qp_nonconverged=nqpfail, final_step, nu, mu,
        steptol, ratio_max, Pfirst=copy(S0.P), t=copy(t), threads=BLAS.get_num_threads())
end

"The two-level design: the base curve Sf (fine knots), the design knots Uc, the refinement matrix T (nf x nc), the design directions E (nc x 2,
zero rows at the two fixed trailing-edge ends) and the free design indices."
struct MultiLevel
    Sf::SplineDesign
    Uc::Vector{Float64}
    T::Matrix{Float64}
    E::Matrix{Float64}
    free::Vector{Int}
end
ncp_design(ml::MultiLevel) = length(ml.Uc) - ml.Sf.p - 1

"The base's outward unit normals at the design control points' Greville abscissae (the transonic form's design_directions on the base)."
function ml_directions(Sf::SplineDesign, Uc)
    p = Sf.p; nc = length(Uc) - p - 1; E = zeros(nc, 2)
    for j in 2:nc-1
        xi = sum(Uc[j+1:j+p]) / p; C = curve_ders(Sf, xi, 1); h = hypot(C[2, 1], C[2, 2])
        E[j, 1] = -C[2, 2] / h; E[j, 2] = C[2, 1] / h
    end
    E
end
ml_build(Sf::SplineDesign, Uc) = (T = refine_matrix(Sf.p, Uc, Sf.U); MultiLevel(Sf, collect(Float64, Uc), T, ml_directions(Sf, Uc), collect(2:length(Uc)-Sf.p-2)))

"Fine control points of the design z (z: one value per design control point, the ends' values ignored; chords per unit)."
ml_P(ml::MultiLevel, z) = ml.Sf.P .+ ml.T * (z .* ml.E)
"The design curve of z: one B-spline on the fine knots (node parameters and basis matrix of the base kept)."
ml_curve(ml::MultiLevel, z) = with_P(ml.Sf, ml_P(ml, z))
"Node displacement fields of the design variables at the base's node parameters: column j = N_j^c(u_i) E_j (x and y), exact."
function ml_fields(ml::MultiLevel, u)
    Bc = basis_matrix(ml.Uc, ml.Sf.p, ncp_design(ml), u)
    [(Vector(Bc[:, j]) .* ml.E[j, 1], Vector(Bc[:, j]) .* ml.E[j, 2]) for j in ml.free]
end
"""Derivatives of the curvature at the fixed parameter u of the design curve of z with respect to the design variables (length nc):
d kappa / d z_j = sum_i (d kappa / d P_i moved along E_j's image) through T (spline_core's spline_kappa_grad generalised)."""
function ml_kappa_grad(ml::MultiLevel, z, u)
    S = ml_curve(ml, z); n = ncp(S); D, k = basis_ders(S.U, S.p, n, u, 2)
    C = curve_ders(S, u, 2); xp, yp, xpp, ypp = C[2, 1], C[2, 2], C[3, 1], C[3, 2]
    Nn = xp * ypp - yp * xpp; V = xp^2 + yp^2
    gx = zeros(n); gy = zeros(n)                                                  # d kappa / d Px_i, d kappa / d Py_i
    for r in 0:S.p
        i = k - S.p + r; d1 = D[2, r+1]; d2 = D[3, r+1]
        # kappa = -(xp ypp - yp xpp) / V^1.5; xp, xpp depend on Px_i through d1, d2; yp, ypp on Py_i
        dN_dPx = d1 * ypp - yp * d2; dN_dPy = xp * d2 - d1 * xpp
        dV_dPx = 2xp * d1; dV_dPy = 2yp * d1
        gx[i] = -dN_dPx / V^1.5 + 1.5 * Nn * dV_dPx / V^2.5
        gy[i] = -dN_dPy / V^1.5 + 1.5 * Nn * dV_dPy / V^2.5
    end
    (ml.T' * gx) .* ml.E[:, 1] .+ (ml.T' * gy) .* ml.E[:, 2]
end

"The serialisable definition (the one format every solver reads): the base curve, the design knots, the fit's record."
ml_definition(ml::MultiLevel; meta...) = (; spline=(p=ml.Sf.p, U=copy(ml.Sf.U), P=copy(ml.Sf.P)), design=(Uc=copy(ml.Uc), free=copy(ml.free)), meta...)
"""The two-level design from a definition (a plain spline definition without `design` gives the one-level form: Uc = U). A stored free list
is honoured (11 Dec 2026, review finding 6: it was ignored, every interior design control point made free): it must be a sorted list of
distinct interior design indices (2 .. nc-1), else the definition is refused."""
function ml_from_definition(d)
    Sf = SplineDesign(d.spline.p, collect(Float64, d.spline.U), collect(Float64, d.spline.P))
    Uc = hasproperty(d, :design) ? collect(Float64, d.design.Uc) : copy(Sf.U)
    ml = ml_build(Sf, Uc)
    (hasproperty(d, :design) && hasproperty(d.design, :free)) || return ml
    fr = collect(Int, d.design.free); fr == ml.free && return ml
    (issorted(fr) && allunique(fr) && all(j -> 2 <= j <= ncp_design(ml) - 1, fr)) ||
        error("ml_from_definition: the stored free list $(fr) is not a sorted list of distinct interior design indices 2..$(ncp_design(ml) - 1)")
    MultiLevel(ml.Sf, ml.Uc, ml.T, ml.E, fr)
end
