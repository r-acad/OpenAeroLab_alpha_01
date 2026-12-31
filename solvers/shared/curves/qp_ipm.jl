# Convex quadratic programme by a primal-dual interior-point method (Mehrotra predictor-corrector), dense normal equations
# (11 Dec 2026, lead; for the constrained fairing of airfoil definitions: spline_multilevel.jl fit_faired, naca66mod_section.jl).
#   qp_ipm(H, g, A, b; Aeq, beq)              minimise 1/2 z'Hz + g'z   subject to   A z <= b   and   Aeq z = beq
#   qp_ipm_range(H, g, A, lo, hi; Aeq, beq)   the same with two-sided rows lo <= A z <= hi (either side may be infinite)
# H symmetric positive semidefinite (positive definite on the null space of Aeq), A may be sparse. Returns (z, report) with the
# multipliers, the iteration count and the final residuals. Pure Julia, no globals. Test: qp_ipm_test.jl beside it.
# Revised 11 Dec 2026 after the first fairing runs: (1) the problem is solved in increments from z0, every two-sided row scaled by
# its half-width and every one-sided row by its largest entry, the objective by the size of H, so that the bands of 1e-7 chord on
# coordinates of order 1 are as well posed as any other; (2) the stop is on the residuals and the relative complementarity, or on
# stagnation (no improvement of the merit in 12 iterations), never on a small complementarity alone (the first version stopped there
# after 7 iterations with the iterate still 300 times outside its band); (3) the scaled duals start at the size of the gradient;
# (4) a non-finite direction or a failed factorisation ends the run with the best iterate instead of a NaN.
# Revised 11 Dec 2026 after the independent review (_records/2026-12-11_one_geometry/REVIEW_FAIRING_QP_SPLINEFROM.md, findings 4 and 5):
# (5) stop = :kkt (opt-in keyword; the default :legacy is the method above, unchanged): the variables scaled by the square roots of
# H's diagonal (Jacobi), and the stop measured in the ORIGINAL units, component by component and independently of z0: the iterate
# (z, lam') is accepted when it is an exact KKT point of a problem whose data differ component-wise by at most tol (stationarity
# |r_i| <= tol (|g_i| + (|H||z|)_i + (|A|'|lam'|)_i + (|Aeq|'|nu|)_i); every row within tol of its own scale, the half-width of a two-sided
# row or |A_k||z| + |b_k| of a one-sided one; a multiplier is kept (lam') only on a row within tol of its bound, otherwise it counts as a
# stationarity error). Each iteration also tries an active-set polish (the equality-constrained QP on the rows the iterate takes as
# active, regularised and refined, then up to 3 primal-dual active-set corrections), accepted only through the same test. The legacy
# stop (relative to the largest gradient entry and to quantities that grow with the distance of z0 from the solution) left components
# whose Hessian diagonal is 1e-8 of the largest unresolved (the aft body of the AC75 fairing) and reported convergence from far starts
# at wrong points. (6) The failed-Cholesky fallback `lu(K .+ c * I)` broadcast over UniformScaling and threw; it is now a Cholesky of
# K + delta I (delta raised 100-fold from 1e-14 of the largest diagonal entry up to 1e-6 of it), and a run whose regularised factor
# also fails ends with the best iterate, converged = false (both stops). Callers of the default stop are bitwise unchanged wherever
# the old file returned (qp_ipm_legacy_identity.jl checks this, bitwise, against the file before the revision).
using LinearAlgebra, SparseArrays

"""qp_ipm(H, g, A, b; Aeq, beq, tol=1e-9, maxit=100, z0=nothing, stop=:legacy): minimise 1/2 z'Hz + g'z with A z <= b, Aeq z = beq. The
report's `lam` are the multipliers of A z <= b (stationarity H z + g + A'lam + Aeq'nu = 0); `converged` = the scaled merit (largest of the
relative dual, primal and equality residuals and the relative complementarity) at most tol (stop = :legacy), or the component-wise
backward error in the original units at most tol (stop = :kkt; see qp_ipm_range)."""
function qp_ipm(H::AbstractMatrix, g::AbstractVector, A::AbstractMatrix, b::AbstractVector;
                Aeq::AbstractMatrix=zeros(0, length(g)), beq::AbstractVector=zeros(0), tol=1e-9, maxit=100, z0=nothing, stop::Symbol=:legacy)
    z, r = qp_ipm_range(H, g, A, fill(-Inf, size(A, 1)), collect(Float64, b); Aeq, beq, tol, maxit, z0, stop)
    z, merge(r, (; lam=r.lam_hi))
end

"""qp_ipm_range(H, g, A, lo, hi; Aeq, beq, tol=1e-9, maxit=100, z0=nothing, stop=:legacy): minimise 1/2 z'Hz + g'z with lo <= A z <= hi
(rows with lo == hi belong in Aeq and are refused), Aeq z = beq. Stationarity H z + g - A'lam_lo + A'lam_hi + Aeq'nu = 0. z0, when given,
is the start and the origin of the increments (it need not be feasible). stop = :legacy (default, unchanged since the first fairing
runs) or :kkt (11 Dec 2026: Jacobi-scaled variables, component-wise KKT test in the original units independent of z0, active-set
polish; the geometry callers fit_faired and thickness_fair use it)."""
function qp_ipm_range(H::AbstractMatrix, g::AbstractVector, A::AbstractMatrix, lo::AbstractVector, hi::AbstractVector;
                      Aeq::AbstractMatrix=zeros(0, length(g)), beq::AbstractVector=zeros(0), tol=1e-9, maxit=100, z0=nothing, stop::Symbol=:legacy)
    stop === :kkt && return qp_ipm_range_kkt(H, g, A, lo, hi; Aeq, beq, tol, maxit, z0)
    stop === :legacy || error("qp_ipm: stop must be :legacy or :kkt")
    n = length(g); m0 = size(A, 1); me = size(Aeq, 1)
    (size(H) == (n, n) && size(A, 2) == n && length(lo) == m0 && length(hi) == m0 && size(Aeq, 2) == n && length(beq) == me) ||
        error("qp_ipm: inconsistent sizes")
    all(i -> !(lo[i] > hi[i]), 1:m0) || error("qp_ipm: a row with lo > hi")
    any(i -> isfinite(lo[i]) && lo[i] == hi[i], 1:m0) && error("qp_ipm: a row with lo == hi (put it in Aeq)")
    Hd = Matrix(Symmetric(Matrix{Float64}(H))); As0 = sparse(Matrix{Float64}(A)); Ae0 = Matrix{Float64}(Aeq)
    zc = z0 === nothing ? zeros(n) : collect(Float64, z0)
    gd = g .+ Hd * zc; w0 = As0 * zc; hl = lo .- w0; hu = hi .- w0                     # increments delta = z - zc
    rowinf = zeros(m0); I0, J0, V0 = findnz(As0); for k in eachindex(V0); rowinf[I0[k]] = max(rowinf[I0[k]], abs(V0[k])); end
    rs = [isfinite(lo[i]) && isfinite(hi[i]) ? 2 / (hi[i] - lo[i]) : (rowinf[i] > 0 ? 1 / rowinf[i] : 1.0) for i in 1:m0]
    iu = findall(isfinite, hu); il = findall(isfinite, hl)
    Ast = vcat(spdiagm(0 => rs[iu]) * As0[iu, :], -(spdiagm(0 => rs[il]) * As0[il, :])); bst = vcat(rs[iu] .* hu[iu], -(rs[il] .* hl[il]))
    m = length(bst)
    re_s = [let v = maximum(abs, view(Ae0, i, :); init=0.0); v > 0 ? 1 / v : 1.0 end for i in 1:me]
    Aes = Diagonal(re_s) * Ae0; bes = re_s .* (beq .- Ae0 * zc)
    hn = norm(Hd, Inf); so = hn > 0 ? 1 / hn : 1 / max(norm(gd, Inf), 1.0)
    Hs = so .* Hd; gs = so .* gd
    d = zeros(n); s = max.(bst, 1.0); nu = zeros(me)
    cs = m > 0 ? maximum(vec(sum(abs.(Ast); dims=1))) : 0.0; lam0 = m > 0 ? max(norm(gs, Inf), 1e-8) / max(cs, 1e-300) : 1.0; lam = fill(lam0, m)
    sg = 1 + norm(gs, Inf); sb = 1 + (m > 0 ? norm(bst, Inf) : 0.0); se = 1 + (me > 0 ? norm(bes, Inf) : 0.0)
    rd = similar(gs); rp = similar(bst); re = zeros(me); it = 0
    best = (merit=Inf, d=copy(d), lam=copy(lam), nu=copy(nu), mu=Inf, rd=Inf, rp=Inf, re=Inf, it=0)
    stepmax(v, dv) = (a = 1.0; for i in eachindex(v); dv[i] < 0 && (a = min(a, -v[i] / dv[i])); end; a)
    for k in 1:maxit
        it = k
        rd = Hs * d .+ gs .+ Ast' * lam .+ (me > 0 ? Aes' * nu : 0.0)
        rp = Ast * d .+ s .- bst
        re = me > 0 ? Aes * d .- bes : zeros(0)
        f = 0.5 * dot(d, Hs * d) + dot(gs, d)
        mu = m > 0 ? dot(s, lam) / m : 0.0
        nrd = norm(rd, Inf) / sg; nrp = m > 0 ? norm(rp, Inf) / sb : 0.0; nre = me > 0 ? norm(re, Inf) / se : 0.0
        ncomp = m > 0 ? dot(s, lam) / (1 + abs(f)) : 0.0
        merit = max(nrd, nrp, nre, ncomp)
        isfinite(merit) || break
        merit < best.merit && (best = (merit=merit, d=copy(d), lam=copy(lam), nu=copy(nu), mu=mu, rd=nrd, rp=nrp, re=nre, it=k))
        merit <= tol && break
        k - best.it >= 12 && break                                                # stagnation (round-off): further steps only add noise
        Dg = clamp.(lam ./ s, 0.0, 1e20)
        K = Hs .+ Matrix(Ast' * spdiagm(0 => Dg) * Ast)
        all(isfinite, K) || break
        F = if me > 0
            lu([K Aes'; Aes zeros(me, me)]; check=false)
        else
            C = cholesky(Symmetric(K); check=false)
            issuccess(C) ? C : qp_regchol(K)                                     # (11 Dec 2026, review finding 5: was lu(K .+ c * I), which threw)
        end
        issuccess(F) || break
        function solve(rc)
            rhs = -rd .- Ast' * ((rc .+ lam .* rp) ./ s)
            sol = F \ (me > 0 ? vcat(rhs, -re) : rhs)
            dz = sol[1:n]; dnu = me > 0 ? sol[n+1:end] : zeros(0)
            ds = -rp .- Ast * dz; dl = (rc .- lam .* ds) ./ s
            dz, dnu, ds, dl
        end
        dz, dnu, ds, dl = solve(-lam .* s)                                       # affine (predictor) direction
        a_aff = min(stepmax(s, ds), stepmax(lam, dl))
        mu_aff = m > 0 ? dot(s .+ a_aff .* ds, lam .+ a_aff .* dl) / m : 0.0
        sigma = m > 0 ? clamp((mu_aff / mu)^3, 0.0, 1.0) : 0.0
        dz, dnu, ds, dl = solve(-lam .* s .- ds .* dl .+ sigma * mu)             # corrected direction
        (all(isfinite, dz) && all(isfinite, ds) && all(isfinite, dl)) || break
        a = m > 0 ? min(1.0, 0.995 * min(stepmax(s, ds), stepmax(lam, dl))) : 1.0
        d .+= a .* dz; s .+= a .* ds; lam .+= a .* dl; me > 0 && (nu .+= a .* dnu)
        s .= max.(s, 1e-200); lam .= max.(lam, 1e-200)
    end
    z = zc .+ best.d
    lhi = zeros(m0); llo = zeros(m0); nu_o = best.nu .* re_s ./ so
    for (q, i) in enumerate(iu); lhi[i] = best.lam[q] * rs[i] / so; end
    for (q, i) in enumerate(il); llo[i] = best.lam[length(iu)+q] * rs[i] / so; end
    lmax = max(maximum(lhi; init=0.0), maximum(llo; init=0.0))
    z, (; converged=best.merit <= tol, merit=best.merit, iterations=it, best_iteration=best.it, lam_lo=llo, lam_hi=lhi, nu=nu_o, mu=best.mu,
        rdual=best.rd, rprimal=best.rp, req=best.re, active=count(>(1e-6 * max(lmax, 1e-300)), vcat(lhi, llo)))
end

"""(11 Dec 2026, review finding 5) Cholesky factor of K + delta I, delta = 1e-14, 1e-12, ..., 1e-6 times max(1, largest |diagonal entry|):
the first that succeeds, else the last failed one (the caller then ends the run with its best iterate). K + delta I is a valid
regularised normal matrix (an inexact Newton step; the residuals are recomputed from scratch each iteration and the stop is on them);
an indefinite K (a non-convex problem) stays refused."""
function qp_regchol(K::AbstractMatrix)
    dmax = max(1.0, maximum(abs, diag(K)))
    C = cholesky(Symmetric(K); check=false)
    for e in (1e-14, 1e-12, 1e-10, 1e-8, 1e-6)
        C = cholesky(Symmetric(K + (e * dmax) * I); check=false)
        issuccess(C) && return C
    end
    C
end

"""qp_kkt_merit(H, g, A, lo, hi, z, lam_lo, lam_hi; Aeq, beq, nu, tol=1e-9) (11 Dec 2026): the component-wise backward error of the point
z with the multipliers (stationarity H z + g - A'lam_lo + A'lam_hi + Aeq'nu = 0) for the problem lo <= A z <= hi, Aeq z = beq, evaluated
from scratch in the ORIGINAL units (no increments, no scaling, no start): (merit, stat, viol, eqv). A multiplier counts only on a row
within tol of its bound (else its force is a stationarity error); a two-sided row's violation is measured against its half-width, a
one-sided row's against |A_k||z| + |b_k|; each test allows the rounding of its own evaluation (the standard bound (terms + 2) eps of the magnitudes summed).
merit <= tol: (z, multipliers) is an exact KKT point of a problem whose data differ component-wise by at most tol (up to that rounding)."""
function qp_kkt_merit(H::AbstractMatrix, g::AbstractVector, A::AbstractMatrix, lo::AbstractVector, hi::AbstractVector, z::AbstractVector,
                      lam_lo::AbstractVector, lam_hi::AbstractVector; Aeq::AbstractMatrix=zeros(0, length(g)), beq::AbstractVector=zeros(0),
                      nu::AbstractVector=zeros(size(Aeq, 1)), tol=1e-9)
    n = length(g); m0 = size(A, 1); me = size(Aeq, 1)
    Hd = Matrix{Float64}(H); As = A isa SparseMatrixCSC ? SparseMatrixCSC{Float64,Int}(A) : sparse(Matrix{Float64}(A)); Ae = Matrix{Float64}(Aeq)
    az = abs.(z); v = As * z; aA = abs.(As); Aaz = aA * az; rowlen = zeros(Int, m0); for i in rowvals(As); rowlen[i] += 1; end
    llo = zeros(m0); lhi = zeros(m0); viol = 0.0
    for i in 1:m0
        two = isfinite(lo[i]) && isfinite(hi[i])
        fl = (rowlen[i] + 2) * eps() * (Aaz[i] + (isfinite(lo[i]) ? abs(lo[i]) : 0.0) + (isfinite(hi[i]) ? abs(hi[i]) : 0.0))
        rho = max(two ? (hi[i] - lo[i]) / 2 : Aaz[i] + (isfinite(hi[i]) ? abs(hi[i]) : abs(lo[i])), floatmin())
        eh = isfinite(hi[i]) ? v[i] - hi[i] : -Inf; el = isfinite(lo[i]) ? lo[i] - v[i] : -Inf
        viol = max(viol, max(max(eh, el) - fl, 0.0) / rho)
        (isfinite(hi[i]) && lam_hi[i] > 0 && -eh <= tol * rho + fl) && (lhi[i] = lam_hi[i])
        (isfinite(lo[i]) && lam_lo[i] > 0 && -el <= tol * rho + fl) && (llo[i] = lam_lo[i])
    end
    r = Hd * z .+ g .- As' * llo .+ As' * lhi; me > 0 && (r .+= Ae' * nu)
    sg = abs.(g) .+ abs.(Hd) * az .+ aA' * (llo .+ lhi); me > 0 && (sg .+= abs.(Ae)' * abs.(nu))
    sg .= max.(sg, 64 * eps() * maximum(sg; init=0.0), floatmin())
    colmax = m0 > 0 ? maximum(diff(As.colptr)) : 0; gam = 4 * (n + colmax + me + 1) * eps()
    stat = maximum(max.(abs.(r) .- gam .* sg, 0.0) ./ sg; init=0.0)
    eqv = 0.0
    if me > 0
        se = max.(abs.(Ae) * az .+ abs.(beq), floatmin()); eqv = maximum(max.(abs.(Ae * z .- beq) .- 4 * (n + 1) * eps() .* se, 0.0) ./ se)
    end
    (; merit=max(stat, viol, eqv), stat, viol, eqv)
end

"""(11 Dec 2026, review findings 1 and 4) qp_ipm_range with stop = :kkt; same problem, arguments and report fields as the default, plus
`polished` (the returned point came from the active-set polish), `stop` (:kkt), `recentred` (the number of restarts from the point found)
and `kkt` = (stationarity, primal, equality) parts of the merit. Method: Mehrotra's predictor-corrector as the default, on variables
scaled by 1/sqrt(H_ii) (the column scale of A where H_ii = 0), rows scaled as the default, in increments from z0, with the active-set
polish (qp_kkt_core). The returned merit is qp_kkt_merit, the component-wise backward error in the ORIGINAL units evaluated from scratch
at the returned point: it does not depend on z0 or on any scaling, and a component whose Hessian diagonal is 1e-8 of the largest is held
to the same relative accuracy as the largest. When it fails while the core's own merit (in increments from z0) passes, as from a far
start whose increments carry the rounding of z0, the core is restarted from the point found (at most twice, while it improves).
converged = merit <= tol."""
function qp_ipm_range_kkt(H::AbstractMatrix, g::AbstractVector, A::AbstractMatrix, lo::AbstractVector, hi::AbstractVector;
                          Aeq::AbstractMatrix=zeros(0, length(g)), beq::AbstractVector=zeros(0), tol=1e-9, maxit=100, z0=nothing)
    z, r = qp_kkt_core(H, g, A, lo, hi; Aeq, beq, tol, maxit, z0)
    C = qp_kkt_merit(H, g, A, lo, hi, z, r.lam_lo, r.lam_hi; Aeq, beq, nu=r.nu, tol); its = r.iterations; nre = 0
    while C.merit > tol && nre < 2 && !r.factor_failed
        z2, r2 = qp_kkt_core(H, g, A, lo, hi; Aeq, beq, tol, maxit, z0=z)
        C2 = qp_kkt_merit(H, g, A, lo, hi, z2, r2.lam_lo, r2.lam_hi; Aeq, beq, nu=r2.nu, tol); its += r2.iterations; nre += 1
        C2.merit < C.merit || break
        z, r, C = z2, r2, C2
    end
    z, merge(r, (; converged=C.merit <= tol && !r.factor_failed, merit=C.merit, iterations=its, rdual=C.stat, rprimal=C.viol, req=C.eqv, recentred=nre,
                 kkt=(stat=C.stat, primal=C.viol, eq=C.eqv)))
end

"(11 Dec 2026) The interior-point iteration and polish of stop = :kkt in increments from z0 (see qp_ipm_range_kkt); its merit is the same test evaluated in the increments."
function qp_kkt_core(H::AbstractMatrix, g::AbstractVector, A::AbstractMatrix, lo::AbstractVector, hi::AbstractVector;
                     Aeq::AbstractMatrix=zeros(0, length(g)), beq::AbstractVector=zeros(0), tol=1e-9, maxit=100, z0=nothing)
    n = length(g); m0 = size(A, 1); me = size(Aeq, 1)
    (size(H) == (n, n) && size(A, 2) == n && length(lo) == m0 && length(hi) == m0 && size(Aeq, 2) == n && length(beq) == me) ||
        error("qp_ipm: inconsistent sizes")
    all(i -> !(lo[i] > hi[i]), 1:m0) || error("qp_ipm: a row with lo > hi")
    any(i -> isfinite(lo[i]) && lo[i] == hi[i], 1:m0) && error("qp_ipm: a row with lo == hi (put it in Aeq)")
    Hd = Matrix(Symmetric(Matrix{Float64}(H))); A0 = A isa SparseMatrixCSC ? SparseMatrixCSC{Float64,Int}(A) : sparse(Matrix{Float64}(A))
    Ae0 = Matrix{Float64}(Aeq); gv = collect(Float64, g); lov = collect(Float64, lo); hiv = collect(Float64, hi); bev = collect(Float64, beq)
    zc = z0 === nothing ? zeros(n) : collect(Float64, z0)
    absH = abs.(Hd); absA = abs.(A0); absAe = abs.(Ae0)
    # variable (Jacobi) scaling: z = zc + cz .* y
    colA = zeros(n); I0, J0, V0 = findnz(A0); for k in eachindex(V0); colA[J0[k]] = max(colA[J0[k]], abs(V0[k])); end
    for j in 1:n, i in 1:me; colA[j] = max(colA[j], abs(Ae0[i, j])); end
    cz = [Hd[i, i] > 0 ? 1 / sqrt(Hd[i, i]) : (colA[i] > 0 ? 1 / colA[i] : 1.0) for i in 1:n]
    gd = gv .+ Hd * zc; w0 = A0 * zc; hl = lov .- w0; hu = hiv .- w0; beqd = bev .- Ae0 * zc
    Hy = Matrix(Symmetric(cz .* Hd .* cz')); gy = cz .* gd; Ay = A0 * spdiagm(0 => cz); Aey = Ae0 .* cz'
    rowinf = zeros(m0); I1, J1, V1 = findnz(Ay); for k in eachindex(V1); rowinf[I1[k]] = max(rowinf[I1[k]], abs(V1[k])); end
    rs = [isfinite(lov[i]) && isfinite(hiv[i]) ? 2 / (hiv[i] - lov[i]) : (rowinf[i] > 0 ? 1 / rowinf[i] : 1.0) for i in 1:m0]
    iu = findall(isfinite, hu); il = findall(isfinite, hl)
    Ast = vcat(spdiagm(0 => rs[iu]) * Ay[iu, :], -(spdiagm(0 => rs[il]) * Ay[il, :])); bst = vcat(rs[iu] .* hu[iu], -(rs[il] .* hl[il]))
    rowof = vcat(iu, il); up = vcat(trues(length(iu)), falses(length(il))); m = length(bst)
    two = [isfinite(lov[i]) && isfinite(hiv[i]) for i in 1:m0]
    re_s = [let v = maximum(abs, view(Aey, i, :); init=0.0); v > 0 ? 1 / v : 1.0 end for i in 1:me]
    Aes = Diagonal(re_s) * Aey; bes = re_s .* beqd
    hn = norm(Hy, Inf); so = hn > 0 ? 1 / hn : 1 / max(norm(gy, Inf), 1.0)
    Hs = so .* Hy; gs = so .* gy
    # the merit: component-wise backward error in the original units (y: scaled increments; lam: scaled multipliers of Ast's rows)
    absAst = abs.(Ast); qlen = zeros(Int, m); for q in rowvals(Ast); qlen[q] += 1; end
    gam = 4 * (n + (m0 > 0 ? maximum(diff(A0.colptr)) : 0) + me + 1) * eps()
    function merit_of(y, lam, nu)
        d = cz .* y; az = abs.(zc .+ d); w = Ast * y .- bst; Aaz = absA * az; wmag = absAst * abs.(y) .+ abs.(bst)
        llo = zeros(m0); lhi = zeros(m0); viol = 0.0
        for q in 1:m
            i = rowof[q]; rho = max(two[i] ? (hiv[i] - lov[i]) / 2 : Aaz[i] + abs(up[q] ? hiv[i] : lov[i]), floatmin())
            wo = w[q] / rs[i]; fl = 4 * (qlen[q] + 1) * eps() * wmag[q] / rs[i]      # the rounding of the row's own evaluation
            viol = max(viol, max(wo - fl, 0.0) / rho)
            lq = lam[q] * rs[i] / so
            (lq > 0 && -wo <= tol * rho + fl) && (up[q] ? (lhi[i] = lq) : (llo[i] = lq))   # kept only on a row at its bound
        end
        nuo = me > 0 ? nu .* re_s ./ so : zeros(0)
        r = gd .+ Hd * d .+ A0' * (lhi .- llo); me > 0 && (r .+= Ae0' * nuo)
        rmag = abs.(gd) .+ absH * abs.(d) .+ absA' * (lhi .+ llo); me > 0 && (rmag .+= absAe' * abs.(nuo))
        sg = abs.(gv) .+ absH * az .+ absA' * (lhi .+ llo); me > 0 && (sg .+= absAe' * abs.(nuo))
        sg .= max.(sg, 64 * eps() * maximum(sg; init=0.0), floatmin())
        stat = maximum(max.(abs.(r) .- gam .* rmag, 0.0) ./ sg; init=0.0)
        eqv = me > 0 ? maximum(max.(abs.(Ae0 * d .- beqd) .- gam .* (absAe * abs.(d) .+ abs.(beqd)), 0.0) ./ max.(absAe * az .+ abs.(bev), floatmin())) : 0.0
        (; merit=max(stat, viol, eqv), stat, viol, eqv, llo, lhi, nuo)
    end
    # the active-set polish: the equality-constrained QP on the rows `act` (each at its bound), rows normalised, regularised (1e-13) and
    # refined against the unregularised system; then up to 3 primal-dual active-set corrections (violated rows in, negative multipliers out)
    function polish(act0)
        act = sort(unique(act0)); bestp = nothing
        for round in 1:4
            length(act) + me > 2n + me && return bestp                         # more active rows than this is not an active set
            Bm = Matrix(Ast[act, :]); nr = [max(norm(view(Bm, k, :)), floatmin()) for k in eachindex(act)]
            ner = [max(norm(view(Aes, k, :)), floatmin()) for k in 1:me]
            Cm = vcat(Bm ./ nr, Aes ./ ner); cv = vcat(bst[act] ./ nr, bes ./ ner); nc = size(Cm, 1)
            K0 = [Hs Cm'; Cm zeros(nc, nc)]; rhs = vcat(-gs, cv)
            dl = 1e-13 * max(1.0, maximum(abs, Hs; init=0.0))
            F = lu([Hs+dl*I Cm'; Cm -dl*Matrix(1.0I, nc, nc)]; check=false); issuccess(F) || return bestp
            x = F \ rhs
            for _ in 1:5
                rr = rhs .- K0 * x; x .+= F \ rr
            end
            all(isfinite, x) || return bestp
            # (names distinct from the IPM's y, lam, nu: a nested function's assignment would write the enclosing function's variables)
            yp = x[1:n]; lp = zeros(m); lp[act] .= x[n+1:n+length(act)] ./ nr; np_ = x[n+length(act)+1:end] ./ ner
            Mp = merit_of(yp, lp, np_)
            (bestp === nothing || Mp.merit < bestp.M.merit) && (bestp = (; y=yp, lam=lp, nu=np_, M=Mp))
            Mp.merit <= tol && return bestp
            wp = Ast * yp .- bst; inact = falses(m); inact[act] .= true
            add = [q for q in 1:m if wp[q] > tol && !inact[q]]; drop = [q for q in act if lp[q] < 0]
            (isempty(add) && isempty(drop)) && return bestp
            act = sort(vcat(setdiff(act, drop), add))
        end
        bestp
    end
    # the primal active-set finish (Nocedal and Wright, Numerical Optimization, Algorithm 16.3) from the best point, its working set the
    # rows the last iterate takes as active (slack below multiplier): each step the equality-constrained QP on the working set (rows
    # normalised, regularised 1e-13, refined), cut at the first blocking row, which joins the set; at a full step the row of the most
    # negative multiplier leaves. It stays feasible, so a wrong first guess of the set costs steps, not a jump far outside the bands (the
    # one-shot polish's failure mode on the AC75 fairing QP, whose Jacobi-scaled Hessian has condition 1.4e9). Accepted only through merit_of.
    # (Names distinct from the enclosing function's: a nested function's assignment would write them.)
    function asfinish(fy0, fW0)
        fy = copy(fy0); fW = sort(unique(fW0)); fbest = nothing; nref = 0
        ner = [max(norm(view(Aes, k, :)), floatmin()) for k in 1:me]; Aen = Aes ./ ner
        for _ in 1:(4n + 50)
            nw = length(fW); nw > n && return fbest                             # more rows than variables cannot all be independent
            Bw = Matrix(Ast[fW, :]); nrw = [max(norm(view(Bw, k, :)), floatmin()) for k in 1:nw]
            Cm = vcat(Bw ./ nrw, Aen); nc = size(Cm, 1)
            rhs = vcat(-(Hs * fy .+ gs), (bst[fW] .- Bw * fy) ./ nrw, (bes .- Aes * fy) ./ ner)
            K0 = [Hs Cm'; Cm zeros(nc, nc)]; dl = 1e-13 * max(1.0, maximum(abs, Hs; init=0.0))
            Ff = lu([Hs+dl*I Cm'; Cm -dl*Matrix(1.0I, nc, nc)]; check=false); issuccess(Ff) || return fbest
            x = Ff \ rhs
            for _ in 1:5; x .+= Ff \ (rhs .- K0 * x); end
            all(isfinite, x) || return fbest
            pst = x[1:n]; lw = x[n+1:n+nw] ./ nrw; fnu = x[n+nw+1:end] ./ ner
            Ap = Ast * pst; wc = Ast * fy .- bst; inW = falses(m); inW[fW] .= true; alpha = 1.0; qb = 0
            for q in 1:m
                (inW[q] || Ap[q] <= 0 || wc[q] + Ap[q] <= 1e-13) && continue      # not blocking: feasible at the full step
                aq = max(-wc[q], 0.0) / Ap[q]; aq < alpha && (alpha = aq; qb = q)
            end
            fy .+= alpha .* pst
            qb > 0 && (push!(fW, qb); sort!(fW); continue)
            jn = nw > 0 ? argmin(lw) : 0
            if jn > 0 && lw[jn] < -1e-8 * maximum(abs, lw)                       # clearly negative: leave at once (the merit cannot pass)
                deleteat!(fW, jn); continue
            end
            flam = zeros(m); flam[fW] .= lw; Mf = merit_of(fy, flam, fnu)
            (fbest === nothing || Mf.merit < fbest.M.merit) && (fbest = (; y=copy(fy), lam=flam, nu=fnu, M=Mf))
            Mf.merit <= tol && return fbest
            if jn == 0 || lw[jn] >= 0                                           # a KKT point of the set: one more solve refines it
                (nref += 1) > 2 && return fbest; continue
            end
            deleteat!(fW, jn)
        end
        fbest
    end
    # the start of Nocedal and Wright (Numerical Optimization, section 16.6): the affine step from (y, s, lam) = (0, 1, 1), then
    # s, lam = max(1, |. + step|) (y stays at z0). (The default's lam0 = |g| / largest column sum gave mu0 = 1e-17 on the AC75 fairing QP
    # against a primal residual of 0.33 in this scaling: steps of 1e-3 and a stalled iteration.)
    y = zeros(n); s = ones(m); lam = ones(m); nu = zeros(me)
    if m > 0
        let rd0 = Hs * y .+ gs .+ Ast' * lam .+ (me > 0 ? Aes' * nu : 0.0), rp0 = Ast * y .+ s .- bst, re0 = me > 0 ? Aes * y .- bes : zeros(0),
            K0s = Hs .+ Matrix(Ast' * Ast), Ch0 = me > 0 ? nothing : cholesky(Symmetric(K0s); check=false)
            F0 = me > 0 ? lu([K0s Aes'; Aes zeros(me, me)]; check=false) : (issuccess(Ch0) ? Ch0 : qp_regchol(K0s))
            if issuccess(F0)
                rc0 = -lam .* s; rh0 = -rd0 .- Ast' * ((rc0 .+ lam .* rp0) ./ s); so0 = F0 \ (me > 0 ? vcat(rh0, -re0) : rh0)
                dz0 = so0[1:n]; ds0 = -rp0 .- Ast * dz0; dl0 = (rc0 .- lam .* ds0) ./ s
                if all(isfinite, so0) && all(isfinite, ds0) && all(isfinite, dl0)
                    s = max.(1.0, abs.(s .+ ds0)); lam = max.(1.0, abs.(lam .+ dl0)); me > 0 && (nu = so0[n+1:end])
                end
            end
        end
    end
    M0 = merit_of(y, zeros(m), nu)
    best = (; merit=M0.merit, y=copy(y), M=M0, mu=Inf, it=0, polished=false); it = 0; lastimp = 0; mu = Inf; bestres = Inf; bestmu = Inf; cholfail = false
    stepmax(v, dv) = (a = 1.0; for i in eachindex(v); dv[i] < 0 && (a = min(a, -v[i] / dv[i])); end; a)
    sgs = 1 + norm(gs, Inf); sbs = 1 + (m > 0 ? norm(bst, Inf) : 0.0)
    for k in 1:maxit
        it = k
        rd = Hs * y .+ gs .+ Ast' * lam .+ (me > 0 ? Aes' * nu : 0.0)
        rp = Ast * y .+ s .- bst
        re = me > 0 ? Aes * y .- bes : zeros(0)
        mu = m > 0 ? dot(s, lam) / m : 0.0
        (all(isfinite, rd) && all(isfinite, rp)) || break
        # progress of the iteration itself (its own scaled residuals; for the stagnation rule only, never for convergence)
        ires = max(norm(rd, Inf) / sgs, m > 0 ? norm(rp, Inf) / sbs : 0.0, me > 0 ? norm(re, Inf) : 0.0, mu)
        ires < 0.5 * bestres && (bestres = ires; lastimp = k)
        mu < 0.5 * bestmu && (bestmu = mu; lastimp = k)    # mu still falling is progress: the band-scaled multipliers can be 1e-9, so the active rows separate only at mu ~ 1e-20
        M = merit_of(y, lam, nu)
        M.merit < best.merit && (best = (; merit=M.merit, y=copy(y), M, mu, it=k, polished=false); lastimp = k)
        best.merit <= tol && break
        if m > 0 && k >= 2 && ires < 1e-4                                       # the polish once the iteration is near its end
            Pp = polish(findall(q -> s[q] < lam[q], 1:m))
            Pp !== nothing && Pp.M.merit < best.merit && (best = (; merit=Pp.M.merit, y=copy(Pp.y), M=Pp.M, mu, it=k, polished=true); lastimp = k)
            best.merit <= tol && break
        end
        k - lastimp >= 10 && break                                               # no progress in 10 iterations: the active-set finish takes over
        Dg = clamp.(lam ./ s, 0.0, 1e20)
        K = Hs .+ Matrix(Ast' * spdiagm(0 => Dg) * Ast)
        all(isfinite, K) || break
        F = if me > 0
            lu([K Aes'; Aes zeros(me, me)]; check=false)
        else
            C = cholesky(Symmetric(K); check=false)
            issuccess(C) ? C : qp_regchol(K)
        end
        issuccess(F) || (cholfail = true; break)                                 # (finding 5) a factor that fails even regularised: stop, report not converged
        function solve(rc)
            rhs = -rd .- Ast' * ((rc .+ lam .* rp) ./ s)
            sol = F \ (me > 0 ? vcat(rhs, -re) : rhs)
            dz = sol[1:n]; dnu = me > 0 ? sol[n+1:end] : zeros(0)
            ds = -rp .- Ast * dz; dl = (rc .- lam .* ds) ./ s
            dz, dnu, ds, dl
        end
        dz, dnu, ds, dl = solve(-lam .* s)                                       # affine (predictor) direction
        a_aff = min(stepmax(s, ds), stepmax(lam, dl))
        mu_aff = m > 0 ? dot(s .+ a_aff .* ds, lam .+ a_aff .* dl) / m : 0.0
        sigma = m > 0 ? clamp((mu_aff / mu)^3, 0.0, 1.0) : 0.0
        dz, dnu, ds, dl = solve(-lam .* s .- ds .* dl .+ sigma * mu)             # corrected direction
        (all(isfinite, dz) && all(isfinite, ds) && all(isfinite, dl)) || break
        a = m > 0 ? min(1.0, 0.995 * min(stepmax(s, ds), stepmax(lam, dl))) : 1.0
        y .+= a .* dz; s .+= a .* ds; lam .+= a .* dl; me > 0 && (nu .+= a .* dnu)
        s .= max.(s, 1e-200); lam .= max.(lam, 1e-200)
    end
    finish = best.polished ? :polish : :ipm
    if best.merit > tol && m > 0 && !cholfail
        # from the last iterate when it is feasible (an interior iterate is the better start even when its merit is worse than an
        # infeasible start's), else from the best point; the set: the last iterate's active rows and the start's violated ones
        wl = Ast * y .- bst; ya = maximum(wl; init=0.0) <= 1e-9 ? y : best.y; wb = Ast * ya .- bst
        Af = asfinish(ya, union(findall(q -> s[q] < lam[q], 1:m), findall(>(0.0), wb)))
        Af !== nothing && Af.M.merit < best.merit && (best = (; merit=Af.M.merit, y=copy(Af.y), M=Af.M, mu=best.mu, it=best.it, polished=true); finish = :active_set)
    end
    z = zc .+ cz .* best.y; B = best.M
    lmax = max(maximum(B.lhi; init=0.0), maximum(B.llo; init=0.0))
    z, (; converged=best.merit <= tol && !cholfail, factor_failed=cholfail, merit=best.merit, iterations=it, best_iteration=best.it, lam_lo=B.llo, lam_hi=B.lhi, nu=B.nuo, mu=best.mu,
        rdual=B.stat, rprimal=B.viol, req=B.eqv, active=count(>(1e-6 * max(lmax, 1e-300)), vcat(B.lhi, B.llo)), polished=best.polished, finish, stop=:kkt,
        kkt=(stat=B.stat, primal=B.viol, eq=B.eqv))
end
