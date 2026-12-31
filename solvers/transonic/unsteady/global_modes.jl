# Stage U5 (development notes section 60): global linear stability of a steady RANS solution: the eigenvalues of the solver's own
# equations linearised about a converged steady state, by shift-invert Arnoldi on the exact Jacobian of the steady campaign's
# direct tool (../exact/exact_lin.jl).
#
# The time-accurate solver advances   M dq/dt = -R(q)   (cmesh_unsteady_newton_ka.jl): for the four flow rows V dU/dt = -R with
# U = (rho, rho u, rho v, rho (e T + |u|^2 / 2)); for the turbulence rows d(phi)/dt = -R (the point-implicit systems take the
# BDF term on their diagonal), except the Dirichlet wall rows of omega (and the unused sixth row of a Spalart-Allmaras job),
# which are algebraic. In the tool's unknowns q = (rho, u, v, T, phi5, phi6) per cell, M is block diagonal: V dU/dq and 1 or 0.
# The far-field vortex is frozen, as in the time-accurate runs. A perturbation q' = qhat exp(lambda t) satisfies
#     (J + lambda M) qhat = 0,   J = dR/dq:
# unstable when Re(lambda) > 0; Strouhal number Im(lambda) c / (2 pi U). Shift-invert about sigma: the operator
# (J + sigma M)^(-1) M has the eigenvalues 1 / (sigma - lambda), so the modes nearest sigma converge first.
#   <flux env> julia --startup-file=no --threads=8 --project=src global_modes.jl <campaign-relative results/job> [key=value ...]
#   keys: campaign (ks: the steady campaign's results, default; or a path), level (2), st (0.07: the shift's Strouhal number;
#         several separated by commas), growth (0: the shift's real part, in units of U/c), m (60: Krylov dimension), nev (8),
#         newton (12: Newton steps on the base flow first), out (a name for the saved modes; default the job's name),
#         grad (lsq: the solver's gradient, default; unweighted: unit weights, opt-in, 9 Dec 2026, ledger section 85),
#         nvec (3: eigenvectors kept per shift)
include(joinpath(@__DIR__, "..", "exact", "exact_lin.jl"))
using SparseArrays, LinearAlgebra, Printf, Serialization, Random

"""grad=unweighted: the reconstruction gradient of solver `s` becomes the least-squares fit over the same face neighbours with
unit weights in place of 1/d^2. The same replacement as the steady driver's RECON_GRAD=unweighted (drive_case.jl,
`unweighted_gradient!`, development notes section 124), copied here because that file is a driver and cannot be included."""
function unit_weight_gradient!(s)
    geo = M._AIRFOIL_MUSCL[s].geometry; W = geo.weights; D = geo.displacements; R = eltype(W); nout = 0
    for j in axes(W, 2), i in axes(W, 1)
        use = ntuple(f -> !(W[i, j, 1, f] == 0 && W[i, j, 2, f] == 0), 4); nout += 4 - count(use)
        dx = ntuple(f -> Float64(D[i, j, 1, f]), 4); dy = ntuple(f -> Float64(D[i, j, 2, f]), 4)
        a11 = sum(use[f] ? dx[f] * dx[f] : 0.0 for f in 1:4); a12 = sum(use[f] ? dx[f] * dy[f] : 0.0 for f in 1:4)
        a22 = sum(use[f] ? dy[f] * dy[f] : 0.0 for f in 1:4); dt = a11 * a22 - a12 * a12
        isfinite(dt) && dt > 0 || error("unit_weight_gradient!: degenerate stencil at cell ($i,$j)")
        for f in 1:4
            W[i, j, 1, f] = R(use[f] ? (a22 * dx[f] - a12 * dy[f]) / dt : 0.0); W[i, j, 2, f] = R(use[f] ? (a11 * dy[f] - a12 * dx[f]) / dt : 0.0)
        end
        m11 = sum(Float64(W[i, j, 1, f]) * dx[f] for f in 1:4); m12 = sum(Float64(W[i, j, 1, f]) * dy[f] for f in 1:4)
        m21 = sum(Float64(W[i, j, 2, f]) * dx[f] for f in 1:4); m22 = sum(Float64(W[i, j, 2, f]) * dy[f] for f in 1:4)
        max(abs(m11 - 1), abs(m12), abs(m21), abs(m22 - 1)) < 1e-8 || error("unit_weight_gradient!: moment check failed at cell ($i,$j)")
    end
    println("reconstruction gradient: unweighted least squares (grad=unweighted), ", size(W, 1), " x ", size(W, 2), " cells; neighbours left out as in the solver's fit: ", nout); flush(stdout)
end

"A typical magnitude of each unknown: the local density and temperature, the free-stream speed, the local turbulence
unknowns (not below 1e-8 of their largest value)."
function unknown_scales(L::Lin, x)
    s = L.s; n = s.NI * s.NJ; q = reshape(view(x, 1:NV*n), NV, n); sc = Matrix{Float64}(undef, NV, n)
    U = hypot(Float64(s.uxi), Float64(s.uyi)); k5 = 1e-8 * maximum(abs, view(q, 5, :)); k6 = 1e-8 * maximum(abs, view(q, 6, :))
    for c in 1:n
        sc[1, c] = abs(q[1, c]); sc[2, c] = U; sc[3, c] = U; sc[4, c] = abs(q[4, c])
        sc[5, c] = max(abs(q[5, c]), k5); sc[6, c] = max(abs(q[6, c]), k6, 1e-300)
    end
    vec(sc)
end

"The mass matrix of the time-accurate solver in the tool's unknowns (frozen vortex): sparse, block diagonal. (Named apart from
exact_lin.jl's pseudo-time mass_matrix since 22 Nov: under the same name it replaced that one, and direct_newton!'s pseudo-time
fallback with the vortex as an unknown failed on the size.)"
function time_mass_matrix(L::Lin, x)
    s = L.s; NI, NJ = s.NI, s.NJ; n = NI * NJ; e = Float64(s.eint); sa = is_sa(L)
    q = reshape(view(x, 1:NV*n), NV, NI, NJ); I = Int[]; Jc = Int[]; V = Float64[]
    add(r, c, v) = (push!(I, r); push!(Jc, c); push!(V, v))
    for j in 1:NJ, i in 1:NI
        k = NV * ((i - 1) + NI * (j - 1)); vol = Float64(s.vol[i, j]); r, u, v, T = q[1, i, j], q[2, i, j], q[3, i, j], q[4, i, j]
        add(k + 1, k + 1, vol)
        add(k + 2, k + 1, vol * u); add(k + 2, k + 2, vol * r)
        add(k + 3, k + 1, vol * v); add(k + 3, k + 3, vol * r)
        add(k + 4, k + 1, vol * (e * T + (u * u + v * v) / 2)); add(k + 4, k + 2, vol * r * u); add(k + 4, k + 3, vol * r * v); add(k + 4, k + 4, vol * r * e)
        add(k + 5, k + 5, 1.0)
        wallrow = j <= 2 && s.NIW < i <= s.NIW + s.NIF                  # the Dirichlet rows of omega: algebraic
        (sa || wallrow) || add(k + 6, k + 6, 1.0)
    end
    sparse(I, Jc, V, NV * n, NV * n)
end

"""Shift-invert Arnoldi: `m` steps of the operator (J + sigma M)^(-1) M from a random start. Returns the eigenvalue estimates
lambda = sigma - 1/mu (nearest sigma first), their residuals (on row-equilibrated equations), the vectors, and the Arnoldi
residual estimates."""
function modes_near(J, Mm, sigma; m=60, nev=8, seed=1, scale=ones(size(J, 1)))
    # The iteration runs in scaled unknowns z = q / scale (a typical magnitude of each unknown): with SST the specific
    # dissipation is ten or more orders above the flow unknowns, the Euclidean norm of an unscaled vector is that of its
    # omega part, and the flow part of a vector converged to round-off in that norm is good to three digits only.
    N = size(J, 1); F = direct_lu(J + sigma * Mm)
    rng = MersenneTwister(seed); V = zeros(ComplexF64, N, m + 1); H = zeros(ComplexF64, m + 1, m)
    v = randn(rng, ComplexF64, N); V[:, 1] = v ./ norm(v)
    for k in 1:m
        w = (F \ (Mm * (scale .* V[:, k]))) ./ scale
        for pass in 1:2, j in 1:k                                       # modified Gram-Schmidt, twice
            h = dot(view(V, :, j), w); H[j, k] += h; w .-= h .* view(V, :, j)
        end
        H[k+1, k] = norm(w); V[:, k+1] = w ./ H[k+1, k]
    end
    E = eigen(H[1:m, 1:m]); mu = E.values; lam = sigma .- 1 ./ mu
    ord = sortperm(abs.(mu); rev=true)[1:min(nev, m)]
    vecs = [scale .* (V[:, 1:m] * E.vectors[:, k]) for k in ord]
    # residual of each pair, on row-equilibrated equations (each row divided by its largest coefficient):
    #     || D (J q + lambda M q) || / ( || D J q || + |lambda| || D M q || ).
    # (First version: the same ratio without D; with SST the wall rows of omega carry coefficients ten orders above the rest,
    # their round-off dominated both norms and every pair read 1.0. Second version: the componentwise backward error
    # max_i |r_i| / (|J||q| + |lambda||M||q|)_i, which reads exactly 1 on any row with a single coefficient -- a Dirichlet row,
    # where the exact vector is zero and the computed one is round-off -- so every SST pair read 1.0 again.)
    # Beside it the Arnoldi estimate of the same pair for the shift-invert operator, |h(m+1,m)| |y_m| / |mu| (`ritz`).
    # (Third version, 22 Nov: D from the coefficients alone and the iteration in unscaled unknowns: 3e-12 for a
    # Spalart-Allmaras mode, 1e-3 for every SST pair although their Arnoldi estimates were at round-off: see `scale`.)
    D = 1 ./ max.(vec(maximum(abs, J * Diagonal(scale); dims=2)), floatmin())
    res = [(Jq = D .* (J * q); Mq = D .* (Mm * q); norm(Jq .+ lam[k] .* Mq) / (norm(Jq) + abs(lam[k]) * norm(Mq))) for (k, q) in zip(ord, vecs)]
    ritz = [abs(H[m+1, m]) * abs(E.vectors[m, k]) / (norm(view(E.vectors, :, k)) * abs(mu[k])) for k in ord]
    lam[ord], res, vecs, ritz
end

if abspath(PROGRAM_FILE) == @__FILE__
    kv = Dict(split(a, '=')[1] => split(a, '=')[2] for a in ARGS[2:end]); num(k, d) = parse(Float64, get(kv, k, string(d)))
    camp = get(kv, "campaign", "ks"); root = camp == "ks" ? CAMPAIGN : camp
    jobdir = joinpath(root, ARGS[1]); level = Int(num("level", 2)); m = Int(num("m", 60)); nev = Int(num("nev", 8))
    # The base flow is converged WITH the far-field vortex as an unknown (its strength follows the lift), and the vortex is then
    # frozen at that strength for the stability problem, as the time-accurate runs hold it. (First version, 22 Nov: the job was
    # loaded with the vortex frozen and `cold_reference` was called, which sets a frozen vortex to zero: the base flows were
    # those of a far field without vortex, and the time-accurate check, run with the job's vortex, drifted away from them.)
    GRAD = get(kv, "grad", "lsq"); GRAD in ("lsq", "unweighted") || error("grad must be lsq or unweighted"); nvec = Int(num("nvec", 3))
    Lv = load_job(jobdir; level, vortex=true); GRAD == "unweighted" && unit_weight_gradient!(Lv.s)
    xv = getq(Lv); REF = cold_reference(Lv); setq!(Lv, xv)
    U = hypot(Float64(Lv.s.uxi), Float64(Lv.s.uyi))
    @printf("%s: %d cells (level 1/%d), Mach %.3f, incidence %.3f deg, %s; U %.5f\n", ARGS[1], ncell(Lv), level, Lv.mach, Lv.alpha, is_sa(Lv) ? "Spalart-Allmaras" : "SST", U); flush(stdout)
    steps = Int(num("newton", 12))
    if steps > 0
        xv, hist, _ = direct_newton!(Lv, copy(xv); steps, tol=1e-11, ref=REF, r=2, tol6=1e-9, verbose=false)
    end
    gam = xv[end]; x = xv[1:end-1]
    L = lin_on_nodes(Lv, Lv.nodes); GRAD == "unweighted" && unit_weight_gradient!(L.s)
    L.vortex = false; empty!(L.plans); L.s.gam = typeof(L.s.gam)(gam); setq!(L, x)
    @printf("far-field vortex strength %.6f (0.5 U C_L = %.6f), frozen\n", gam, 0.5 * U * loads(L, x)[1]); flush(stdout)
    w = collect(residual_norms(L, residual(L, x))) ./ REF; cl, cd = loads(L, x)
    @printf("base flow: C_L %.6f, C_D %.7f; residuals over cold %s\n", cl, cd, string(round.(w; sigdigits=2))); flush(stdout)
    t0 = time(); J, _ = jacobian(L, x; verbose=false); Mm = time_mass_matrix(L, x); scale = unknown_scales(L, x)
    @printf("Jacobian %d x %d, %d entries (%.0f s)\n", size(J, 1), size(J, 2), nnz(J), time() - t0); flush(stdout)
    found = []
    for st in parse.(Float64, split(get(kv, "st", "0.07"), ','))
        sigma = complex(num("growth", 0.0) * U, 2pi * st * U); t1 = time()
        lam, res, vecs, ritz = modes_near(J, Mm, sigma; m, nev, scale)
        @printf("shift St %.3f (%.0f s): eigenvalues nearest the shift, in units of U/c\n", st, time() - t1)
        for (l, r, z) in zip(lam, res, ritz)
            @printf("   growth rate %+9.5f   St %8.5f   residual %.1e (Arnoldi %.1e)%s\n", real(l) / U, imag(l) / (2pi * U), r, z, r < 1e-6 ? (real(l) > 0 ? "   UNSTABLE" : "") : "   (not converged)")
        end
        flush(stdout); push!(found, (st=st, lambda=lam, res=res, vecs=vecs[1:min(end, nvec)]))
    end
    out = joinpath(@__DIR__, "results_modes"); mkpath(out)
    serialize(joinpath(out, get(kv, "out", replace(ARGS[1], '/' => '_', '\\' => '_')) * ".jls"),
        (; job=ARGS[1], level, mach=L.mach, alpha=L.alpha, U, cl, cd, x, gam, nodes=L.nodes, grad=GRAD, modes=[(st=f.st, lambda=f.lambda, res=f.res, vecs=f.vecs) for f in found]))
end
