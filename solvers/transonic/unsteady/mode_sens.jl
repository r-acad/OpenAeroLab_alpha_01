# Stage U5 (development notes section 66): the sensitivity of a global mode's eigenvalue (growth rate and frequency of the
# buffet mode) to a parameter of the steady problem, by one adjoint solve, with its finite-difference reference.
#
# Base flow, with the far-field vortex strength as an unknown:  G(x; p) = 0,  x = (q, Gamma),  Jv = dG/dx.
# Mode, with the vortex frozen (global_modes.jl):               (Jf + lambda M) v = 0,  w^H (Jf + lambda M) = 0,  w^H M v = 1,
# Jf = dR/dq at fixed Gamma (the block of Jv without its last row and column), M the time-accurate mass matrix.
# With  phi(x, p) = w^H (Jf(x, p) + lambda M(x, p)) v  at fixed w, v, lambda:
#     d lambda / d p = -(partial phi / partial p) + psi . (partial G / partial p),      Jv^T psi = (partial phi / partial x)^T.
# - partial phi / partial x: the second derivatives of the residual contracted with v. Since d(Jf v)/dq = d/de Jf(q + e v),
#   it is the difference of two exact Jacobians along the real part of v and of two along its imaginary part (four Jacobian
#   builds; the last column of Jv gives the Gamma entry), and the same for M;
# - partial phi / partial p and partial G / partial p: central differences at fixed unknowns; Jf v inside phi is itself the
#   central difference of the residual along v.
# Reference: the base flow re-converged at p +- dp and the eigenvalue recomputed there by inverse iteration.
#   <flux env> julia --startup-file=no --threads=8 --project=src mode_sens.jl <modes file name in results_modes> [key=value ...]
#   keys: stmin, stmax (0.04, 0.10: the band of the mode), shift, mode (the pair; default the least damped converged one in
#         the band), eps (1e-3: the step of the Jacobian differences, largest disturbance over the local magnitude),
#         hrel (1e-6: the same for the directional differences of the residual), dalpha (0.02 deg), dmach (1e-3, relative),
#         fd (true: the reference), out (the modes file's name)
include(joinpath(@__DIR__, "global_modes.jl"))

"Set the free stream of a workspace; the unknowns stay x, and a frozen vortex keeps the strength `gam`."
function set_param!(L::Lin, x, mach, alpha; gam=nothing)
    L.mach = mach; L.alpha = alpha; set_conditions!(L.s, L.cond, L.set, mach, alpha)
    gam === nothing || (L.s.gam = typeof(L.s.gam)(gam))
    setq!(L, x)
end

"A workspace with the vortex frozen at the strength of xv, on Lv's mesh and at Lv's free stream."
function frozen(Lv::Lin, xv)
    L = lin_on_nodes(Lv, Lv.nodes); L.vortex = false; empty!(L.plans); L.s.gam = typeof(L.s.gam)(xv[end]); setq!(L, xv[1:end-1]); L
end

"""Inverse iteration about `lam` (shift moved off it by `off` of its magnitude): the right vector from `v`, and with `left`
the left vector (w^H (J + lambda M) = 0, normalised to w^H M v = 1). Returns (lambda, v, w, right residual, left residual)."""
function refine(J, Mm, lam, v; its=6, off=1e-3, scale=ones(length(v)), left=true, seed=1)
    sigma = lam * (1 + off); F = direct_lu(J + sigma * Mm); v = v ./ norm(v ./ scale)
    for _ in 1:its
        y = F \ (Mm * v); v = y ./ norm(y ./ scale)
    end
    w = nothing; rl = NaN
    if left
        w = randn(MersenneTwister(seed), ComplexF64, length(v))
        for _ in 1:its
            y = F' \ (Mm' * w); w = y ./ norm(y)
        end
        w = w ./ conj(dot(w, Mm * v))
        lam = -dot(w, J * v)                                    # w^H M v = 1
        z = J' * w .+ conj(lam) .* (Mm' * w); rl = norm(z) / (norm(J' * w) + abs(lam) * norm(Mm' * w))
    else
        Jv = J * v; Mv = Mm * v; lam = -dot(Mv, Jv) / dot(Mv, Mv)
    end
    D = 1 ./ max.(vec(maximum(abs, J * Diagonal(scale); dims=2)), floatmin())
    Jq = D .* (J * v); Mq = D .* (Mm * v); rr = norm(Jq .+ lam .* Mq) / (norm(Jq) + abs(lam) * norm(Mq))
    lam, v, w, rr, rl
end

"Jf v for a complex v, by central differences of the frozen residual (step h on v)."
function dirder(Lf::Lin, x, v, h)
    vr = real.(v); vi = imag.(v)
    a = (residual(Lf, x .+ h .* vr) .- residual(Lf, x .- h .* vr)) ./ (2h)
    b = (residual(Lf, x .+ h .* vi) .- residual(Lf, x .- h .* vi)) ./ (2h)
    setq!(Lf, x); complex.(a, b)
end
"phi = w^H (Jf + lambda M) v on the workspace Lf (its mesh, free stream and frozen vortex) at the unknowns x."
phi(Lf::Lin, x, v, w, lam, h) = dot(w, dirder(Lf, x, v, h) .+ lam .* (time_mass_matrix(Lf, x) * v))

"(partial phi / partial x)^T, length N + 1 (the last entry: Gamma)."
function gradient_phi(Lv::Lin, xv, Lf::Lin, v, w, lam, e)
    N = length(v); g = zeros(ComplexF64, N + 1); x = xv[1:N]; cw = conj.(w)
    for (part, fac) in ((real, 1.0 + 0im), (imag, 0.0 + 1im))
        d = part.(v); dv = vcat(d, 0.0)
        Jp, _ = jacobian(Lv, xv .+ e .* dv; verbose=false); Jm, _ = jacobian(Lv, xv .- e .* dv; verbose=false)
        dJ = (Jp .- Jm)[1:N, :]
        g .+= fac .* (transpose(dJ) * cw) ./ (2e)
        dM = time_mass_matrix(Lf, x .+ e .* d) .- time_mass_matrix(Lf, x .- e .* d)
        view(g, 1:N) .+= fac .* lam .* (transpose(dM) * cw) ./ (2e)
    end
    setq!(Lv, xv); g
end

if abspath(PROGRAM_FILE) == @__FILE__
    kv = Dict(split(a, '=')[1] => split(a, '=')[2] for a in ARGS[2:end]); num(k, d) = parse(Float64, get(kv, k, string(d)))
    R = deserialize(joinpath(@__DIR__, "results_modes", ARGS[1] * ".jls")); out = get(kv, "out", ARGS[1])
    stmin, stmax = num("stmin", 0.04), num("stmax", 0.10); pick = nothing
    for (a, md) in enumerate(R.modes), (b, (l, z)) in enumerate(zip(md.lambda, md.res))
        st = imag(l) / (2pi * R.U); (z < 1e-6 && stmin <= st <= stmax && b <= length(md.vecs)) || continue
        (pick === nothing || real(l) > real(R.modes[pick[1]].lambda[pick[2]])) && (global pick = (a, b))
    end
    ish = haskey(kv, "shift") ? Int(num("shift", 1)) : pick[1]; imo = haskey(kv, "mode") ? Int(num("mode", 1)) : pick[2]
    lam0 = R.modes[ish].lambda[imo]; v0 = R.modes[ish].vecs[imo]
    Lv = load_job(joinpath(CAMPAIGN, R.job); level=R.level, vortex=true); REF = cold_reference(Lv)
    xv = vcat(R.x, R.gam); setq!(Lv, xv); U = hypot(Float64(Lv.s.uxi), Float64(Lv.s.uyi)); m0, al0 = Lv.mach, Lv.alpha
    @printf("%s: %d cells, Mach %.3f, incidence %.3f deg, %s; mode of the file: growth rate %+.5f U/c, St %.5f\n", R.job, ncell(Lv), m0, al0,
        is_sa(Lv) ? "Spalart-Allmaras" : "SST", real(lam0) / U, imag(lam0) / (2pi * U)); flush(stdout)
    six0 = collect(residual_norms(Lv, residual(Lv, xv))) ./ REF
    maximum(six0[1:5]) < 1e-6 || error("the file's base flow is not a steady state of the model loaded here (residuals over cold ", round.(six0; sigdigits=2),
        "): the model's environment differs from the job's (an older Spalart-Allmaras job with the correction needs LUDWIG_SA_COMP; an SST job its LUDWIG_SST_A1)")
    xv, _, _ = direct_newton!(Lv, copy(xv); steps=6, tol=1e-11, ref=REF, r=2, tol6=1e-9, verbose=false)
    N = length(xv) - 1; x = xv[1:N]; gam = xv[end]
    Lf = frozen(Lv, xv); scale = unknown_scales(Lf, x)
    t0 = time(); Jf, _ = jacobian(Lf, x; verbose=false); Mm = time_mass_matrix(Lf, x); Jv, _ = jacobian(Lv, xv; verbose=false)
    @printf("base flow: residuals over cold %s; Jacobians %.0f s; |Jv block - Jf| / |Jf| = %.1e\n",
        string(round.(collect(residual_norms(Lv, residual(Lv, xv))) ./ REF; sigdigits=2)), time() - t0, norm(Jv[1:N, 1:N] .- Jf) / norm(Jf)); flush(stdout)
    lam, v, w, rr, rl = refine(Jf, Mm, lam0, v0; scale)
    @printf("mode: growth rate %+.6f U/c, St %.6f (right residual %.1e, left residual %.1e)\n", real(lam) / U, imag(lam) / (2pi * U), rr, rl); flush(stdout)
    h = num("hrel", 1e-6) / maximum(abs.(v) ./ scale); e = num("eps", 1e-3) / maximum(abs.(v) ./ scale)
    Jvv = Jf * v; dd = dirder(Lf, x, v, h)
    @printf("Jf v by differences against the matrix: relative difference %.1e; phi = %.2e (zero for an exact pair; scale %.2e)\n",
        norm(dd .- Jvv) / norm(Jvv), abs(phi(Lf, x, v, w, lam, h)), abs(lam)); flush(stdout)
    t0 = time(); g = gradient_phi(Lv, xv, Lf, v, w, lam, e); Fv = direct_lu(Jv)
    psi = complex.(Fv' \ real.(g), Fv' \ imag.(g))
    @printf("gradient of phi (four Jacobians) and the adjoint solve: %.0f s; |Jv' psi - g| / |g| = %.1e\n", time() - t0, norm(transpose(Jv) * psi .- g) / norm(g)); flush(stdout)

    par(b, d) = b === :mach ? (m0 + d, al0) : (m0, al0 + d)
    steps = Dict(:alpha => num("dalpha", 0.02), :mach => num("dmach", 1e-3) * m0); res = Dict{Symbol,Any}()
    for b in (:alpha, :mach)
        d = steps[b]
        set_param!(Lv, xv, par(b, d)...); Gp = residual(Lv, xv); set_param!(Lf, x, par(b, d)...; gam); pp = phi(Lf, x, v, w, lam, h)
        set_param!(Lv, xv, par(b, -d)...); Gm = residual(Lv, xv); set_param!(Lf, x, par(b, -d)...; gam); pm = phi(Lf, x, v, w, lam, h)
        set_param!(Lv, xv, m0, al0); set_param!(Lf, x, m0, al0; gam)
        Gb = (Gp .- Gm) ./ (2d); phib = (pp - pm) / (2d)
        dl = -phib + sum(psi .* Gb)
        # the Hessian part alone, against the difference of phi along the base flow's own change dx/dp = -Jv^-1 G_p
        dx = -(Fv \ Gb); t = d
        Lf.s.gam = typeof(Lf.s.gam)(gam + t * dx[end]); p1 = phi(Lf, x .+ t .* dx[1:N], v, w, lam, h)
        Lf.s.gam = typeof(Lf.s.gam)(gam - t * dx[end]); p2 = phi(Lf, x .- t .* dx[1:N], v, w, lam, h)
        Lf.s.gam = typeof(Lf.s.gam)(gam); setq!(Lf, x)
        hess_fd = (p1 - p2) / (2t); hess_ad = sum(g .* dx)
        tang = -phib - hess_fd                                  # the tangent route: no Jacobian differences, one real solve per parameter
        res[b] = (; dl, tang, explicit=-phib, implicit=sum(psi .* Gb), hess_fd, hess_ad)
        @printf("    tangent route (difference of phi along the base flow's change, explicit part added): %+.6e %+.6ei
", real(tang), imag(tang))
        @printf("d lambda / d %-5s adjoint %+.6e %+.6ei   (explicit part %+.3e %+.3ei, base-flow part %+.3e %+.3ei)\n", b, real(dl), imag(dl),
            real(-phib), imag(-phib), real(sum(psi .* Gb)), imag(sum(psi .* Gb)))
        @printf("    base-flow part two ways: g . dx/dp = %+.6e %+.6ei, difference of phi along dx/dp = %+.6e %+.6ei (relative difference %.1e)\n",
            real(hess_ad), imag(hess_ad), real(hess_fd), imag(hess_fd), abs(hess_ad - hess_fd) / abs(hess_fd)); flush(stdout)
    end
    @printf("in the usual units: d(growth rate)/d(incidence) = %+.5f U/c per degree, d(St)/d(incidence) = %+.5f per degree\n",
        real(res[:alpha].dl) / U, imag(res[:alpha].dl) / (2pi * U)); flush(stdout)
    fdres = Dict{Symbol,Any}()
    if get(kv, "fd", "true") == "true"
        for b in (:alpha, :mach)
            d = steps[b]; vals = ComplexF64[]
            for sgn in (1, -1)
                set_param!(Lv, xv, par(b, sgn * d)...)
                y, hist, _ = direct_newton!(Lv, copy(xv); steps=12, tol=1e-11, ref=REF, r=2, tol6=1e-9, verbose=false)
                Lp = frozen(Lv, y); Jp, _ = jacobian(Lp, y[1:N]; verbose=false); Mp = time_mass_matrix(Lp, y[1:N])
                l2, _, _, r2, _ = refine(Jp, Mp, lam, v; scale, left=false)
                @printf("  %s %+g: %d Newton steps, largest residual over cold %.1e; eigenvalue %+.8e %+.8ei (residual %.1e)\n", b, sgn * d, length(hist) - 1,
                    maximum(collect(residual_norms(Lv, residual(Lv, y)))[1:5] ./ REF[1:5]), real(l2), imag(l2), r2); flush(stdout)
                push!(vals, l2)
            end
            set_param!(Lv, xv, m0, al0)
            fd = (vals[1] - vals[2]) / (2d); curv = (vals[1] - 2lam + vals[2]) / 2; fdres[b] = (; fd, curv); a = res[b].dl
            tg = res[b].tang
            @printf("d lambda / d %-5s tangent route - FD: real part %.2e (relative %.1e), imaginary part %.2e (relative %.1e), modulus %.1e of |FD|
", b,
                real(tg - fd), abs(real(tg - fd)) / abs(real(fd)), imag(tg - fd), abs(imag(tg - fd)) / abs(imag(fd)), abs(tg - fd) / abs(fd))
            @printf("d lambda / d %-5s finite difference %+.6e %+.6ei | adjoint - FD: real part %.2e (relative %.1e), imaginary part %.2e (relative %.1e); second difference over first %.1e\n",
                b, real(fd), imag(fd), real(a - fd), abs(real(a - fd)) / abs(real(fd)), imag(a - fd), abs(imag(a - fd)) / abs(imag(fd)), abs(curv) / abs(fd * d)); flush(stdout)
        end
    end
    serialize(joinpath(@__DIR__, "results_modes", out * "_sens.jls"), (; job=R.job, level=R.level, mach=m0, alpha=al0, U, xv, lam, v, w, g, psi, res, fdres,
        eps=e, h, steps))
    println("END mode_sens ", ARGS[1])
end
