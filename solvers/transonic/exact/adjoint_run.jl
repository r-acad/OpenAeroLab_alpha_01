# Stage 20 (development notes section 58): discrete adjoint of C_L and C_D about a stage-20 state, and its checks.
#   <flux env> julia --startup-file=no --threads=8 --project=src adjoint_run.jl <state tag> [key=value ...]
# The state tag names work/<tag>_state.jls (written by newton_run.jl; it records the job and the level).
# keys: fd (true: also re-converge at perturbed incidence and Mach number for the finite-difference reference),
#       dalpha (0.02 deg), dmach (1e-3 relative), out (the state tag)
# What it does:
#   1. the exact Jacobian J at the state, and its LU;
#   2. A-0, the dot-product test of the transposed solve;
#   3. adjoint solves J' lambda = dC/dq for C_L and C_D;
#   4. sensitivities to incidence and Mach number at fixed Reynolds number and fixed mesh:
#        dC/db = (partial C/partial b) - lambda . (partial G/partial b),
#      the partial derivatives by central differences of the residual and of the loads at fixed unknowns;
#   5. the same derivative by a forward (tangent) solve, dq/db = -J^-1 partial G/partial b;
#   6. (fd) the reference: central differences of solutions re-converged by the direct Newton iteration.
include(joinpath(@__DIR__, "exact_lin.jl"))
using Random
tag = ARGS[1]; kv = Dict(split(a, '=')[1] => split(a, '=')[2] for a in ARGS[2:end])
st = deserialize(joinpath(@__DIR__, "work", tag * "_state.jls"))
L = load_job(joinpath(CAMPAIGN, st.dir); level=st.level, vortex=isodd(length(st.x))); s = L.s
x = copy(st.x); N = nunk(L); setq!(L, x)
dalpha = parse(Float64, get(kv, "dalpha", "0.02")); dmach = parse(Float64, get(kv, "dmach", "1e-3")) * L.mach
out = get(kv, "out", tag)
@printf("%s: %s level 1/%d, %d unknowns; flux %s floor %s\n", tag, st.dir, st.level, N, get(ENV, "LUDWIG_KINETIC_FLUX", "default"), get(ENV, "LUDWIG_KINETIC_SHEAR_FLOOR", "-"))
R0 = residual(L, x); six = collect(residual_norms(L, R0)) ./ st.ref
@printf("state residual six/cold %s\n", string(round.(six; sigdigits=3)))
t0 = time(); J, _ = jacobian(L, x; verbose=false); tj = time() - t0
t0 = time(); Flu = direct_lu(J); tf = time() - t0
@printf("Jacobian %.0f s (%d nonzeros); LU %.0f s\n", tj, nnz(J), tf); flush(stdout)

# A-0: dot-product test, (J^-1 u) . w = u . (J^-T w)
Random.seed!(20261120); u = randn(N); w = randn(N)
a1 = dot(Flu \ u, w); a2 = dot(u, Flu' \ w)
@printf("A-0 dot-product test: %.12e and %.12e, relative difference %.2e\n", a1, a2, abs(a1 - a2) / abs(a1))

gl, gd = load_gradient(L, x)
t0 = time(); lamL = Flu' \ gl; lamD = Flu' \ gd; ta = time() - t0
@printf("two adjoint solves %.1f s; |J' lambda - g| / |g|: %.2e (CL), %.2e (CD)\n", ta, norm(J' * lamL .- gl) / norm(gl), norm(J' * lamD .- gd) / norm(gd))

"Set the freestream (Mach, incidence in degrees) at the job's Reynolds number; the unknowns stay x."
function set_param!(L, x, mach, alpha)
    L.mach = mach; L.alpha = alpha; set_conditions!(L.s, L.cond, L.set, mach, alpha); setq!(L, x)
end
m0, al0 = L.mach, L.alpha
function partials(b, db)             # (partial G / partial b, partial CL / partial b, partial CD / partial b) at fixed unknowns
    set_param!(L, x, b === :mach ? m0 + db : m0, b === :alpha ? al0 + db : al0); Rp = residual(L, x); lp = loads(L, x)
    set_param!(L, x, b === :mach ? m0 - db : m0, b === :alpha ? al0 - db : al0); Rm = residual(L, x); lm = loads(L, x)
    set_param!(L, x, m0, al0)
    (Rp .- Rm) ./ (2db), (lp[1] - lm[1]) / (2db), (lp[2] - lm[2]) / (2db)
end
res = Dict{Symbol,Any}()
for (b, db, unit) in ((:alpha, dalpha, "per degree"), (:mach, dmach, "per unit Mach"))
    Gb, clb, cdb = partials(b, db)
    adjL = clb - dot(lamL, Gb); adjD = cdb - dot(lamD, Gb)
    dq = -(Flu \ Gb); tanL = clb + dot(gl, dq); tanD = cdb + dot(gd, dq)
    res[b] = (; adjL, adjD, tanL, tanD, partialL=clb, partialD=cdb)
    @printf("d/d%s (%s): adjoint dCL %.10e dCD %.10e | tangent dCL %.10e dCD %.10e | explicit parts %.3e %.3e\n", b, unit, adjL, adjD, tanL, tanD, clb, cdb)
end
flush(stdout)
fdres = Dict{Symbol,Any}()
if get(kv, "fd", "true") == "true"
    for (b, db) in ((:alpha, dalpha), (:mach, dmach))
        vals = Tuple{Float64,Float64}[]
        for sgn in (1, -1)
            set_param!(L, x, b === :mach ? m0 + sgn * db : m0, b === :alpha ? al0 + sgn * db : al0)
            y, hist, _ = direct_newton!(L, copy(x); steps=12, tol=1e-11, ref=st.ref, verbose=false)
            sixy = collect(residual_norms(L, residual(L, y))) ./ st.ref
            @printf("  %s %+g: %d Newton steps, largest residual/cold %.1e, CL %.10f CD %.10f\n", b, sgn * db, length(hist) - 1, maximum(sixy), loads(L, y)...)
            push!(vals, loads(L, y))
        end
        set_param!(L, x, m0, al0)
        fL = (vals[1][1] - vals[2][1]) / (2db); fD = (vals[1][2] - vals[2][2]) / (2db)
        fdres[b] = (; fL, fD)
        r = res[b]
        @printf("d/d%s: finite difference dCL %.10e dCD %.10e | adjoint - FD: %.2e (CL, relative %.1e), %.2e (CD, relative %.1e)\n", b, fL, fD,
            r.adjL - fL, abs(r.adjL - fL) / max(abs(fL), 1e-300), r.adjD - fD, abs(r.adjD - fD) / max(abs(fD), 1e-300))
    end
end
serialize(joinpath(@__DIR__, "work", out * "_adjoint.jls"), (; tag, dir=st.dir, level=st.level, x, lamL, lamD, gl, gd, res, fdres, dalpha, dmach,
    NI=s.NI, NJ=s.NJ, NIW=s.NIW, NIF=s.NIF))
println("END adjoint ", tag)
