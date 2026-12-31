# Stage 20 (development notes sections 58-59): the stability spectrum of a steady state under the pseudo-time march.
# Linearised about a steady state, one step of the march at pseudo-time CFL number C, (D/C + J) dq = -G with D the local
# time-step matrix at CFL 1 (V/dtau times dU/dq on the flow rows, 1/dtau on the SST rows), multiplies an error component by
#   1 / (1 + C lambda),   J v = lambda D v.
# - Re(lambda) < 0: the steady state is unstable for small steps (explicit and CFL-limited marches).
# - |1 + C lambda| < 1: the implicit march at CFL C amplifies the mode; this is the disc of radius 1/C centred at -1/C.
#   Strongly unstable modes are outside it: a large implicit step damps them.
# mass=physical instead uses the physical-time mass matrix (V dU/dq, 1): J v = sigma Mass v, sigma in units of U_inf/c.
# Rows that are algebraic in the solver (prescribed wall omega, the vortex equation) have zero mass.
# Shift-invert Arnoldi: (J - s D)^-1 D has eigenvalues 1/(lambda - s), so it finds the eigenvalues nearest each shift s.
#   <flux env> julia --startup-file=no --threads=8 --project=src spectrum_run.jl <state tag> [key=value ...]
# keys: mass (local | physical), shifts (comma list; local default 0,-0.001,-0.01,-0.1,-1; physical 0,-0.1,-1,-10),
#       m (Krylov size, 80), cfl (the march's CFL for the disc test, 1000), out (state tag)
# The reconstruction gradient follows the saved state's `grad` (newton_run.jl key grad, 10 Dec 2026, ledger section 146); states
# saved before it carry none and are read with the solver's gradient, as before.
include(joinpath(@__DIR__, "exact_lin.jl"))
include(joinpath(@__DIR__, "grad_variants.jl"))   # definitions only; used under grad= (10 Dec 2026)
using Random
tag = ARGS[1]; kv = Dict(split(a, '=')[1] => split(a, '=')[2] for a in ARGS[2:end])
st = deserialize(joinpath(@__DIR__, "work", tag * "_state.jls"))
L = load_job(joinpath(CAMPAIGN, st.dir); level=st.level, vortex=isodd(length(st.x))); s = L.s
GRAD = hasproperty(st, :grad) ? st.grad : "lsq"
GRAD != "lsq" && apply_grad!(s, GRAD)
x = copy(st.x); N = nunk(L); setq!(L, x); m = parse(Int, get(kv, "m", "80")); out = get(kv, "out", tag)
mode = get(kv, "mass", "local"); C = parse(Float64, get(kv, "cfl", "1000"))
uinf = hypot(Float64(s.uxi), Float64(s.uyi))                  # chord 1: U_inf/c = uinf
unit = mode == "local" ? 1.0 : uinf
shifts = parse.(Float64, split(get(kv, "shifts", mode == "local" ? "0,-0.001,-0.01,-0.1,-1" : "0,-0.1,-1,-10"), ','))
six = collect(residual_norms(L, residual(L, x))) ./ st.ref
@printf("%s: %s level 1/%d, %d unknowns; flux %s floor %s; mass %s; state residual/cold %s\n", tag, st.dir, st.level, N,
    get(ENV, "LUDWIG_KINETIC_FLUX", "default"), get(ENV, "LUDWIG_KINETIC_SHEAR_FLOOR", "-"), mode, string(round.(six; sigdigits=2)))
tstart = time(); J, _ = jacobian(L, x; verbose=false)
Ms = mass_matrix(L, x)
d = ones(N)
if mode == "local"
    d0 = similar(s.dtf); setq!(L, x); M.newton_d0!(d0, s, 1.0)        # V/dtau at CFL 1
    for j in 1:s.NJ, i in 1:s.NI, v in 1:NV; d[v+NV*((i-1)+s.NI*(j-1))] = Float64(d0[i, j]) / Float64(s.vol[i, j]); end
end
for j in 1:min(2, s.NJ), i in s.NIW+1:s.NIW+s.NIF; d[6+NV*((i-1)+s.NI*(j-1))] = 0.0; end     # prescribed wall omega
L.vortex && (d[N] = 0.0)
Ms = spdiagm(0 => d) * Ms
@printf("Jacobian and mass matrix %.0f s\n", time() - tstart); flush(stdout)

"Arnoldi with full re-orthogonalisation; returns Ritz values, Ritz vectors (columns) and their residual estimates."
function arnoldi(op, n, m; seed=1)
    Random.seed!(seed); V = zeros(n, m + 1); H = zeros(m + 1, m)
    v = randn(n); V[:, 1] .= v ./ norm(v)
    for k in 1:m
        w = op(view(V, :, k))
        for _ in 1:2, i in 1:k
            h = dot(view(V, :, i), w); H[i, k] += h; w .-= h .* view(V, :, i)
        end
        H[k+1, k] = norm(w); H[k+1, k] < 1e-14 && (m = k; break)
        V[:, k+1] .= w ./ H[k+1, k]
    end
    E = eigen(H[1:m, 1:m]); res = abs.(H[m+1, m] .* E.vectors[m, :])
    E.values, V[:, 1:m] * E.vectors, res
end

function scan(J, Ms, shifts, unit, N, m)
    allv = Tuple{ComplexF64,Float64,Float64}[]; vecs_keep = Dict{ComplexF64,Vector{ComplexF64}}()
    for sh in shifts
        t0 = time(); sig0 = sh * unit
        Flu = direct_lu(J - sig0 * Ms)
        theta, vecs, res = arnoldi(v -> Flu \ (Ms * v), N, m)
        nconv = 0
        for (k, th) in enumerate(theta)
            abs(th) > 1e-12 || continue
            rel = res[k] / abs(th); rel < 1e-6 || continue
            sig = (sig0 + 1 / th) / unit; nconv += 1
            push!(allv, (sig, rel, sh)); vecs_keep[sig] = vecs[:, k]
        end
        @printf("shift %g: %d converged Ritz values (LU and %d solves: %.0f s)\n", sh, nconv, m, time() - t0); flush(stdout)
    end
    sort!(allv; by=t -> real(t[1]))
    uniq = Tuple{ComplexF64,Float64,Float64}[]
    for t in allv
        any(u -> abs(u[1] - t[1]) < 1e-5 * max(abs(t[1]), 1e-12), uniq) || push!(uniq, t)
    end
    uniq, vecs_keep
end
uniq, vecs_keep = scan(J, Ms, shifts, unit, N, m)
label = mode == "local" ? "lambda (local time step at CFL 1)" : "sigma c/U_inf"
println("eigenvalues ", label, " with the smallest real part (negative = unstable for small pseudo-time steps):")
for t in uniq[1:min(24, length(uniq))]
    extra = mode == "local" ? @sprintf("  march factor at CFL %g: %.3f", C, 1 / abs(1 + C * t[1])) : ""
    @printf("   %+.6e %+.6ei   (residual %.1e, shift %g)%s\n", real(t[1]), imag(t[1]), t[2], t[3], extra)
end
nneg = count(t -> real(t[1]) < 0, uniq)
if mode == "local"
    fac(c) = isempty(uniq) ? NaN : maximum(1 / abs(1 + c * t[1]) for t in uniq)
    ndisc(c) = count(t -> abs(1 + c * t[1]) < 1, uniq)
    @printf("SUMMARY %s (local): %d distinct converged eigenvalues; %d with negative real part (smallest %+.3e); amplified by the march: %d at CFL 10, %d at CFL 100, %d at CFL %g; largest march factor %.3f / %.3f / %.3f\n",
        tag, length(uniq), nneg, isempty(uniq) ? NaN : real(uniq[1][1]), ndisc(10), ndisc(100), ndisc(C), C, fac(10), fac(100), fac(C))
else
    @printf("SUMMARY %s (physical): %d distinct converged eigenvalues, %d with negative real part; smallest real part %+.4e, nearest to zero %.4e (units U_inf/c)\n",
        tag, length(uniq), nneg, isempty(uniq) ? NaN : real(uniq[1][1]), isempty(uniq) ? NaN : minimum(abs(t[1]) for t in uniq))
end
least = isempty(uniq) ? nothing : (; value=uniq[1][1], vec=vecs_keep[uniq[1][1]], shift=uniq[1][3])
serialize(joinpath(@__DIR__, "work", out * "_spectrum_" * mode * ".jls"), (; tag, dir=st.dir, level=st.level, mode, eig=uniq, shifts, m, cfl=C, least,
    NI=s.NI, NJ=s.NJ, NIW=s.NIW, NIF=s.NIF))
println("END spectrum ", tag)
