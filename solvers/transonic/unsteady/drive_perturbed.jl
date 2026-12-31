# Stage U5 (development notes section 60, S5-4): the time-accurate check of a global mode. The single-block solver is started from a
# converged steady state plus a small multiple of the real part of an eigenvector found by global_modes.jl, and marched in
# physical time (BDF2 dual time, the far-field vortex held): the lift must then oscillate at the mode's frequency and grow or
# decay at its rate. Writes results/<tag>/history.csv (read with decay_fit.jl, DECAY_DT = the step in c/U).
#   <flux env> julia --startup-file=no --threads=8 --project=src drive_perturbed.jl <modes file name in results_modes> [key=value ...]
#   keys: shift (1: which shift of the modes file), mode (1: which eigenvalue of that shift), eps (1e-3: largest velocity
#         disturbance over the free-stream speed), dt (0.1 c/U), tend (40 c/U), inner_max (25), inner_tol (1e-4), tag,
#         scale (10 Dec 2026, opt-in, ledger section 86: velocity = as before, default; density = eps is the largest density
#         disturbance over the free-stream density and the phase makes the largest density entry real, for modes that carry
#         density and temperature with no velocity, such as the fast wake modes of plain Roe in section 84)
include(joinpath(@__DIR__, "..", "exact", "exact_lin.jl"))
using Serialization, Printf
kv = Dict(split(a, '=')[1] => split(a, '=')[2] for a in ARGS[2:end]); num(k, d) = parse(Float64, get(kv, k, string(d)))
R = deserialize(joinpath(@__DIR__, "results_modes", ARGS[1] * ".jls"))
ish = Int(num("shift", 1)); imo = Int(num("mode", 1)); eps_u = num("eps", 1e-3); DTc = num("dt", 0.1); TEND = num("tend", 40.0)
tag = get(kv, "tag", ARGS[1] * "_pert"); OUT = joinpath(@__DIR__, "results", tag); mkpath(OUT)
L = load_job(joinpath(CAMPAIGN, R.job); level=R.level, vortex=false); s = L.s; U = hypot(Float64(s.uxi), Float64(s.uyi))
s.gam = typeof(s.gam)(R.gam)                                     # the far-field vortex of the base flow, held (not the job's)
lam = R.modes[ish].lambda[imo]; qh = R.modes[ish].vecs[imo]
SCALE = get(kv, "scale", "velocity"); SCALE in ("velocity", "density") || error("scale must be velocity or density")
q = reshape(qh, NV, s.NI, s.NJ)
if SCALE == "velocity"
    big = argmax(abs.(view(q, 2, :, :)) .+ abs.(view(q, 3, :, :)))
    qh = qh .* (conj(q[2, big]) / abs(q[2, big]))                # phase: the largest velocity entry real
    dx = real.(qh); sc = eps_u * U / maximum(hypot.(view(reshape(dx, NV, s.NI, s.NJ), 2, :, :), view(reshape(dx, NV, s.NI, s.NJ), 3, :, :)))
else
    big = argmax(abs.(view(q, 1, :, :)))
    qh = qh .* (conj(q[1, big]) / abs(q[1, big]))                # phase: the largest density entry real
    dx = real.(qh); sc = eps_u * Float64(s.rho_inf) / maximum(abs, view(reshape(dx, NV, s.NI, s.NJ), 1, :, :))
    println("(scale=density: the disturbance named below is eps of the free-stream DENSITY, not of the speed)")
end
x = R.x .+ sc .* dx
@printf("%s: mode with growth rate %+.5f U/c, St %.5f (residual %.1e); disturbance %.1e of the free-stream speed; dt %.3f c/U to t %.1f\n",
    R.job, real(lam) / U, imag(lam) / (2pi * U), R.modes[ish].res[imo], eps_u, DTc, TEND); flush(stdout)
setq!(L, R.x); eddy_viscosity!(L); cl0, cd0 = Float64.(M.loads_ka(s))
setq!(L, x); eddy_viscosity!(L); cl1, _ = Float64.(M.loads_ka(s))
@printf("base flow C_L %.7f, C_D %.7f; disturbed start C_L %.7f\n", cl0, cd0, cl1); flush(stdout)
tm = M.newton_time_init(s; dt=DTc / U); m = M.newton_rans_init(s; cfl=50.0, agg=(4, 4))
on_step(r) = r.step % 20 == 0 && (@printf("t %8.3f c/U  CL %.7f (base %+.2e)  inner %2d  res %.1e->%.1e\n", r.t * U, r.cl, r.cl - cl0, r.inner, r.first, r.final); flush(stdout))
isfile(joinpath(OUT, "history.csv")) && rm(joinpath(OUT, "history.csv"))
run = M.newton_time_march!(s, m, tm; nsteps=round(Int, TEND / DTc), csv=joinpath(OUT, "history.csv"), on_step, quiet=true,
    cfl=1e4, inner_max=Int(num("inner_max", 25)), inner_tol=num("inner_tol", 1e-4), blocks=:roe, delta=0.3, lintol=0.3, maxit=60, cfl_adapt=true)
serialize(joinpath(OUT, "info.jls"), (; job=R.job, lambda=lam, U, cl0, cd0, eps=eps_u, dt=DTc, scale=SCALE))
@printf("DONE: %d steps, %.0f s; expected growth rate %+.5f U/c and St %.5f\n", length(run.records), run.seconds, real(lam) / U, imag(lam) / (2pi * U))
