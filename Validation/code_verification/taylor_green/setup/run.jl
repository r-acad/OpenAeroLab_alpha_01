# Decaying vortices (Taylor and Green): an exact unsteady solution of the Navier-Stokes equations in a periodic box,
#   u = -cos(2 pi x) sin(2 pi y) F,  v = sin(2 pi x) cos(2 pi y) F,  p = -(cos 4 pi x + cos 4 pi y) F^2/4,  F = exp(-8 pi^2 nu t),  nu = 0.01,
# so the kinetic energy falls at the rate 16 pi^2 nu = 1.579137. On distorted cells, time step 0.0025 (32/cells)^2, read between t = 0.1 and 0.5. Writes decay.csv and energy.csv.
# From the repository's folder (16 to 128 cells a side: about 8 minutes; a second number behind a colon divides the time step, as in 64:4):
#   julia --startup-file=no --threads=4 --project=solvers/pbcav_s1030/src/pbcav Validation/code_verification/taylor_green/setup/run.jl my_results [cells a side ...]
using LinearAlgebra, Printf
BLAS.set_num_threads(1)
const SOLVER = get(ENV, "SOLVER", normpath(joinpath(@__DIR__, "..", "..", "..", "..", "solvers", "pbcav_s1030")))
include(joinpath(SOLVER, "src", "pbcav", "PBCav.jl")); using .PBCav; const P = PBCav
isempty(ARGS) && error("give a folder for the results"); const OUT = mkpath(abspath(ARGS[1]))
say(a...) = (println(a...); flush(stdout))
"A table: first line the column names, then one line a row."
table(name, head, rows) = open(io -> (println(io, head); foreach(r -> println(io, join((x isa AbstractFloat ? @sprintf("%.10g", x) : x for x in r), ",")), rows)), joinpath(OUT, name), "w")
"The solver's default scheme and coupled step, written out: second-order upwind convection, pressure and velocity solved together."
const STEP = (coupling=:coupled, cpl_eta=0.1, cpl_newton=true, cpl_abs=0.1, cpl_restart=30, cpl_maxit=300, cpl_au=0.8, cpl_sweeps=1, cpl_vcycles=1, rc_weight=:linear, rhie_chow=:on,
    predict_reject=true, n_outer_max=60, convection=:linear_upwind_unlimited, conv_gradient=:unit, nonorth=1.0)
now(a) = Array(P.lev(a, 2))      # the field at the newest time level, as a plain vector
function start(m, f); st = P.allocate_state(m); P.init_state!(st, m, f); st; end
const CASES = length(ARGS) > 1 ? [(q = parse.(Int, split(a, ':')); (q[1], length(q) > 1 ? q[2] : 1)) for a in ARGS[2:end]] : [(16, 1), (32, 1), (64, 1), (128, 1)]
const nu = 0.01; const RATE = 16pi^2*nu; R = Any[]; K = Any[]
exact(x, y, t) = (F = exp(-8pi^2*nu*t); (-cos(2pi*x)*sin(2pi*y)*F, sin(2pi*x)*cos(2pi*y)*F, -0.25*(cos(4pi*x) + cos(4pi*y))*F^2))
for (n, divide) in CASES
    dt = 2.5e-3*(32/n)^2/divide; m = P.build_faces(P.box_blocks(n, n; periodic=(true, true), distort=0.1)); bc = P.bcset(m; kinds=Dict{UInt8,P.BCKind}()); V = Array(m.vol)
    cfg = P.PBConfig(; STEP..., theta_drive=:zero_mean, mu=nu, dt, mom_tol=1e-9, theta_tol=1e-10, p_maxit=200, p_ref=exact(Array(m.xc)[1], Array(m.yc)[1], 0.0)[3])
    energy(s) = 0.5*sum(V.*(now(s.ux).^2 .+ now(s.uy).^2)); st = start(m, (x, y) -> exact(x, y, 0.0)); E = [(0.0, energy(st))]
    r = P.pbcav_run!(st, m, bc, cfg; wall_cap=7200.0, t_end=0.5, on_step=(s, a, b) -> push!(E, (s.t, energy(s)))); near(t) = E[argmin(abs.(first.(E) .- t))]; (ta, Ea), (tb, Eb) = near(0.1), near(0.5)
    s = log(Ea/Eb)/(tb - ta); push!(R, (n, 1/n, dt, s, RATE, 100*(s/RATE - 1), r.nstep, r.outcome, round(r.wall; digits=1)))
    say(@sprintf("%3d x %3d cells, time step %.3e: %s after %d steps, %.0f s; decay rate %.8f, exact %.8f, %+.5f %%", n, n, dt, r.outcome, r.nstep, r.wall, s, RATE, R[end][6]))
    divide == 1 && for t in 0:0.05:0.5; a = near(t); push!(K, (n, a[1], a[2]/E[1][2], exp(-RATE*a[1]))); end
    table("decay.csv", "cells,h,time_step,rate,rate_exact,error_percent,steps,outcome,seconds", R); table("energy.csv", "cells,t,energy,energy_exact", K)
end
S = filter(r -> isapprox(r[3], 2.5e-3*(32/r[1])^2), R); table("orders.csv", "cells,order", [(b[1], log(abs(a[6]/b[6]))/log(b[1]/a[1])) for (a, b) in zip(S[1:end-1], S[2:end])])
