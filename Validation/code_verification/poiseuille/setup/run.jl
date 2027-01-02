# Channel flow driven by a constant force (Poiseuille): exact solution u = 4 y (1 - y), v = 0, uniform pressure (force 0.08, viscosity 0.01, channel height 1). On square cells the
# scheme's own exact answer is known by hand as well: the parabola plus h^2, with h the cell size. Periodic along the channel, from rest until steady. Writes errors.csv and profile.csv.
# From the repository's folder (about a minute):
#   julia --startup-file=no --threads=4 --project=solvers/pbcav_s1030/src/pbcav Validation/code_verification/poiseuille/setup/run.jl my_results [cells a side ...]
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
const SIZES = length(ARGS) > 1 ? parse.(Int, ARGS[2:end]) : [8, 16, 32, 64]
R = Any[]; prof = Any[]
for n in SIZES
    m = P.build_faces(P.box_blocks(n, n; periodic=(true, false))); f = P.MMSPoiseuille(; G=0.08, mu=0.01); bc = P.bcset(m; kinds=Dict(P.BT_S => P.BC_NOSLIP, P.BT_N => P.BC_NOSLIP)); h = 1/n
    gm, gc = n <= 16 ? (1e-13, 1e-12) : (5e-13, 1e-11); cfg = P.PBConfig(; STEP..., mu=0.01, dt=1.0, mom_tol=gm, theta_tol=gc, p_maxit=400, mms=f)
    st = start(m, (x, y) -> (0.0, 0.0, 0.0)); r = P.pbcav_run!(st, m, bc, cfg; wall_cap=3600.0, t_end=5000.0, steady_tol=1e-12)
    y, u, p = Array(m.yc), now(st.ux), now(st.p); e = u .- 4 .* y .* (1 .- y); push!(R, (n, h, maximum(abs, e), maximum(abs, e .- h^2), maximum(abs, now(st.uy)), maximum(p) - minimum(p), r.nstep, r.outcome, round(r.wall; digits=1)))
    say(@sprintf("%3d x %3d cells: %s after %d steps, %.0f s; largest error of u %.9e, h^2 %.9e, distance from the scheme's own exact answer %.1e; largest v %.1e", n, n, r.outcome, r.nstep, r.wall, R[end][3], h^2, R[end][4], R[end][5]))
    i = Array(m.ci) .== 1; append!(prof, ((n, a, b, 4a*(1 - a)) for (a, b) in zip(y[i], u[i])))
    table("errors.csv", "cells,h,u_largest,u_from_the_scheme's_own_answer,v_largest,p_spread,steps,outcome,seconds", R); table("profile.csv", "cells,y,u,u_exact", prof)
end
table("orders.csv", "cells,order", [(b[1], log(a[3]/b[3])/log(b[1]/a[1])) for (a, b) in zip(R[1:end-1], R[2:end])])
