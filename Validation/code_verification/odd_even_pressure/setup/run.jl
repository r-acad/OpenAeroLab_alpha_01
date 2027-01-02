# The counter-test of the zigzag check: the closed box with a made-up exact flow, with the cure against cell-to-cell zigzag pressures (the momentum interpolation of the face velocity,
# Rhie and Chow 1983) switched OFF. A check that is worth anything must see the difference. Without the cure the run is expected to break off; the script says how far it came and what the
# pressure looks like there. (The zigzag content WITH the cure is written by the scripts of the cases mms_closed_box, mms_periodic_box and cavity_re100: odd_even.csv.)
# Writes without_cure.csv. From the repository's folder (128 cells: two minutes; 64: up to an hour):
#   julia --startup-file=no --threads=4 --project=solvers/pbcav_s1030/src/pbcav Validation/code_verification/odd_even_pressure/setup/run.jl my_results [cells a side ...]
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
const SIZES = length(ARGS) > 1 ? parse.(Int, ARGS[2:end]) : [128]; R = Any[]
for n in SIZES
    m = P.build_faces(P.box_blocks(n, n; distort=0.1)); f = P.MMSTrig(); exact(x, y) = P.mms_exact(f, x, y, 0.0); x, y = Array(m.xc), Array(m.yc); inner = min.(x, 1 .- x, y, 1 .- y) .>= 0.125
    bc = P.bcset(m; kinds=Dict(t => P.BC_INLET for t in (P.BT_W, P.BT_E, P.BT_S, P.BT_N))); P.set_bc_from_mms!(bc, m, f, 0.0)
    cfg = P.PBConfig(; STEP..., rhie_chow=:off, theta_drive=:zero_mean, mu=f.mu, dt=0.05, mom_tol=n <= 64 ? 1e-11 : 2e-11, theta_tol=n <= 64 ? 1e-11 : 1e-10, p_maxit=200, mms=f, p_ref=exact(x[1], y[1])[3])
    st = start(m, exact); r = P.pbcav_run!(st, m, bc, cfg; wall_cap=3600.0, t_end=200.0, steady_tol=n <= 64 ? 1e-10 : 2e-10); z(p) = P.oddeven_norm(m, bc, p, cfg; extra=inner).extra
    push!(R, (n, r.outcome, r.nstep, r.t, r.reason, z(now(st.p)), z(last.(exact.(x, y))), round(r.wall; digits=1))); say(R[end]); table("without_cure.csv", "cells,outcome,steps,time_reached,reason,inner_square,inner_square_exact_pressure,seconds", R)
end
