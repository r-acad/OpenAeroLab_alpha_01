# One answer, several ways. Two checks that the answer does not hang on how the equations are solved:
#   1. the coupled step (pressure and velocity solved together, the solver's default) against the older step that solves them one after the other, on the two boxes with a made-up exact flow;
#   2. a lid-driven box of 16 x 16 distorted cells at Re 100, by the older step with time steps 0.01 and 100 and two relaxation factors: the steady flow must be the same.
# Writes procedures.csv and time_steps.csv. From the repository's folder (12 to 30 minutes):
#   julia --startup-file=no --threads=2 --project=solvers/pbcav_s1030/src/pbcav Validation/code_verification/one_answer_several_ways/setup/run.jl my_results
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
"Errors of u, v and p against exact(x, y): volume-weighted mean (root of the mean square) and worst cell. Pressure counts without its mean, which an incompressible flow leaves free."
function errors(m, st, exact)
    V = Array(m.vol); E = exact.(Array(m.xc), Array(m.yc)); e = [now(st.ux) .- getindex.(E, 1), now(st.uy) .- getindex.(E, 2), now(st.p) .- getindex.(E, 3)]
    e[3] .-= sum(V.*e[3])/sum(V); [sqrt(sum(V.*q.^2)/sum(V)) for q in e], [maximum(abs, q) for q in e]
end
"Orders of accuracy between neighbouring meshes, in the mean and at the worst cell."
function orders(name, R)
    rows = Any[]; for (a, b) in zip(R[1:end-1], R[2:end]), (k, q) in enumerate(("u", "v", "p")); push!(rows, (b.n, q, log(a.mean[k]/b.mean[k])/log(b.n/a.n), log(a.worst[k]/b.worst[k])/log(b.n/a.n))); end
    foreach(r -> say(@sprintf("  order to %3d cells, %s: %.3f in the mean, %.3f at the worst cell", r...)), rows); table(name, "cells,quantity,order_mean,order_worst", rows)
end
const OTHER = (; STEP..., coupling=:segregated, lambda_u=0.8, n_correctors=2, mom_sweeps=4)      # one after the other: a velocity step and two pressure corrections, repeated until both equations hold
R = Any[]
for closed in (true, false), n in (16, 32, 64)
    m = P.build_faces(P.box_blocks(n, n; periodic=(!closed, !closed), distort=0.1)); f = closed ? P.MMSTrig() : P.mms_zero_mean(P.MMSTrig(; kpx=2pi, kpy=2pi), m); exact(x, y) = P.mms_exact(f, x, y, 0.0)
    bc = P.bcset(m; kinds=closed ? Dict(t => P.BC_INLET for t in (P.BT_W, P.BT_E, P.BT_S, P.BT_N)) : Dict{UInt8,P.BCKind}()); closed && P.set_bc_from_mms!(bc, m, f, 0.0); S = Any[]
    for way in (STEP, OTHER)
        cfg = P.PBConfig(; way..., theta_drive=:zero_mean, mu=f.mu, dt=0.05, mom_tol=1e-11, theta_tol=1e-11, p_maxit=200, mms=f, p_ref=exact(Array(m.xc)[1], Array(m.yc)[1])[3])
        st = start(m, exact); r = P.pbcav_run!(st, m, bc, cfg; wall_cap=3600.0, t_end=200.0, steady_tol=1e-10); a, _ = errors(m, st, exact); push!(S, (; a, u=now(st.ux), v=now(st.uy), r))
        say(@sprintf("%s box, %2d x %2d cells, %s: %s after %d steps, %.0f s; mean errors %.6e %.6e %.6e", closed ? "closed" : "periodic", n, n, way.coupling, r.outcome, r.nstep, r.wall, a...))
    end
    push!(R, (closed ? "closed" : "periodic", n, S[1].a..., S[2].a..., maximum(abs.(S[2].a .- S[1].a)./S[1].a), max(maximum(abs, S[2].u .- S[1].u), maximum(abs, S[2].v .- S[1].v)), S[1].r.outcome, S[2].r.outcome))
    table("procedures.csv", "box,cells,u_together,v_together,p_together,u_in_turn,v_in_turn,p_in_turn,largest_difference_of_the_errors,largest_difference_of_the_velocity,outcome_together,outcome_in_turn", R)
end
m = P.box_mesh(16, 16; distort=0.05); bc = P.bcset(m; kinds=Dict(P.BT_W => P.BC_NOSLIP, P.BT_E => P.BC_NOSLIP, P.BT_S => P.BC_NOSLIP, P.BT_N => P.BC_MOVING_WALL), values=Dict(P.BT_N => (1.0, 0.0, 0.0))); D = Any[]
for weights in (:inverse_distance, :unit)      # of the gradient in the convection; :unit is the solver's default
    F = Any[]
    for dt in (1e-2, 1e2), relax in (0.9, 0.7)
        cfg = P.PBConfig(; OTHER..., conv_gradient=weights, mu=0.01, dt, lambda_u=relax, n_outer_max=1000, mom_tol=2.3e-13, theta_tol=1.3e-11, predict_reject=false, p_maxit=400)
        st = start(m, (x, y) -> (0.0, 0.0, 0.0)); r = P.pbcav_run!(st, m, bc, cfg; wall_cap=3600.0, t_end=dt < 1 ? 200.0 : 2e4, steady_tol=2.3e-12); push!(F, [now(st.F); now(st.Fb)])
        d = maximum(abs, F[end] .- F[1])/maximum(abs, F[1]); push!(D, (weights, dt, relax, r.nstep, r.outcome, d)); say(@sprintf("lid-driven box, gradient weights %s, time step %g, relaxation %.1f: %s after %d steps; largest difference of a face's flow rate from the first: %.2e", D[end][1:3]..., r.outcome, r.nstep, d))
    end
    table("time_steps.csv", "gradient_weights,time_step,relaxation,steps,outcome,largest_difference", D)
    say(@sprintf("  largest difference between any two of the four: %.3e", maximum(maximum(abs, a .- b)/maximum(abs, F[1]) for a in F for b in F)))
end
