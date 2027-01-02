# The closed box with a made-up exact flow: a box of distorted cells, velocity given on all four sides, and a source in the momentum equations that makes
#   u = 0.3 + 0.5 sin X cos Y,  v = 0.2 - 0.5 cos X sin Y,  p = 0.25 cos(pi x) cos(pi y),   X = 2 pi (x - 0.1), Y = 2 pi (y + 0.05),  density 1, viscosity 0.01
# the exact steady flow. Writes errors.csv, orders.csv, odd_even.csv and field_<cells>.csv. From the repository's folder (16 to 128 cells a side: about 3 minutes; 256: about half an hour):
#   julia --startup-file=no --threads=4 --project=solvers/pbcav_s1030/src/pbcav Validation/code_verification/mms_closed_box/setup/run.jl my_results [cells a side ...]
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
const SIZES = length(ARGS) > 1 ? parse.(Int, ARGS[2:end]) : [16, 32, 64, 128]
# goals of a time step (momentum, continuity) and the residual that counts as steady; the finest meshes cannot be closed tighter in double precision
goals(n) = n <= 64 ? (1e-11, 1e-11, 1e-10) : n <= 128 ? (2e-11, 1e-10, 2e-10) : (5e-11, 1e-10, 5e-10)
R = Any[]; oe = Any[]
for n in SIZES
    m = P.build_faces(P.box_blocks(n, n; distort=0.1)); f = P.MMSTrig(); exact(x, y) = P.mms_exact(f, x, y, 0.0)
    bc = P.bcset(m; kinds=Dict(t => P.BC_INLET for t in (P.BT_W, P.BT_E, P.BT_S, P.BT_N))); P.set_bc_from_mms!(bc, m, f, 0.0)
    gm, gc, rest = goals(n); cfg = P.PBConfig(; STEP..., theta_drive=:zero_mean, mu=f.mu, dt=0.05, mom_tol=gm, theta_tol=gc, p_maxit=200, mms=f, p_ref=exact(Array(m.xc)[1], Array(m.yc)[1])[3])
    st = start(m, exact); r = P.pbcav_run!(st, m, bc, cfg; wall_cap=14400.0, t_end=200.0, steady_tol=rest); a, b = errors(m, st, exact)
    say(@sprintf("%3d x %3d cells: %s after %d steps, %.0f s; mean error u %.4e v %.4e p %.4e; worst %.4e %.4e %.4e", n, n, r.outcome, r.nstep, r.wall, a..., b...)); push!(R, (; n, mean=a, worst=b, r))
    # the share of cell-to-cell zigzag in the pressure: near the walls counted from the third cell on, and on the inner square 0.125 away from every wall, beside the exact pressure's own reading there
    x, y, p = Array(m.xc), Array(m.yc), now(st.p); inner = min.(x, 1 .- x, y, 1 .- y) .>= 0.125; pe = last.(exact.(x, y)); z = P.oddeven_norm(m, bc, p, cfg; extra=inner)
    push!(oe, (n, z.scored, z.extra, P.oddeven_norm(m, bc, pe, cfg; extra=inner).extra)); E = exact.(x, y)
    table("field_$n.csv", "i,j,x,y,u,v,p,u_exact,v_exact,p_exact", zip(Int.(Array(m.ci)), Int.(Array(m.cj)), x, y, now(st.ux), now(st.uy), p, getindex.(E, 1), getindex.(E, 2), pe))
    table("errors.csv", "cells,h,u_mean,v_mean,p_mean,u_worst,v_worst,p_worst,steps,outcome,seconds", [(q.n, 1/q.n, q.mean..., q.worst..., q.r.nstep, q.r.outcome, round(q.r.wall; digits=1)) for q in R])
    table("odd_even.csv", "cells,from_third_cell,inner_square,inner_square_exact_pressure", oe)
end
orders("orders.csv", R)
