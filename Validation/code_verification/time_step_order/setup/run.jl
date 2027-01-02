# The order of the time scheme: the periodic box of 32 x 32 distorted cells with a made-up flow whose strength swings with time, 1 + 0.5 sin(2 pi t). The same mesh is marched to t = 0.5
# with five time steps, each half the one before. The differences between neighbours hold the time scheme's error alone; they must halve each time (first order, backward Euler).
# Writes differences.csv and orders.csv. From the repository's folder (about a minute):
#   julia --startup-file=no --threads=4 --project=solvers/pbcav_s1030/src/pbcav Validation/code_verification/time_step_order/setup/run.jl my_results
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
m = P.build_faces(P.box_blocks(32, 32; periodic=(true, true), distort=0.1)); bc = P.bcset(m; kinds=Dict{UInt8,P.BCKind}()); V = Array(m.vol); rms(x) = sqrt(sum(V.*x.^2)/sum(V))
f = P.mms_zero_mean(P.MMSTrig(; kpx=2pi, kpy=2pi, et=0.5, om=2pi, mu=0.01), m; t=0.0); S = Any[]; T = 0.5
for (k, tight) in ((0, 1), (1, 1), (2, 1), (3, 1), (4, 1), (4, 10))      # the last one again with goals ten times tighter: what the iterations leave must be far below the differences
    cfg = P.PBConfig(; STEP..., mu=f.mu, dt=0.02/2^k, mom_tol=1e-10/tight, theta_tol=1e-11/tight, p_maxit=200, mms=f, p_ref=P.mms_exact(f, Array(m.xc)[1], Array(m.yc)[1], 0.0)[3])
    st = start(m, (x, y) -> P.mms_exact(f, x, y, 0.0)); r = P.pbcav_run!(st, m, bc, cfg; wall_cap=3600.0, t_end=T); p = now(st.p); push!(S, (u=now(st.ux), v=now(st.uy), p=p .- sum(V.*p)/sum(V)))
    say(@sprintf("time step %.5f%s: %s after %d steps, %.0f s", cfg.dt, tight > 1 ? " with tighter goals" : "", r.outcome, r.nstep, r.wall))
end
D = [(0.02/2^k, (rms(S[k+1][q] .- S[k+2][q]) for q in (:u, :v, :p))...) for k in 0:3]; table("differences.csv", "time_step,u,v,p", D)
table("orders.csv", "time_step,quantity,order", [(D[k+1][1], q, log2(D[k][i+1]/D[k+1][i+1])) for k in 1:3 for (i, q) in enumerate(("u", "v", "p"))])
table("iteration_error.csv", "quantity,share_of_the_last_difference", [(q, rms(S[6][q] .- S[5][q])/D[4][i+1]) for (i, q) in enumerate((:u, :v, :p))]); foreach(d -> say(d), D)
