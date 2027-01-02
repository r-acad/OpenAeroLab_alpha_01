# The flow in a square box whose lid slides (lid-driven cavity), Reynolds number 100 or 1000, on n x n square cells, from rest until steady. Reads the lowest u on the vertical centre line
# and the highest and lowest v on the horizontal one, each by a parabola through the extreme cell and its neighbours. Writes extrema.csv, u_centre.csv, v_centre.csv, field_<cells>.csv
# and, for the zigzag check, odd_even.csv. From the repository's folder (65 and 129 cells: a few minutes; 257: 20 minutes at Re 100, 40 at Re 1000):
#   julia --startup-file=no --threads=4 --project=solvers/pbcav_s1030/src/pbcav Validation/code_verification/cavity_re1000/setup/run.jl my_results 1000 [cells a side, odd numbers ...]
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
const RE = parse(Int, ARGS[2]); const SIZES = length(ARGS) > 2 ? parse.(Int, ARGS[3:end]) : [65, 129]; all(isodd, SIZES) || error("odd numbers of cells, so that a column lies on the centre line")
function extremum(x, v, low)
    k = clamp(low ? argmin(v) : argmax(v), 2, length(v) - 1); a, b, c = x[k-1:k+1]; A, B, C = v[k-1:k+1]; d1 = (B - A)/(b - a); d2 = ((C - B)/(c - b) - d1)/(c - a); q = (a + b)/2 - d1/(2d2)
    q, A + d1*(q - a) + d2*(q - a)*(q - b)
end
R = Any[]; U = Any[]; W = Any[]; oe = Any[]
for n in SIZES
    m = P.box_mesh(n, n); bc = P.bcset(m; kinds=Dict(P.BT_W => P.BC_NOSLIP, P.BT_E => P.BC_NOSLIP, P.BT_S => P.BC_NOSLIP, P.BT_N => P.BC_MOVING_WALL), values=Dict(P.BT_N => (1.0, 0.0, 0.0)))
    cfg = P.PBConfig(; STEP..., mu=1/RE, dt=0.1, mom_tol=1e-7, theta_tol=1e-10, p_maxit=200); st = start(m, (x, y) -> (0.0, 0.0, 0.0))
    r = P.pbcav_run!(st, m, bc, cfg; wall_cap=28800.0, t_end=RE <= 100 ? 200.0 : 600.0, steady_tol=1e-8); u = reshape(now(st.ux), n, n); v = reshape(now(st.uy), n, n); c = (n + 1) ÷ 2; s = [0.0; ((1:n) .- 0.5)./n; 1.0]
    uc = [0.0; u[:, c]; 1.0]; vc = [0.0; v[c, :]; 0.0]; yu, lu = extremum(s, uc, true); xa, hv = extremum(s, vc, false); xb, lv = extremum(s, vc, true)
    append!(R, ((n, q, a, b, r.nstep, r.outcome, round(r.wall; digits=1)) for (q, a, b) in (("lowest u", lu, yu), ("highest v", hv, xa), ("lowest v", lv, xb)))); append!(U, zip(fill(n, n + 2), s, uc)); append!(W, zip(fill(n, n + 2), s, vc))
    say(@sprintf("Re %d, %3d x %3d cells: %s after %d steps, %.0f s; lowest u %.7f at y %.4f, highest v %.7f at x %.4f, lowest v %.7f at x %.4f", RE, n, n, r.outcome, r.nstep, r.wall, lu, yu, hv, xa, lv, xb))
    push!(oe, (n, P.oddeven_norm(m, bc, now(st.p), cfg).scored)); table("odd_even.csv", "cells,from_third_cell", oe); table("extrema.csv", "cells,quantity,value,place,steps,outcome,seconds", R)
    table("u_centre.csv", "cells,y,u", U); table("v_centre.csv", "cells,x,v", W); table("field_$n.csv", "x,y,u,v,p", zip(Array(m.xc), Array(m.yc), now(st.ux), now(st.uy), now(st.p)))
end
