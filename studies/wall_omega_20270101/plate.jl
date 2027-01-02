# The turbulent flat plate of NASA's Turbulence Modeling Resource ("2D Zero Pressure Gradient Flat Plate"): plate from x = 0 to 2, Reynolds number 5 million per unit length, on
# NASA's own grids. Writes friction.csv (wall friction at x = 0.97 and drag for each grid) and plate_<cells>.csv (friction along the plate). From the repository's folder:
#   julia --startup-file=no --threads=4 --project=solvers/pbcav_s1030/src/pbcav Validation/code_verification/flat_plate_nasa/setup/run.jl my_results [grids] [time|steady] [sst|sa]
# grids: 0, 1, 2, 3 or several with commas (816, 3264, 13056 and 52224 cells; default 0,1,2: about a quarter of an hour). time: marched in time (the way of the October 2026 runs, the default);
# steady: the steady mode that Airfoil Lab uses.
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
const GRIDS = length(ARGS) > 1 ? parse.(Int, split(ARGS[2], ',')) : [0, 1, 2]; const WAY = length(ARGS) > 2 ? ARGS[3] : "time"; const MODEL = Symbol(length(ARGS) > 3 ? ARGS[4] : "sst")
const STATION = 0.970084071; const mu = 1/5e6      # density 1, speed 1
"NASA's grid: 0 to 2 are every fourth, every second and every node of the 137 x 97 grid (so are NASA's own coarse grids); 3 is the 273 x 193 grid, kept packed."
function nodes(level)
    level <= 2 && ((X, Y) = P.read_plot3d_2d(joinpath("<workspace>/02_PRIVATE_PROJECT_DEVELOPMENT/TEMP_DELETEABLE/val1/Validation/code_verification/flat_plate_nasa/setup", "flatplate_clust2_2levelsdown_137x97.p2dfmt")); k = 2^(2 - level); return X[1:k:end, 1:k:end], Y[1:k:end, 1:k:end])
    f = tempname(); open(io -> run(pipeline(`gzip -dc $(joinpath("<workspace>/02_PRIVATE_PROJECT_DEVELOPMENT/TEMP_DELETEABLE/val1/Validation/code_verification/flat_plate_nasa/setup", "flatplate_clust2_1leveldown_273x193.p2dfmt.gz"))`; stdout=io)), f, "w"); q = P.read_plot3d_2d(f); rm(f); q
end
# inflow on the left, the outside pressure on the right and above, a frictionless wall ahead of the plate, the plate
side(tag, x, y) = tag == P.BT_W ? (P.BC_INLET, (1.0, 0.0, 0.0)) : tag in (P.BT_E, P.BT_N) ? (P.BC_PRESSURE_OUTLET, (0.0, 0.0, 0.0)) : x > 0 ? (P.BC_NOSLIP, (0.0, 0.0, 0.0)) : (P.BC_SLIP, (0.0, 0.0, 0.0))
R = Any[]
for level in GRIDS
    m = P.build_faces(P.quad_blocks(nodes(level)...; label="flat plate $level")); bc = P.bcset_faces(m; rule=side)
    # the inflow's turbulence is NASA's: k = 2.25e-7, omega = 125 for SST; 3 times the viscosity for Spalart-Allmaras (the solver's own inflow value)
    cfg = P.PBConfig(; mu, nonorth=1.0, turbulence=MODEL, sst_tu=sqrt(1.5e-7), sst_mut_ratio=0.009, wall_omega=Symbol(get(ENV,"WALL","v1")), dt=0.5, turb_coupling=:step, mom_tol=1e-6, theta_tol=1e-9, turb_tol=1e-8, n_outer_max=WAY == "time" ? 30 : 40, p_maxit=400)
    w = P.pbwork(m, bc, cfg); st = start(m, (x, y) -> (1.0, 0.0, 0.0)); P.init_turbulence!(st, m, bc, cfg; omega_start=:freestream, work=w); last_said = Ref(time())
    note = (s, rec, l) -> time() - last_said[] > 60 && (last_said[] = time(); say(@sprintf("  step %d: residuals %.1e %.1e %.1e", s.nstep, rec.steady, rec.steady_k, rec.steady_w)))
    r = WAY == "time" ? P.pbcav_run!(st, m, bc, cfg; wall_cap=7200.0, max_steps=2000, steady_tol=1e-6, turb_steady_tol=1e-7, work=w, on_step=note) :
        P.freeair_steady!(st, m, bc, cfg, P.FreeStream(; alpha=0.0); wall_cap=7200.0, vortex=nothing, max_steps=2000, steady_tol=1e-6, turb_steady_tol=1e-7, work=w, on_step=note)
    s = P.wall_shear(st, m, bc, cfg; L=2); i = searchsortedlast(s.x, STATION); a = (STATION - s.x[i])/(s.x[i+1] - s.x[i]); cf = (1 - a)*s.cf[i] + a*s.cf[i+1]; cd = 0.5*sum(s.cf.*Array(m.bSmag)[s.faces])
    push!(R, (m.nc, sqrt(1/m.nc), cf, cd, maximum(s.yplus), r.nstep, r.outcome, round(r.wall; digits=1))); say(@sprintf("%5d cells, %s, %s: %s after %d steps, %.0f s; friction at x = 0.97 %.6e, drag %.6e, largest y+ %.2f", m.nc, MODEL, WAY, r.outcome, r.nstep, r.wall, cf, cd, R[end][5]))
    table("friction.csv", "cells,h,cf_097,cd,yplus_largest,steps,outcome,seconds", R); table("plate_$(m.nc).csv", "x,cf,yplus", zip(s.x, s.cf, s.yplus))
end
