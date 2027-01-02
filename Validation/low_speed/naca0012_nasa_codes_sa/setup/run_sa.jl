# run_sa.jl <output folder> <cpu or cuda> <standard, fine or check> <angle> ... : NACA 0012 (NASA's sharp shape), Re 6 million, turbulent from the nose, Spalart-Allmaras model
#   julia --startup-file=no Validation/low_speed/naca0012_nasa_codes_sa/setup/run_sa.jl my_results cpu standard 0 10 15
# Each angle runs the solver's own program (solvers/pbcav_s1030/tools/pbcav_driver.jl) in the steady mode and leaves its log, surface.csv and loads history in <output folder>/<mesh>_alpha_<angle>.
# "standard" is the mesh of this case (81,920 cells), "fine" has 127,232 cells, "check" only builds the standard mesh and reads the settings. Airfoil Lab offers no choice of this model.
length(ARGS) >= 4 || (println("run_sa.jl <output folder> <cpu or cuda> <standard, fine or check> <angle> ..."); exit(2))
const REPO = normpath(joinpath(@__DIR__, "..", "..", "..", "..")); const S = joinpath(REPO, "solvers", "pbcav_s1030"); out = abspath(ARGS[1]); backend, size = ARGS[2], ARGS[3]
mesh = size == "fine" ? Dict("PB_MESH"=>"640,134,1e-6,1.20,80,128", "PB_MESH_LE_DS"=>"1e-4", "PB_MESH_REMAP_LAW"=>"142,0,0", "PB_MESH_TE_DS"=>"5e-4") : Dict("PB_MESH"=>"448,128,4e-6,1.18,80,96", "PB_MESH_LE_DS"=>"2e-4", "PB_MESH_REMAP_LAW"=>"128,1.12,5")
bad = 0
for a in ARGS[4:end]
    dir = mkpath(joinpath(out, "$(size)_alpha_$(a)"))
    e = merge(mesh, Dict("PB_DOMAIN"=>"freeair", "PB_STOP"=>size == "check" ? "mesh" : "run", "PB_FOIL"=>joinpath(S, "tools", "naca0012_tmr_sharp_app1201.dat"), "PB_MESH_TE_BASE"=>"0", "PB_MESH_REMAP"=>"common",
        "PB_TURBULENCE"=>"sa", "PB_RE"=>"6e6", "PB_ALPHA"=>a, "PB_MARCH"=>"steady", "PB_START"=>"kutta", "PB_STEADY_TOL"=>"1e-6", "PB_TURB_STEADY_TOL"=>"1e-7", "PB_WALL_CAP"=>"5400", "PB_N_OUTER_MAX"=>"40", "PB_VORTEX"=>"point",
        "PB_CPL_AU"=>"mesh", "PB_CPL_RESTART"=>"60", "PB_CPL_MAXIT"=>"300", "PB_CPL_VISC_NONORTH"=>"jacobian", "PB_TURB_STEP_RELAX"=>"0.5", "PB_OUT_DIR"=>dir, "PB_OUTPUT_FIELDS"=>"off", "PB_OUTPUT_CHECKPOINT"=>"off"))
    backend == "cuda" && merge!(e, Dict("PB_BACKEND"=>"cuda", "PB_SPEED"=>"auto", "PB_LINE_SOLVER"=>"pcr_split"))
    cmd = `$(Base.julia_cmd()[1]) --startup-file=no --threads=$(get(ENV, "JULIA_NUM_THREADS", "2")) --project=$(joinpath(S, "src", "pbcav")) $(joinpath(S, "tools", "pbcav_driver.jl"))`
    ok = success(pipeline(setenv(cmd, merge(Dict(k=>v for (k, v) in ENV if !startswith(k, "PB_")), e)); stdout=joinpath(dir, "solver.log"), stderr=joinpath(dir, "solver.err"))); global bad += !ok
    for l in eachline(joinpath(dir, "solver.log")); startswith(l, "PB FREEAIR RESULT") && println("angle ", a, ": ", first(l, 400)); end; ok || println("angle ", a, " did not end steady; see ", joinpath(dir, "solver.log"))
end
exit(bad == 0 ? 0 : 1)
