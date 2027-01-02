# run_elements.jl <case> <output folder> <cuda|cpu|mesh> [layout [angle ...]] : repeats the runs of a case with a slat or slotted flaps (used by every such case of this area)
#   julia --startup-file=no --threads=4 --project=solvers/pbcav_s1030/src/pbcav Validation/controls_and_flaps/30p30n_lift/setup/run_elements.jl controls_and_flaps/30p30n_lift my_results cuda
# Reads <case>/setup/run.toml and the outlines it names, makes the mesh with the solver's own mesh maker and sweeps the angles in their order (elements_sweep); writes loads.csv and one surface file for each angle.
# cuda: an NVIDIA card. cpu: the processor, slower by ten times or more. mesh: makes the mesh, prints its size and stops.
using TOML, Printf
length(ARGS) >= 3 && ARGS[3] in ("cuda", "cpu", "mesh") || (println("run_elements.jl <case> <output folder> <cuda|cpu|mesh> [layout [angle ...]]"); exit(2))
const REPO = normpath(joinpath(@__DIR__, "..", "..", "..", "..")); const SOLVER = joinpath(REPO, "solvers", "pbcav_s1030"); const APP = joinpath(REPO, "apps", "airfoil_web", "src"); const GPU = ARGS[3] == "cuda"
const S = joinpath(REPO, "Validation", ARGS[1], "setup"); const R = TOML.parsefile(joinpath(S, "run.toml")); const OUT = mkpath(abspath(ARGS[2]))
if GPU
    filter!(p -> p != "@v#.#", LOAD_PATH); include(joinpath(APP, "gpu_lock.jl")); include(joinpath(APP, "lowspeed_native_loader.jl")); const LOADED = AirfoilLowSpeedNative.load_native(SOLVER; gpu=true); const P = LOADED.native; using CUDA
else
    include(joinpath(SOLVER, "src", "pbcav", "PBCav.jl")); const P = PBCav
end
"The outlines of a layout: element, x, y; from the lower corner of the trailing edge round the nose to the upper corner."
function outlines(file)
    L = [split(l, ',') for l in readlines(joinpath(S, file)) if !isempty(strip(l)) && !startswith(l, '#')][2:end]; n = parse.(Int, first.(L)); xy(k, c) = [parse(Float64, L[i][c]) for i in eachindex(L) if n[i] == k]
    [P.element_outline(xy(k, 2), xy(k, 3); tol=2e-6) for k in 1:maximum(n)]
end
knobs() = P.read_knobs(merge(Dict("PB_DOMAIN" => "freeair", "PB_STOP" => "run", "PB_START" => "kutta", "PB_VORTEX" => "point", "PB_MARCH" => "steady", "PB_TURBULENCE" => get(R, "turbulence", "sst"), "PB_ALPHA" => "0", "PB_FOIL" => joinpath(SOLVER, "tools", "naca0012_tmr_sharp_app1201.dat"),
    "PB_STEADY_TOL" => "1e-6", "PB_TURB_STEADY_TOL" => "1e-7", "PB_MAX_STEPS" => "2000", "PB_N_OUTER_MAX" => "40", "PB_DT" => "0.25", "PB_VORTEX_EVERY" => "10", "PB_VORTEX_RELAX" => "0.5", "PB_CPL_VISC_NONORTH" => "jacobian", "PB_CPL_AU" => "mesh", "PB_CPL_RESTART" => "60",
    "PB_CPL_MAXIT" => "300", "PB_TURB_STEP_RELAX" => "0.5", "PB_TURB_OMEGA_BOUND" => "0.2", "PB_SST_TU_INF" => "0.01", "PB_SST_MUT_RATIO" => "10.0", "PB_WALL_CAP" => string(get(R, "seconds_an_angle", 900))), Dict{String,String}(get(R, "settings", Dict())), Dict("PB_RE" => string(R["reynolds"]))))[1]
function sweep(name, angles)
    L = R["layout"][name]; b = P.elements_mesh(outlines(L["outlines"]); label=name, fine=Float64(get(L, "fine", 1)), dn1=Float64(get(L, "first_row", 7e-6)), settings=fill(haskey(L, "rows") ? (; rows=Int(L["rows"])) : (;), L["elements"]))
    m = P.build_faces(b); @printf("%s: %d elements, %d cells, steepest face %.0f degrees\n", name, L["elements"], m.nc, maximum(m.theta)); flush(stdout); ARGS[3] == "mesh" && return
    f = joinpath(OUT, "loads_$name.csv"); write(f, "alpha,cl,cd,cd_pressure,cm_quarter,cells,steps,seconds,settled\n")
    function point(p, s)
        line = @sprintf("%.2f,%.5f,%.6f,%.6f,%.5f,%d,%d,%.0f,%s", p.alpha, p.loads.CL, p.loads.CD, p.loads.CDp, p.loads.CM, s.mesh.nc, p.nstep, p.wall, p.outcome === :STEADY ? "yes" : "no"); println(line); flush(stdout); open(io -> println(io, line), f, "a")
        P.write_surface_csv(joinpath(OUT, @sprintf("%s_%+06.2f.surface.csv", name, p.alpha)), P.surface_distribution(s.lw, s.mesh, s.fs))
    end
    GPU ? P.elements_sweep(b, knobs(), angles; backend=CUDABackend(), on_point=point) : P.elements_sweep(b, knobs(), angles; on_point=point)
end
function main()
    names = length(ARGS) > 3 ? [ARGS[4]] : sort(collect(keys(R["layout"])))
    for n in names; haskey(R["layout"], n) || error("no layout ", n, "; there are ", join(sort(collect(keys(R["layout"]))), ", ")); sweep(n, length(ARGS) > 4 ? parse.(Float64, ARGS[5:end]) : Float64.(R["layout"][n]["angles"])); end
end
if GPU
    AirfoilLowSpeedNative.attach_graphs!(LOADED, CUDA); const HELD = AirfoilLowSpeedNative.take_lock!(LOADED, "several elements, validation case")
    try; AirfoilGPULock.gate_wait(() -> P.gpu_gate("several elements")); Base.invokelatest(main); finally; AirfoilGPULock.release!(HELD); end
else
    Base.invokelatest(main)
end
