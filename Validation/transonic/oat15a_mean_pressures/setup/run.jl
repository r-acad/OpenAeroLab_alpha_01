# run.jl <output folder> <angle> : ONERA OAT15A, Mach 0.73, Re 3 million, with Airfoil Lab's implicit method, its standard mesh and its settings, without the browser.
# From the repository's folder (8 processor threads): LUDWIG_NEWTON_THREADS=8 OPENBLAS_NUM_THREADS=1 julia --startup-file=no -t1 --project=third_party/JXfoil Validation/transonic/oat15a_mean_pressures/setup/run.jl my_results 2.5
const ROOT = normpath(joinpath(@__DIR__, "..", "..", "..", "..")); const DIR = abspath(ARGS[1]); const ANGLE = parse(Float64, ARGS[2])
ENV["LUDWIG_PRIVATE_ROOT"] = mkpath(joinpath(DIR, "app_files")); ENV["AIRFOIL_WEB_WARM_PREVIEW"] = "0"; ENV["AIRFOIL_WEB_NO_BROWSER"] = "1"        # the app's own files go beside the results
include(joinpath(ROOT, "apps", "airfoil_web", "src", "server.jl")); const B = AirfoilWeb.CFDBackend
const SECTION = joinpath(@__DIR__, "onera_oat15a.dat")
flow = Dict{String,Any}("rans_method" => "newton", "cfd_steps" => 400, "cfd_n_foil" => 768, "cfd_n_wake" => 128, "cfd_n_normal" => 96, "mach" => 0.73, "reynolds" => 3e6, "alpha_deg" => ANGLE,
    "cfd_viscosity_model" => "sutherland", "cfd_freestream_temperature_k" => 271.0, "trip_upper" => 0.07, "trip_lower" => 0.07)
p = B._newton_point(Dict("airfoil" => Dict("kind" => "dat", "id" => basename(SECTION))), SECTION, flow, ANGLE, mkpath(joinpath(DIR, "point")), _ -> nothing, _ -> nothing)
println(p["status"], ": lift ", p["cl"], ", drag ", p["cd"], ", moment ", p["cm"])
