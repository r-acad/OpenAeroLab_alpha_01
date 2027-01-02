# run_low_speed.jl <case> <output folder> [angle ...] : repeats the low-speed runs of a case (setup/run.toml) through Airfoil Lab's own program and writes <output folder>/loads.csv
#   julia --project=third_party/JXfoil Validation/tools/run_low_speed.jl low_speed/nlf0416_re4m my_results 0 4
# An NVIDIA card is used when run.toml says lowspeed_gpu = true.
using TOML, Printf
const REPO = normpath(joinpath(@__DIR__, "..", "..")); include(joinpath(REPO, "apps", "airfoil_web", "src", "server.jl")); const B = AirfoilWeb.CFDBackend
length(ARGS) >= 2 || (println("run_low_speed.jl <case> <output folder> [angle ...]"); exit(2))
const S = joinpath(REPO, "Validation", ARGS[1], "setup"); const r = TOML.parsefile(joinpath(S, "run.toml")); const out = abspath(ARGS[2]); mkpath(out)
angles = length(ARGS) > 2 ? parse.(Float64, ARGS[3:end]) : Float64.(r["alphas"]); flow = Dict{String,Any}(r["flow"]); case = Dict{String,Any}("airfoil"=>Dict{String,Any}("kind"=>"dat", "id"=>r["name"])); rows = String[]
for a in angles
    t = time(); d = mkpath(joinpath(out, @sprintf("alpha_%+07.3f", a)))
    p = try B._lowspeed_point(case, joinpath(S, r["section"]), flow, a, d, x->nothing, l->println("  ", l)) catch e; println("angle ", a, " failed: ", first(sprint(showerror, e), 300)); continue end
    push!(rows, join((a, p["cl"], p["cd"], get(p, "cm", ""), p["status"]), ',')); @printf("angle %.3f  lift %.4f  drag %.5f  %s  %.0f s\n", a, p["cl"], p["cd"], p["status"], time() - t)
    open(joinpath(out, "loads.csv"), "w") do f; println(f, "alpha,cl,cd,cm,status"); foreach(x->println(f, x), rows); end
end
