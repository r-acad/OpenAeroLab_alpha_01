# run_control.jl <case> <output folder> <run|check> [layout [angle ...]] : repeats the runs of a section with a plain control or a Gurney flap through Airfoil Lab's own program (used by several cases of this area)
#   julia --startup-file=no --threads=2 --project=third_party/JXfoil Validation/controls_and_flaps/gaw1_aileron20/setup/run_control.jl controls_and_flaps/gaw1_aileron20 my_results run
# Reads <case>/setup/run.toml: the section, [flow] as the app takes it, and one [layout.<name>] for each sweep: first, last and step of the angle of attack; control = angle of the control in degrees (hinge and height in [control]);
# [layout.<name>.flow] changes single settings of the flow. check: the app reads and checks the request, nothing is run.
using TOML, Printf
length(ARGS) >= 3 && ARGS[3] in ("run", "check") || (println("run_control.jl <case> <output folder> <run|check> [layout [angle ...]]"); exit(2))
const REPO = normpath(joinpath(@__DIR__, "..", "..", "..", "..")); include(joinpath(REPO, "apps", "airfoil_web", "src", "server.jl")); const A = AirfoilWeb; const B = A.CFDBackend
const S = joinpath(REPO, "Validation", ARGS[1], "setup"); const R = TOML.parsefile(joinpath(S, "run.toml")); const OUT = mkpath(abspath(ARGS[2]))
function sweep(name, angles)
    L = R["layout"][name]; file = get(L, "section", get(R, "section", "")); r = [parse.(Float64, split(l)) for l in readlines(joinpath(S, file))[2:end] if !isempty(strip(l))]
    foil = Dict{String,Any}("kind"=>"dat", "id"=>basename(file), "coordinates"=>Dict("x"=>first.(r), "y"=>last.(r))); d = Float64(get(L, "control", 0))
    d == 0 || (foil["control"] = merge(Dict{String,Any}(R["control"]), Dict{String,Any}("angle_deg"=>d))); flow = merge(Dict{String,Any}(R["flow"]), Dict{String,Any}(get(L, "flow", Dict()))); rows = String[]
    groups = isempty(angles) ? [(L["first"], L["last"], L["step"])] : [(a, a, 0) for a in angles]
    for (a, b, h) in groups
        flow["alpha_deg"] = Float64(a); q = Dict{String,Any}("enabled"=>a != b, "start"=>Float64(a), "stop"=>Float64(b), "step"=>Float64(h))
        c = A._validated_case(Dict("airfoil"=>deepcopy(foil), "backends"=>["lowspeed"], "flow"=>copy(flow), "sweep"=>q)); println(name, ": angles ", join(c["alphas"], ' ')); ARGS[3] == "check" && continue
        out = mkpath(joinpath(OUT, name)); c["airfoil"]["path"] = joinpath(out, "airfoil.dat"); x, y = c["airfoil"]["coordinates"]["x"], c["airfoil"]["coordinates"]["y"]; open(io -> (println(io, c["airfoil"]["id"]); foreach((u, v) -> println(io, u, " ", v), x, y)), c["airfoil"]["path"], "w")
        for p in B.run_case(c, "lowspeed", out)["points"]
            push!(rows, join((p["alpha_deg"], get(p, "cl", ""), get(p, "cd", ""), get(p, "cm", ""), get(p, "status", "")), ',')); println(name, "  ", rows[end], "  ", first(string(get(p, "error", "")), 200)); flush(stdout)
        end
        open(io -> (println(io, "alpha,cl,cd,cm,status"); foreach(l -> println(io, l), rows)), joinpath(OUT, "loads_$name.csv"), "w")
    end
end
for n in (length(ARGS) > 3 ? [ARGS[4]] : sort(collect(keys(R["layout"])))); haskey(R["layout"], n) || error("no layout ", n, "; there are ", join(sort(collect(keys(R["layout"]))), ", ")); sweep(n, parse.(Float64, ARGS[5:end])); end
