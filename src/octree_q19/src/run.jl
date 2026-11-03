# Command line and case dispatch.
#   julia --project=src/octree_q19 src/octree_q19/main.jl --case <dir> [--build-only] [--resume]
# The case directory holds config.yaml and the STL; outputs go to <dir>/RESULTS as for the existing solver.

function main(args::Vector{String})
    case = ""; build_only = nothing; resume = false
    i = 1
    while i <= length(args)
        a = args[i]
        if a == "--case"
            i += 1; i <= length(args) || error("--case needs a directory"); case = args[i]
        elseif a == "--build-only"
            build_only = true
        elseif a == "--resume"
            resume = true
        elseif a == "--help" || a == "-h"
            println("usage: main.jl --case <dir> [--build-only] [--resume]"); return 0
        else
            error("unknown argument $a")
        end
        i += 1
    end
    isempty(case) && error("--case <dir> is required")
    isdir(case) || error("no such case directory: $case")
    cfg = load_case(case; build_only=build_only)
    if cfg.build_only
        build_only_case(cfg)
        return 0
    end
    error("the time step of OctreeQ19 is not built yet (phase 2 of the plan); run with --build-only")
end
