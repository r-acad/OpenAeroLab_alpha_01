# Command line, case dispatch and the time loop.
#   julia --project=src/octree_q19 src/octree_q19/main.jl --case <dir> [--build-only] [--resume]
# The case directory holds config.yaml and the STL; outputs go to <dir>/RESULTS as for the existing solver.

"Advance the state by one coarse step (single level for now; the recursive multi-level step is phase 3)."
function advance!(st::State; collect::Bool=false)
    nlevels(st.mesh) == 1 || error("multi-level stepping is not built yet (phase 3 of the plan)")
    step_level!(st, 1; collect=collect)
    swap_buffers!(st.levels[1])
    st.step += 1
    collect && reduce_forces!(st)
    st
end

"Inlet ramp of the existing solver's default profile: a smooth half-cosine from 0 to the target over ramp_steps."
function ramp_inlet!(st::State{T}) where T
    n = st.cfg.outputs.ramp_steps
    st.u_inlet = n <= 0 || st.step >= n ? st.u_target : st.u_target * T(0.5 * (1 - cos(pi * st.step / n)))
    st
end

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
