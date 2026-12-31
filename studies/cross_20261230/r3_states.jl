# r3_states.jl : both readings of the wall pressures of stored converged flows (no flow runs)
using Printf
const K = normpath(joinpath(@__DIR__, "..", "ks_paper_20261114")); include(joinpath(K, "transition_en", "en_bl.jl")); include(joinpath(K, "transition_en", "en_low.jl"))
println("flow            older: upper, lower                    low-speed rule: upper, lower")
for (t, m, re, nc) in (("ten_a00", .15, 3e6, 9.0), ("ten_a02", .15, 3e6, 9.0), ("ten_a04", .15, 3e6, 9.0), ("ten_a06", .15, 3e6, 9.0), ("tenf_a02_L1", .15, 3e6, 9.0))
    R = [split(l, ',') for l in readlines(joinpath(K, "results", t, "surface.csv"))[2:end]]; x, y, cp = (parse.(Float64, getindex.(R, i)) for i in 1:3)
    a = en_transition(x, y, cp; mach=m, re, ncrit=nc); b = en_transition_low(x, y, cp; mach=m, re, ncrit=nc)
    @printf("%-12s  %.4f (%s) %.4f (%s)   %.4f (%s) %.4f (%s)\n", t, a.upper, a.how_upper, a.lower, a.how_lower, b.upper, b.how_upper, b.lower, b.how_lower)
end
