# run_without_friction.jl <output folder> : lift and moment without a boundary layer, three sections at Mach 0.3, 0.5 and 0.7 and 0, 2 and 4 degrees; writes <output folder>/without_friction.csv. One processor core, a few seconds.
#   julia --project=third_party/JXfoil <this file> my_results            from the repository's folder
using JXfoil, Printf, Dates
length(ARGS) >= 1 || (println("run_without_friction.jl <output folder>"); exit(2))
open(joinpath(mkpath(abspath(ARGS[1])), "without_friction.csv"), "w") do o
    println(o, "# JXfoil, run on ", Dates.format(now(), "yyyy-mm-dd HH:MM"), ", Julia ", VERSION, "\nsection,mach,alpha,cl,cm_quarter")
    for s in ("naca0012_sharp", "naca66mod312", "naca66mod_9percent"), m in (0.3, 0.5, 0.7), a in (0.0, 2.0, 4.0)
        r = solve_inviscid_case(load_airfoil(joinpath(@__DIR__, s*".dat")), a; mach = m); @printf(o, "%s,%.1f,%.1f,%.5f,%.5f\n", s, m, a, r.cl, r.cm_c4)
    end
end
