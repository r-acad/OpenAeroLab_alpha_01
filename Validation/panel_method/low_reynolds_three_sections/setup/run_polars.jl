# run_polars.jl <output folder> [section ...] : runs the polars of run.toml beside this file with the panel method JXfoil and writes <output folder>/polars.csv. One processor core, no graphics card.
#   julia --project=third_party/JXfoil <this file> my_results "SD7037"             from the repository's folder; without a name all sections
# Each angle starts from the last one that settled. Up from 0 degrees, then down; a branch ends after two angles in a row that did not settle, the upward one also when the lift has fallen 5 % below its top.
# equations: "rfoil" is the program's default, "xfoil" are XFOIL's own.
using JXfoil, TOML, Printf, Dates
length(ARGS) >= 1 || (println("run_polars.jl <output folder> [section ...]"); exit(2))
const HERE = @__DIR__; const R = TOML.parsefile(joinpath(HERE, "run.toml")); const OUT = mkpath(abspath(ARGS[1])); const ONLY = ARGS[2:end]
shape(p) = haskey(p, "file") ? load_airfoil(joinpath(HERE, p["file"])) : (n = p["naca"]; length(n) == 5 ? xfoil_naca5_airfoil(parse(Int, n)) : xfoil_naca4_airfoil(parse(Int, n)))
function branch(o, p, f, re, eq, angles)
    seed = nothing; lost = 0; top = -Inf
    for a in angles
        (lost >= 2 || (a > 0 && top > 0.2 && seed !== nothing && seed.cl < 0.95top)) && return
        q = solve_coupled_case_viscal(f, a; reynolds = re, ncrit = R["ncrit"], model = BLModelParams(equations = Symbol(eq)), continuation_seed = seed); ok = q.provenance.converged
        ok ? (seed = q; lost = 0; top = max(top, q.cl)) : (lost += 1)
        @printf(o, "%s,%.3e,%s,%.1f,%.5f,%.6f,%.5f,%s\n", p["name"], re, eq, a, q.cl, q.cd, q.cm_c4, ok ? "yes" : "no"); flush(o)
    end
end
open(joinpath(OUT, "polars.csv"), "w") do o
    println(o, "# JXfoil, run on ", Dates.format(now(), "yyyy-mm-dd HH:MM"), ", Julia ", VERSION, "\nsection,re,equations,alpha,cl,cd,cm_quarter,settled")
    for p in R["section"]
        isempty(ONLY) || p["name"] in ONLY || continue
        f = shape(p); for re in p["reynolds"], eq in R["equations"]; t = time(); foreach(A -> branch(o, p, f, re, eq, A), (0.0:1.0:R["highest"], -1.0:-1.0:R["lowest"])); @printf("%-16s Re %.3e %-5s %.0f s\n", p["name"], re, eq, time() - t); flush(stdout); end
    end
end
