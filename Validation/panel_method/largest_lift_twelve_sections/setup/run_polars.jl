# run_polars.jl <output folder> [section ...] : runs the sections of reference/tr824.csv at their two Reynolds numbers with the panel method JXfoil and writes <output folder>/polars.csv. One processor core, no graphics card.
#   julia --project=third_party/JXfoil <this file> my_results "NACA 2412"            from the repository's folder; without a name all twelve sections
# Settings: sections.toml beside this file. All angles are run: 0 to 24 degrees up, then -1 to -4 down; each starts from the last one that settled.
# equations: "rfoil" is the program's default, "xfoil" are XFOIL's own.
using JXfoil, TOML, Printf, Dates
length(ARGS) >= 1 || (println("run_polars.jl <output folder> [section ...]"); exit(2))
const HERE = @__DIR__; const R = TOML.parsefile(joinpath(HERE, "sections.toml")); const OUT = mkpath(abspath(ARGS[1])); const ONLY = ARGS[2:end]
shape(n) = length(n) == 5 ? xfoil_naca5_airfoil(parse(Int, n)) : xfoil_naca4_airfoil(parse(Int, n))
const M = [split(l, ',') for l in eachline(joinpath(HERE, "..", "reference", "tr824.csv")) if !startswith(l, '#')][2:end]      # case, section, Reynolds number, ...
open(joinpath(OUT, "polars.csv"), "w") do o
    println(o, "# JXfoil, run on ", Dates.format(now(), "yyyy-mm-dd HH:MM"), ", Julia ", VERSION, "\nsection,re,equations,alpha,cl,cd,cm_quarter,settled")
    for n in [R["four_digits"]; R["five_digits"]], eq in R["equations"], m in M
        name = "NACA "*n; (m[2] == name && (isempty(ONLY) || name in ONLY)) || continue
        f = shape(n); re = parse(Float64, m[3]); t = time()
        for A in (0.0:1.0:24.0, -1.0:-1.0:-4.0); seed = nothing
            for a in A
                q = solve_coupled_case_viscal(f, a; reynolds = re, ncrit = R["ncrit"], model = BLModelParams(equations = Symbol(eq)), continuation_seed = seed); ok = q.provenance.converged; ok && (seed = q)
                @printf(o, "%s,%.3e,%s,%.1f,%.5f,%.6f,%.5f,%s\n", name, re, eq, a, q.cl, q.cd, q.cm_c4, ok ? "yes" : "no"); flush(o)
            end
        end
        @printf("%-12s Re %.2e %-5s %.0f s\n", name, re, eq, time() - t); flush(stdout)
    end
end
