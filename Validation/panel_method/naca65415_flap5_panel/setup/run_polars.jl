# run_polars.jl <output folder> [polar ...] : runs the polars of run.toml beside this file with the panel method JXfoil and writes <output folder>/polars.csv. One processor core, no graphics card.
#   julia --project=third_party/JXfoil <this file> my_results            from the repository's folder
# Each polar is run with each set of boundary-layer equations named in run.toml: "rfoil" is the program's default, "xfoil" are XFOIL's own.
using JXfoil, TOML, Printf, Dates
length(ARGS) >= 1 || (println("run_polars.jl <output folder> [polar ...]"); exit(2))
const HERE = @__DIR__; const R = TOML.parsefile(joinpath(HERE, "run.toml")); const OUT = mkpath(abspath(ARGS[1])); const ONLY = ARGS[2:end]
angles(p) = haskey(p, "alphas") ? Float64.(p["alphas"]) : collect(p["from"]:p["step"]:p["to"])
function section(p)
    f = load_airfoil(joinpath(HERE, p["section"])); f = JXfoil.Airfoil(splitext(p["section"])[1], f.x, f.y)
    haskey(p, "flap") && (f = deflect_flap(f, p["flap"]["hinge"], p["flap"]["angle"]; yhinge = get(p["flap"], "height", 0.5)))
    haskey(p, "panels") ? (repanel_airfoil(f; npan = p["panels"]), false) : (f, true)       # by default the solver puts 160 panels itself
end
open(joinpath(OUT, "polars.csv"), "w") do o
    println(o, "# JXfoil, run on ", Dates.format(now(), "yyyy-mm-dd HH:MM"), ", Julia ", VERSION, "\npolar,equations,alpha,cl,cd,cm_quarter,x_upper,x_lower,settled"); flush(o)
    for p in R["polar"], eq in get(p, "equations", R["equations"])
        isempty(ONLY) || p["name"] in ONLY || continue
        t = time(); f, rep = section(p); s = get(p, "strips", [1.0, 1.0])
        q = solve_coupled_polar_viscal(f, angles(p); reynolds = p["reynolds"], mach = get(p, "mach", 0.0), ncrit = get(p, "ncrit", 9.0), xtr_top = s[1], xtr_bot = s[2], sweep_anchor = 0.0, repanel = rep, model = BLModelParams(equations = Symbol(eq)))
        for r in q; @printf(o, "%s,%s,%.2f,%.5f,%.6f,%.5f,%.4f,%.4f,%s\n", p["name"], eq, r.alpha_deg, r.cl, r.cd, r.cm_c4, r.top_xtr, r.bot_xtr, r.provenance.converged ? "yes" : "no"); end
        flush(o); @printf("%-22s %-5s %3d angles, %d not settled, %.0f s\n", p["name"], eq, length(q), count(r -> !r.provenance.converged, q), time() - t); flush(stdout)
    end
end
