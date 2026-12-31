# drag.jl: rule L6 of PLAN.md (Amendment 4 and the entry that makes it exact): computed drag against the measured drag at the same lift. julia --startup-file=no drag.jl
using TOML, Printf, Statistics
const H = @__DIR__
const CASES = [(1, "NLF(1)-0416", "nlf0416", "nlf0416", ["free"], 4:2:8), (3, "NACA 4412", "naca4412", "naca4412", ["free"], 4:2:8), (4, "NACA 0012", "0012", "naca0012", ["grit80", "grit120", "grit180"], 8:2:12),
               (5, "S814", "s814", "s814", ["free"], 4:2:8), (6, "S805", "s805", "s805", ["free"], 4:2:8), (7, "NACA 63(3)-618", "618", "naca633618", ["free"], 4:2:8)]
const M = [split(l, ',') for l in eachline(joinpath(H, "measured_drag.csv")) if !startswith(l, "#") && !startswith(l, "section")]
function measured(sec, layer, cl)                                        # drag at this lift, and the distance in lift between the two points used
    P = sort([(parse(Float64, r[5]), parse(Float64, r[6])) for r in M if r[1] == sec && r[2] == layer]); i = findlast(p -> p[1] <= cl, P)
    (i === nothing || i == length(P)) && return NaN, NaN; (x, y), (u, v) = P[i], P[i+1]; y + (v - y)*(cl - x)/(u - x), u - x
end
E = Dict{Tuple{Int,String},Vector{Tuple{Float64,Bool}}}()
for (n, name, f, sec, layers, A) in CASES
    println("\n$n $name")
    for m in ("plain", "griffin", "m2900")
        print(rpad("  $m", 10)); E[n, m] = []
        for a in A
            p = joinpath(H, "results", "runs_m", @sprintf("%s_%s_%05.2f.toml", f, m, a)); isfile(p) || (print("  $(a): not run"); continue); r = TOML.parsefile(p); r["outcome"] == "STEADY" || (print("  $(a): not settled"); continue)
            Q = [measured(sec, l, r["cl"]) for l in layers]; d = mean(first.(Q)); gap = sec == "naca4412" && 1.03 < r["cl"] < 1.17; isnan(d) && (print("  $(a): outside the measured lifts"); continue)
            push!(E[n, m], (100*(r["cd"]/d - 1), gap)); @printf("  %2d: lift %.3f %.5f/%.5f %+5.1f %%%s", a, r["cl"], r["cd"], d, 100*(r["cd"]/d - 1), gap ? " (gap)" : "")
        end; println()
    end
end
for (title, keep) in (("all angles", x -> true), ("without the angles in the 4412's gap", x -> !x[2]))
    println("\n$title: mean absolute error of the drag per case"); W = Dict((n, m) => mean(abs(x[1]) for x in E[n, m] if keep(x)) for (n, m) in keys(E))
    for m in ("plain", "griffin", "m2900"); v = [W[c[1], m] for c in CASES]; @printf("  %-8s %s   mean %.1f %%\n", m, join([@sprintf("%d: %4.1f", c[1], W[c[1], m]) for c in CASES], "  "), mean(v)); end
    d = [W[c[1], "griffin"] - W[c[1], "plain"] for c in CASES]; @printf("  published less plain: mean %+.1f points (1 allowed), worst case %+.1f (5 allowed): %s\n", mean(d), maximum(d), mean(d) <= 1 && maximum(d) <= 5 ? "MET" : "NOT MET")
end
