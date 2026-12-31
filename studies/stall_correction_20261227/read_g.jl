# scratch_g.jl: set G (a1' = 0.29) read by rules G1 and G2 of Amendment 4, PLAN.md
include("table.jl")
R(sec, l, a) = (f = "results/runs/$(@sprintf("%s_m2900_%s_%05.2f", sec, l, a)).toml"; isfile(f) ? TOML.parsefile(f) : nothing)
for (sec, l) in (("nlf0416","turb"),("naca4412","turb"),("nlf0416","free"))
    println(sec, " ", l); best = (0.,0.)
    for a in (4.,8.,12.,13.,14.,15.,16.,17.)
        d = R(sec, l, a); d === nothing && continue; m = measured(sec, l, a); ok = d["outcome"] == "STEADY"
        println(@sprintf("  %4.1f  %s  %.4f  measured %.4f  %+.1f %%", a, ok ? "settled" : "NOT    ", d["cl"], m, 100*(d["cl"]/m - 1))); ok && d["cl"] > best[1] && (best = (d["cl"], a))
    end
    println("  largest settled ", best)
end
pts = [(0.275, 1.603), (0.29, R("nlf0416","turb",14.)["cl"]), (0.31, 1.929)]; t = 1.769
for i in 1:2; (a, x), (b, y) = pts[i], pts[i+1]; x <= t <= y && println("G1: a1* = ", a + (b-a)*(t-x)/(y-x), " -> ", round((a + (b-a)*(t-x)/(y-x))/0.0025)*0.0025); end
