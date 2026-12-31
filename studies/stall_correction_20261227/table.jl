# table.jl: the results of PLAN.md so far, beside the paper's (NLF(1)-0416) and the measured values; settled runs only count.
using TOML, Printf, DelimitedFiles
include("sep.jl"); const S0 = Dict("nlf0416" => "../laminar_design_20261226/results/d2/store/df377e90bb28f5e7_4a5d4ccdd15e_", "naca4412" => "../laminar_design_20261226/results/d1/store/7b47a81db7e15f90_86fc53705ece_")
rows(f) = [split(l, ',') for l in eachline(f) if !startswith(l, "#")][2:end]
const PAPER = Dict((("nlf0416", r[1] == "tripped" ? "turb" : "free", r[2] == "plain" ? "plain" : "griffin", round(parse(Float64, r[3]), digits=1))) => parse(Float64, r[4]) for r in rows("paper_fig9.csv") if r[2] != "measured")
function measured(sec, layer, a)      # straight line between the measured angles; the NACA 4412 was measured smooth only
    P = sort([(parse(Float64, r[3]), parse(Float64, r[4])) for r in rows("measured.csv") if r[1] == sec && r[2] == (sec == "naca4412" ? "free" : layer)]); i = findlast(p -> p[1] <= a, P)
    i === nothing || i == length(P) ? NaN : P[i][2] + (a - P[i][1])*(P[i+1][2] - P[i][2])/(P[i+1][1] - P[i][1])
end
"One run: of this study, else the stored run of the design study (plain only)."
function get1(sec, model, layer, a)
    f = "results/runs/$(@sprintf("%s_%s_%s_%05.2f", sec, model, layer, a)).toml"; isfile(f) || model != "plain" || (f = S0[sec]*@sprintf("%.6f_%s.toml", a, layer == "free" ? "n9" : "turb")); isfile(f) || return nothing
    d = TOML.parsefile(f); on = get(d, "sst_separation", [0.0, 0.0, 0.0])[1] > 0; on == (model != "plain") || error("$f: its model is not the one its name says"); c = [x for (x, r) in crossings(f*".surface.csv") if r]; (cl=d["cl"], cd=d["cd"], ok=d["outcome"] == "STEADY", sep=isempty(c) ? 1.0 : c[end] > .97 && length(c) > 1 ? c[end-1] : c[1], steps=d["steps"])
end
if abspath(PROGRAM_FILE) == @__FILE__
    for sec in ("nlf0416", "naca4412"), layer in ("turb", "free")
        println("\n", sec, layer == "turb" ? ", turbulent from the nose" : ", free transition (Ncrit 9)", "\nangle | plain: lift  (paper)  drag     separates | corrected: lift  (paper)  drag     separates | measured")
        T = Dict{String,Any}(); f(q) = q === nothing ? "   -   " : q.ok ? @sprintf("%.4f", q.cl) : @sprintf("(%.3f)", q.cl); pp(m, a) = (v = get(PAPER, (sec, layer, m, a), NaN); isnan(v) ? "       " : @sprintf("(%.3f)", v))
        for a in (4., 8., 10., 11., 12., 13., 14., 15., 16., 17., 18.)
            p, q = get1(sec, "plain", layer, a), get1(sec, "griffin", layer, a); p === q === nothing && continue; g(q) = q === nothing ? "   -         -  " : @sprintf("%.6f  %.3f", q.cd, q.sep)
            println(@sprintf("%5.1f | %7s %s %s | %7s %s %s | %.3f", a, f(p), pp("plain", a), g(p), f(q), pp("griffin", a), g(q), measured(sec, layer, a))); for (m, r) in (("plain", p), ("corrected", q)); r !== nothing && r.ok && r.cl > get(T, m, (0., 0.))[1] && (T[m] = (r.cl, a)); end
        end
        for m in ("plain", "corrected"); haskey(T, m) && println(@sprintf("  largest settled lift, %s: %.4f at %.0f", m, T[m]...)); end
    end
    println("(in brackets: did not settle)")
end
