# read_z1.jl : rules 1 to 8 of "Second stage for z1" (PLAN.md, 2027-01-01 21:02) on results/*.log. d = distance of z1 from f, e = distance of m from f.
using Printf
const R = joinpath(@__DIR__, "results"); const RUN = Dict{Tuple{String,String},NamedTuple}()
for f in filter(endswith(".log"), readdir(R; join=true)), l in eachline(f)
    c = match(r"^CASE (\S+)\s+level (\S+)\s+cells\s+(\d+)\s+(STEADY|INCOMPLETE)\s+(\d+) steps", l); c === nothing && continue
    g(k) = (x = match(Regex(k * raw"\s+(-?[\d.]+)"), l); parse(Float64, x[1])); t = match(r"tr (\S+)/(\S+)", l)
    RUN[(c[1], c[2])] = (ok=c[4] == "STEADY", cells=parse(Int, c[3]), steps=parse(Int, c[5]), cl=g(" CL"), cd=1e4g(" CD"), cdp=1e4g(" CDp"), up=g("cpmin_up"), lo=g("cpmin_lo"), tr=(parse(Float64, t[1]), parse(Float64, t[2])))
end
pick(names, lev) = (for n in names; haskey(RUN, (n, lev)) && return RUN[(n, lev)]; end; nothing)
failed = String[]; open_ = String[]; cost = [0., 0.]; far = Dict{String,Tuple{Float64,Float64}}()
println("case | steps m z1 f | pressure drag d (allowed) | total drag d (allowed) | lift d (allowed) | lowest pressure d (allowed) | stations d (allowed) | verdict        drag in counts")
for c in ("N4", "N10", "N14", "N16", "S6", "S10", "L1", "F4", "T00", "T10", "T15", "H1", "C12")
    m = pick((c * "_z1", c * "_now", c), "m"); z = pick((c * "_z1",), "z1"); f = pick((c * "_z1_f", c), "f"); any(isnothing, (m, z, f)) && (println(c, ": a run is missing"); push!(open_, c); continue)
    cost .+= (m.cells * m.steps, z.cells * z.steps); far[c] = (abs(m.cd - f.cd), abs(z.cd - f.cd)); D(g) = (abs(g(z) - g(f)), abs(g(m) - g(f))); w = String[]; s = String[]
    chk(name, d, lim, fmt) = (push!(s, Printf.format(Printf.Format("$fmt ($fmt)%s"), d, lim, d <= lim ? "" : " NO")); d <= lim || push!(w, name))
    d, e = D(x -> x.cdp); chk("2 pressure drag", d, max(e/2, .5, .02f.cdp), "%.2f"); d, e = D(x -> x.cd); chk("3 total drag", d, max(e, .01f.cd), "%.2f"); d, e = D(x -> x.cl); chk("4 lift", d, max(e, .002abs(f.cl)), "%.5f")
    for (n, q) in (("upper", x -> x.up), ("lower", x -> x.lo)); d, e = D(q); chk("5 lowest pressure, $n", d, max(e, .005abs(q(f))), "%.4f"); end
    isnan(f.tr[1]) || for i in 1:2; d, e = D(x -> x.tr[i]); chk("6 station $(i == 1 ? "upper" : "lower")", d, max(e, .01), "%.4f"); end
    m.ok && f.ok && !z.ok && push!(w, "1 z1 does not settle"); v = f.ok ? (isempty(w) ? "met" : "NOT MET: " * join(w, "; ")) : "no verdict, the finest mesh did not settle" * (isempty(w) ? "" : " (would miss " * join(w, "; ") * ")")
    f.ok ? (isempty(w) || push!(failed, c)) : push!(open_, c); println(c, " | ", m.steps, m.ok ? "" : "*", " ", z.steps, z.ok ? "" : "*", " ", f.steps, f.ok ? "" : "*", " | ", join(s, " | "), " | ", v)
end
@printf("rule 7: cells times steps of z1 over m's: %.2f (allowed 1.3)%s\n", cost[2]/cost[1], cost[2] <= 1.3cost[1] ? "" : " NO")
k = filter(c -> haskey(far, c), ["N4", "N10", "S6", "L1", "F4"]); a, b = sum(far[c][1] for c in k)/length(k), sum(far[c][2] for c in k)/length(k); @printf("rule 8: mean distance of the total drag from the finest over %s: m %.2f, z1 %.2f counts (at least halved: %s); without the flows whose finest run did not settle: %s\n", join(k, " "), a, b, b <= a/2, (q = setdiff(k, open_); @sprintf("m %.2f, z1 %.2f", sum(far[c][1] for c in q)/length(q), sum(far[c][2] for c in q)/length(q))))
println("\nFAILED: ", isempty(failed) ? "none" : join(failed, " "), "\nNO VERDICT: ", isempty(open_) ? "none" : join(open_, " "))
println("* = ended without settling\n\nFine (m) against the finest mesh, drag in counts and per cent, lift in per cent:"); for (c, x) in sort(collect(far)); f = pick((c * "_z1_f", c), "f"); m = pick((c * "_z1", c * "_now", c), "m"); @printf("  %-4s m %7.2f f %7.2f  %+5.1f %%   lift %+6.2f %%%s\n", c, m.cd, f.cd, 100(m.cd/f.cd - 1), abs(f.cl) > .01 ? 100(m.cl/f.cl - 1) : 0., f.ok ? "" : "   finest not settled"); end
