# read_gw.jl [suffix] : the GA(W)-1 sweeps of run_gw.sh, or with the suffix w those of run_sw.sh (results/page_points/<name><suffix>/lowspeed/*/result.toml) beside the tunnel (cases/gaw1_aileron20/measured_lift.csv) and scored by the rules GW1 to GW6 of the plan log, 30 Dec 2026 11:11.
# Largest lift: the highest settled point, and the top of the parabola through it and its two neighbours when both are settled (the sweep's step is 2 degrees); a sweep whose last settled point is its highest has no largest lift yet.
using TOML, Printf
const V = @__DIR__; const SUF = get(ARGS, 1, ""); const NAMES = Dict("g0"=>0, "g20"=>20, "gm20"=>-20, "g10"=>10, "gm10"=>-10, "g0p"=>0, "g20p"=>20, "g0n"=>0, "gm20n"=>-20)
const TOP = Dict(-20=>(1.053, 18.3), -10=>(1.293, 16.1), 0=>(1.538, 16.2), 10=>(1.740, 16.3), 20=>(1.906, 14.2)); const ZERO = Dict(-20=>-.486, -10=>-.168, 0=>.374, 10=>.691, 20=>.967)      # the tunnel: largest lift and its angle; lift at 0 incidence
const M = [parse.(Float64, split(l, ',')) for l in readlines(joinpath(V, "cases", "gaw1_aileron20", "measured_lift.csv"))[2:end]]
function measured(d, a); q = sort([(r[2], r[3]) for r in M if r[1] == d]); i = searchsortedlast(first.(q), a); 1 <= i < length(q) || return NaN; (x, y), (u, v) = q[i], q[i+1]; y + (v - y)*(a - x)/(u - x); end
const N0 = [parse.(Float64, split(l, ',')) for l in readlines(joinpath(V, "cases", "gaw1_aileron20", "nasa_tnd7428_grit_re2.csv"))[2:end]]      # the same section level in NASA's own tunnel (grit, Re 2.0 million); beside the table only, no rule uses it
nasa(a) = (i = searchsortedlast(first.(N0), a); 1 <= i < length(N0) ? N0[i][2] + (N0[i+1][2] - N0[i][2])*(a - N0[i][1])/(N0[i+1][1] - N0[i][1]) : NaN)
function sweep(n)
    p = joinpath(V, "results", "page_points", n*SUF, "lowspeed"); isdir(p) || return NamedTuple[]; o = NamedTuple[]
    for f in readdir(p; join=true); m = match(r"alpha_([+-][0-9.]+)$", f); m === nothing && continue; r = joinpath(f, "result.toml"); isfile(r) || (push!(o, (al=parse(Float64, m[1]), out="none", cl=NaN, cd=NaN, cm=NaN, steps=0, s=NaN, why="")); continue)
        q = TOML.parsefile(r); push!(o, (al=parse(Float64, m[1]), out=q["outcome"], cl=float(q["cl"]), cd=float(q["cd"]), cm=float(get(q, "cm", NaN)), steps=q["steps"], s=float(get(q, "march_wall_seconds", NaN)), why=first(string(get(q, "refusal", "")), 90))); end
    sort(o; by=x -> x.al)
end
function top(o)
    ok = [x for x in o if x.out == "STEADY"]; length(ok) < 3 && return nothing; i = argmax([x.cl for x in ok]); (i == 1 || i == length(ok)) && return (cl=ok[i].cl, al=ok[i].al, seen=false)
    a, b, c = ok[i-1], ok[i], ok[i+1]; s1 = (b.cl - a.cl)/(b.al - a.al); s2 = (c.cl - b.cl)/(c.al - b.al); k = (s2 - s1)/(c.al - a.al); k < 0 || return (cl=b.cl, al=b.al, seen=true); x = (a.al + b.al)/2 - s1/2k; (cl=b.cl + s1*(x - b.al) + k*(x - b.al)*(x - a.al), al=x, seen=true)
end
at0(o) = (i = findfirst(x -> x.al == 0 && x.out == "STEADY", o); i === nothing ? NaN : o[i].cl); mark(b) = b ? "met" : "MISSED"
const S = Dict(n => sweep(n) for n in keys(NAMES))
for n in ("g0", "g10", "g20", "gm10", "gm20", "g0p", "g20p", "g0n", "gm20n"); isempty(S[n]) && continue; println("\n", n, ": aileron ", NAMES[n], endswith(n, "p") ? ", without the correction" : ", with the correction")
    for x in S[n]; @printf("  %6.1f  lift %8.4f  tunnel %7.3f  difference %+.3f  drag %.5f  %-11s %4d steps %5.0f s %s\n", x.al, x.cl, measured(NAMES[n], x.al), x.cl - measured(NAMES[n], x.al), x.cd, x.out, x.steps, x.s, NAMES[n] == 0 && x.al >= 0 ? @sprintf("NASA %.3f, %+.3f ", nasa(x.al), x.cl - nasa(x.al))*x.why : x.why); end
    t = top(S[n]); t === nothing || endswith(n, "n") || (e = TOP[NAMES[n]]; @printf("  largest lift %.3f at %.1f%s; tunnel %.3f at %.1f: %+.1f %%, %+.1f degrees\n", t.cl, t.al, t.seen ? "" : " (still rising or first point)", e..., 100(t.cl/e[1] - 1), t.al - e[2])); end
println("\nRules (sweeps with the correction)"); T = Dict(NAMES[n] => top(S[n]) for n in ("g0", "g10", "g20", "gm10", "gm20") if top(S[n]) !== nothing); Z = Dict(NAMES[n] => at0(S[n]) for n in ("g0", "g10", "g20", "gm10", "gm20"))
for d in sort(collect(keys(T))); t = T[d]; @printf("GW1 %+3d: %s\n", d, !t.seen ? "no largest lift seen" : mark(abs(t.cl/TOP[d][1] - 1) <= .07 && abs(t.al - TOP[d][2]) <= 2.5)); end
haskey(T, 0) && for d in (-20, -10, 10, 20); haskey(T, d) || continue; g = T[d].cl - T[0].cl; e = TOP[d][1] - TOP[0][1]; @printf("GW2 %+3d: change of the largest lift %+.3f, tunnel %+.3f: %s\n", d, g, e, mark(abs(g - e) <= max(.15abs(e), .04))); end
for d in (-20, -10, 0, 10, 20); isnan(Z[d]) && continue; @printf("GW3 %+3d: lift at 0 incidence %.3f, tunnel %.3f: %s\n", d, Z[d], ZERO[d], mark(abs(Z[d] - ZERO[d]) <= (abs(d) == 20 ? .10 : .06))); end
isnan(Z[10] + Z[-10]) || @printf("GW4: from -10 to +10 degrees %.3f, tunnel 0.859: %s\n", Z[10] - Z[-10], mark(abs((Z[10] - Z[-10])/.859 - 1) <= .10))
for (n, e) in (("g0n", -.748), ("gm20n", -1.284)); o = [x for x in S[n] if x.out == "STEADY"]; length(o) < 2 && continue; i = findfirst(x -> x.al <= -11.99, o); j = findfirst(x -> x.al == -8, o); (i === nothing || j === nothing) && continue
    c = o[i].cl + (o[j].cl - o[i].cl)*(-11.8 - o[i].al)/(o[j].al - o[i].al); @printf("GW5 %s: lift at -11.8 degrees %.3f, tunnel %.3f: %s\n", n, c, e, mark(abs(c/e - 1) <= .07)); end
for n in ("g0", "g10", "g20", "gm10", "gm20"); t = top(S[n]); t === nothing && continue; b = [x.al for x in S[n] if x.al <= t.al + 1e-9 && x.out != "STEADY"]; println("GW6 ", n, ": ", isempty(b) ? "met so far" : "MISSED at $b"); end
