# read.jl : rules N1 to N3 of PLAN.md on results/*.csv
using Printf
const R = [joinpath(@__DIR__, d) for d in (isempty(ARGS) ? ["results"] : ARGS)]; num(s) = something(tryparse(Float64, s), NaN)
cases = Dict{String,Dict{Tuple{Int,Float64},NamedTuple}}()
for r in R, f in filter(endswith(".csv"), readdir(r)); d = cases[f[1:end-4]] = Dict{Tuple{Int,Float64},NamedTuple}()
    for l in readlines(joinpath(r, f))[2:end]; c = split(l, ','); d[(parse(Int, c[1]), parse(Float64, c[2]))] = (last = num(c[3]), cl = num(c[5]), cd = num(c[6]), cp = num(c[8]), ok = c[11] == "true", s = num(c[12])); end; end
const S3 = (.15, .6, 1.2); spread(v) = maximum(v) - minimum(v); ref = Dict{String,NamedTuple}(); left = String[]
println("N1: the three spacings at 480 panels (limit: 0.5 % or 0.002 in lift, 1 % in drag)")
for k in sort(collect(keys(cases))); d = cases[k]; any(q.ok for q in values(d)) || (push!(left, k); println("  $k: settles at no setting, left out"); continue)
    q = [d[(480, c)] for c in S3]; m = (cl = sum(x.cl for x in q) / 3, cd = sum(x.cd for x in q) / 3, cp = sum(x.cp for x in q) / 3); dl = spread([x.cl for x in q]); dd = spread([x.cd for x in q]); ok = all(x.ok for x in q) && dl <= max(.005abs(m.cl), .002) && dd <= .01m.cd
    ok && (ref[k] = m); @printf("  %-22s lift %8.4f spread %.4f (%5.2f %%)  drag %.5f spread %5.2f %%  lowest Cp %8.3f spread %.3f  settled %d/3  %s\n", k, m.cl, dl, 100dl / max(abs(m.cl), 1e-9), m.cd, 100dd / m.cd, m.cp, spread([x.cp for x in q]), count(x.ok for x in q), ok ? "limit" : "NO LIMIT"); end
pairs_ = [(k, replace(k, r"_flap[+-]\d+" => "_flap0")) for k in keys(ref) if occursin(r"_flap[+-]", k)]; pairs_ = [(k, startswith(k, "0012") ? replace(b, "0012_flap0" => "0012") : b) for (k, b) in pairs_]; pairs_ = [p for p in pairs_ if haskey(ref, p[2])]
println("\nN2: setting: cases with a limit that miss 1 % lift (or 0.003), 1 % drag, 0.02 in lowest Cp; flap gains that miss 1 %; time against 160 panels")
base = sum(cases[k][(160, .15)].s for k in keys(ref)); list = []
for n in (120, 160, 240, 320, 480), c in S3; miss = String[]
    for (k, m) in sort(collect(ref); by = first); q = cases[k][(n, c)]; w = String[]; q.ok || push!(w, "not settled"); abs(q.cl - m.cl) <= max(.01abs(m.cl), .003) || push!(w, @sprintf("lift %+.1f %%", 100(q.cl / m.cl - 1))); abs(q.cd / m.cd - 1) <= .01 || push!(w, @sprintf("drag %+.1f %%", 100(q.cd / m.cd - 1))); abs(q.cp - m.cp) <= .02 || push!(w, @sprintf("Cp %+.3f", q.cp - m.cp)); isempty(w) || push!(miss, k * " " * join(w, ", ")); end
    for (k, b) in pairs_; g = cases[k][(n, c)].cl - cases[b][(n, c)].cl; r = ref[k].cl - ref[b].cl; abs(g / r - 1) <= .01 || push!(miss, @sprintf("gain %s %+.1f %%", k, 100(g / r - 1))); end
    t = sum(cases[k][(n, c)].s for k in keys(ref)) / base; push!(list, (n, c, t, isempty(miss))); @printf("  %3d panels, edge %.2f: %3d misses, time %.1f  %s\n", n, c, length(miss), t, join(first(miss, 6), " | ")); end
good = sort(filter(x -> x[4], list); by = x -> x[3]); println(isempty(good) ? "\nN2: no setting meets the rule" : @sprintf("\nN2: %d panels, edge %.2f, time %.1f -> %s", good[1][1], good[1][2], good[1][3], good[1][3] <= 2 ? "N3: default" : "N3: option")); println(length(cases), " of 40 cases read, $(length(ref)) with a limit, $(length(left)) left out")
