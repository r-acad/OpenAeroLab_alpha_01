# read_rest.jl : rules E1 to E3 from results/rest_*.txt. Six numbers a point: lift and moment by thickness, bump on top, incidence. Agreement: 1 % or 2e-4, whichever is wider.
using Printf
nums(s) = [parse(Float64, m.match) for m in eachmatch(r"(?<![\d.])[+-]\d+\.\d+", s)]
ok(a, b) = abs(a - b) <= max(.01abs(b), 2e-4)
function table(f, closed); D = Dict{String,Tuple{String,Vector{Float64}}}(); for l in eachline(joinpath(@__DIR__, "results", f)); k = closed ? l[1:10] : strip(l[1:42]); t = replace(l, r"\s+\d+ s$" => ""); t = closed ? split(t, '|'; limit=2)[2] : split(t, r"C_L\s+-?[\d.]+"; limit=2)[2]; D[k] = (t, nums(t)); end; D; end
Q = Dict{Tuple{String,String},Vector{Tuple{Float64,Float64,Float64,Bool}}}(); for l in eachline(joinpath(@__DIR__, "results", "rest_quot.txt")); m = match(r"^(.{38}) (.{12}) step (\S+)\s+lift (\S+)\s+moment (\S+)\s+(.*)$", l); push!(get!(Q, (strip(m[1]), strip(m[2])), []), (parse(Float64, m[3]), parse(Float64, m[4]), parse(Float64, m[5]), m[6] == "same stations")); end
quot(k) = (v = [begin S = filter(r -> r[4], Q[(k, d)]); length(S) >= 2 && abs(S[end][1+c] - S[end-1][1+c]) <= max(.003abs(S[end][1+c]), 1e-4) ? S[end][1+c] : NaN end for c in 1:2 for d in ("thickness", "bump on top", "incidence")]; v)
for (set, closed) in (("rest", false), ("rest_closed", true)); b, n, d = (table("$(set)_$x.txt", closed) for x in ("before", "now", "double"))
    for k in sort(collect(keys(n))); had = length(b[k][2]) == 6; has = length(n[k][2]) == 6; ref = length(d[k][2]) == 6 ? d[k][2] : !closed && haskey(Q, (k, "thickness")) ? quot(k) : Float64[]
        src = length(d[k][2]) == 6 ? "double copy" : isempty(ref) ? "none" : "differences"; w = isempty(ref) || !has ? NaN : maximum(abs(x - y)/max(abs(y), .02) for (x, y) in zip(n[k][2], ref))
        @printf("%-40s %-22s %-14s reference: %-12s largest deviation %.4f %%  %s\n", k, had ? "had derivatives" : "had none", had ? (b[k][1] == n[k][1] ? "identical" : "CHANGED") : has ? "now has them" : "still none", src, 100w, isempty(ref) ? "-" : all(ok.(n[k][2], ref)) ? "agrees" : "MISSES E2"); end; end
