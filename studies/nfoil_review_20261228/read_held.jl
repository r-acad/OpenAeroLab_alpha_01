# read_held.jl: rules D2 and D3b on the held-out sections. Largest lift: the first maximum in 1-degree steps from 0 (the curve must fall by 0.5 % afterwards, else marked >)
using Printf; M = [split(l, ",") for l in eachline("measured/held_out.csv") if !startswith(l, "#")]
function top(P); k = 1; for i in 2:length(P); P[i][3] > P[k][3] ? (k = i) : P[i][3] < .995P[k][3] && return (P[k][3], P[k][2], ""); end; (P[k][3], P[k][2], ">"); end
S = Dict{String,Vector{Float64}}(); println("section   Re    measured |  plain: lift, error %, angle; smallest drag, error % |  new: the same | change of lift 5 deg below the stall")
for m in M; c, re, cm, am, dm = m[1], parse.(Float64, m[2:5])...; @printf("%5s %.1e  %.3f at %4.1f, %.4f", c, re, cm, am, dm); L = Dict()
    for e in ("xfoil", "rfoil"); f = "results/held_$(c)_$e.csv"; isfile(f) || (print(" | -"); continue); D = [parse.(Float64, split(l, ",")) for l in readlines(f)[2:end]]; D = [d for d in D if abs(d[1]/re - 1) < .02]; length(D) < 29 && (print(" | running"); continue)
        P = [d for d in sort(D, by = x -> x[2]) if d[2] >= 0 && d[5] == 1]; l, a, s = top(P); dd = minimum(d[4] for d in D if d[5] == 1); el = 100(l/cm - 1); ed = 100(dd/dm - 1); push!(get!(S, e*" lift", Float64[]), el); push!(get!(S, e*" drag", Float64[]), ed); L[e] = P
        @printf(" | %s%.3f %+5.1f at %2.0f; %.5f %+5.1f", s, l, el, a, dd, ed); s == ">" && print(" (rising)"); bad = count(d -> d[5] == 0, D); bad > 0 && print(" [$bad not converged]"); end
    if length(L) == 2; q = [100(b[3]/a[3] - 1) for a in L["xfoil"] for b in L["rfoil"] if a[2] == b[2] && 0 < a[2] <= am - 5 && a[3] > .2]; isempty(q) || (@printf(" | %+.2f %%", sum(q)/length(q)); push!(get!(S, "low", Float64[]), sum(q)/length(q))); end; println(); end
for k in sort(collect(keys(S))); v = S[k]; @printf("%-12s %2d cases: mean %+.2f %%, mean size %.2f %%, lowest %+.1f, highest %+.1f\n", k, length(v), sum(v)/length(v), sum(abs, v)/length(v), extrema(v)...); end
