# read.jl: PLAN.md rules S1 to S3 on results/*.csv
using Printf, Statistics; include("cases.jl"); const ORD = ["nlf0416", "naca4412", "0012", "s814", "s805", "618", "du97"]
tab(f) = isfile(f) ? [parse.(Float64, split(l, ",")) for l in readlines(f)[2:end]] : Vector{Float64}[]
# first maximum: the lift falls afterwards by 0.5 % before it exceeds it again; else still rising (lower bound)
function top(P); m = 0; for i in eachindex(P); (m == 0 || P[i][2] > P[m][2]) && (m = i); P[i][2] < .995P[m][2] && return (P[m][2], P[m][1], true); end; (P[m][2], P[m][1], false); end
E = Dict(f => Float64[] for f in keys(FORMS)); DA = Dict(f => Float64[] for f in keys(FORMS)); L = Dict(f => Float64[] for f in keys(FORMS)); TT = Float64[]
for c in ORD; _, re, _, _, m, am = CASES[c]; B = [p for p in tab("results/free_$(c)_base.csv") if p[7] == 1]; isempty(B) && continue
    @printf("%-9s Re %.1e measured %.3f at %4.1f |", c, re, m, am)
    for f in ("base", "ab", "k", "abk"); A = tab("results/free_$(c)_$f.csv"); append!(TT, [p[8] for p in A[min(2, end):end]]); P = [p for p in A if p[7] == 1]; length(P) < 3 && continue; t, a, ok = top(P)
        push!(E[f], 100(t/m - 1)); push!(DA[f], a - am); lo = [100(p[2]/q[2] - 1) for p in P for q in B if p[1] == q[1] && p[1] <= am - 5 && p[1] >= 2]; append!(L[f], lo)
        @printf(" %s %.3f at %g%s %+.1f %% |", f, t, a, ok ? "" : " (rising)", E[f][end]); end; println(); end
println(); for f in ("base", "ab", "k", "abk"); isempty(E[f]) && continue; @printf("%-5s %d cases: mean size of the error %.1f %%, mean %+.1f, worst low %+.1f, worst high %+.1f; angle of the largest lift %+.1f deg on average (size %.1f); lift 5 deg below the stall changes by %+.2f %%\n", f, length(E[f]), mean(abs, E[f]), mean(E[f]), minimum(E[f]), maximum(E[f]), mean(DA[f]), mean(abs, DA[f]), mean(L[f])); end
println("\nDrag with the tunnel's strips, calculated against measured at equal lift (plain / corrected), %"); G = Dict{String,Vector{Float64}}(); M = [split(l, ",") for l in eachline("../stall_test_set_20261227/measured_drag_tripped.csv") if !startswith(l, "#")]
for c in ("nlf0416", "naca4412", "618", "s805", "s814"); _, _, _, tag, sec = TRIPS[c]; @printf("%-9s", c)
    for f in ("base", "abk"); P = [p for p in tab("results/trip_$(c)_$f.csv") if p[7] == 1]; isempty(P) && continue; i = argmax([p[2] for p in P]); P = P[1:i]; R = [Float64[], Float64[]]
        for r in M; (r[1] == sec && occursin(tag, join(r[8:end], ","))) || continue; cl, cd = parse.(Float64, r[6:7]); k = findfirst(p -> p[2] >= cl, P); (k === nothing || k == 1) && continue; a, b = P[k-1], P[k]; z = (cl - a[2])/(b[2] - a[2])
            for j in 1:2; push!(R[j], 100((a[2+j] + z*(b[2+j] - a[2+j]))/cd - 1)); end; end
        for j in 1:2; append!(get!(G, f*("", " corrected")[j], Float64[]), R[j]); end; @printf(" | %s %2d points: %+.1f / %+.1f", f, length(R[1]), mean(R[1]), mean(R[2])); end; println(); end
for k in sort(collect(keys(G))); @printf("%-16s %d points: mean %+.1f, mean size %.1f\n", k, length(G[k]), mean(G[k]), mean(abs, G[k])); end
@printf("\nseconds a point (after the first of each polar): median %.1f, mean %.1f, longest %.0f, %d points\n", median(TT), mean(TT), maximum(TT), length(TT))
