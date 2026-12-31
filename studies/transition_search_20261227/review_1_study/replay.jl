# the second form's judging rule, as coded (k, w <= 1e3*1e-7, vortex defect), on the first form's histories
using DelimitedFiles, Printf
D = joinpath(@__DIR__, "results"); way = Dict{String,Vector{Tuple{Int,String}}}()
for f in readdir(D; join=true); (endswith(f, ".log") && startswith(basename(f), "T")) || continue; al = ""
    for l in eachline(f); m = match(r"^CASE alpha\s+(\S+)", l); m === nothing || (al = m[1])
        startswith(l, "  way ") && (way[basename(f)[1:2]*"_"*al] = [(parse(Int, split(x, ':')[1]), String(split(x, ':')[2])) for x in split(l)[2:end]]); end; end
function judge(A, a, b, fk)         # rows a..b belong to one pair of stations; nway counted from a0 = the last settled-flow move
    for s in a:b
        s - a + 1 >= 20 || continue; h = A[s-19:s, :]; L = A[s, 6]; q = max(abs(L), 0.1)
        A[s,2] <= 1e-3 && max(A[s,3], A[s,4]) <= fk && maximum(h[:,7]) - minimum(h[:,7]) <= 1e-4*abs(A[s,7]) && maximum(h[:,6]) - minimum(h[:,6]) <= 1e-4*q && A[s,5] <= 1e-4*q && return s
    end; 0
end
tot = [0, 0, 0]
for k in sort(collect(filter(endswith("history.csv"), readdir(joinpath(D, "runs")))))
    A = readdlm(joinpath(D, "runs", k), ',', header=true)[1]; key = k[1:2]*"_"*match(r"_a(-?[\d.]+)_", k)[1]; W = way[key]; n = size(A, 1); print(rpad(k[1:22], 23))
    st = [w[1] for w in W]; ends = vcat(st[2:end] .- 1, n); forming = 0; nl = 0
    met(s) = A[s,2] <= 1e-6 && max(A[s,3], A[s,4]) <= 1e-7 && A[s,5] <= 1e-6
    a0 = 1
    for (i, (s, w)) in enumerate(W)
        e = ends[i]; late = i > 1 && st[i] - st[i-1] > 25
        late && (a0 = s)
        jc = judge(A, a0, e, 1e-4); jr = judge(A, a0, e, 1e-3); M = findfirst(met, a0:e); M = M === nothing ? 0 : M + a0 - 1
        if e - s > 25
            lim = max(150, 2nl); mx = i > 1 ? 100*maximum(abs.(A[a0:e, 7] ./ A[max(a0-1,1), 7] .- 1)) : NaN
            @printf(" [%d-%d: still as coded +%d, as in ready.jl +%d, tolerances +%d; limit %d; max CD excursion %.1f%%]", a0, e, jc == 0 ? -1 : jc - a0 + 1, jr == 0 ? -1 : jr - a0 + 1, M == 0 ? -1 : M - a0 + 1, lim, mx)
            jc > 0 && M > 0 && (tot .+= (M - a0 + 1, jc - a0 + 1, 1)); jc > 0 && (nl = max(nl, jc - a0 + 1))
        end
    end
    println()
end
println("steps to the tolerances, to still as coded, flows: ", tot)
