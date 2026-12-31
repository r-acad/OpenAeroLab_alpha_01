# ready.jl: at which step after each settled-flow move could the reading be taken already? From the histories of results/runs: loads that stood still for `n` steps, residuals below a multiple of the tolerances;
# the error of drag and lift there against the flow at its tolerances
using DelimitedFiles, Printf, Statistics
hist = Dict(k => readdlm(joinpath(@__DIR__, "results", "runs", k), ',', header=true)[1] for k in readdir(joinpath(@__DIR__, "results", "runs")) if endswith(k, "history.csv"))
way = Dict{String,Vector{Int}}(); for f in readdir(joinpath(@__DIR__, "results"); join=true)
    endswith(f, ".log") || continue; al = ""; for l in eachline(f)
        m = match(r"^CASE alpha\s+(\S+)", l); m === nothing || (al = m[1])
        startswith(l, "  way ") && (way[basename(f)[1:2]*"_"*al] = [parse(Int, split(x, ':')[1]) for x in split(l)[2:end]])
    end; end
for (fR, fk, n, e) in ((1e4, 1e3, 20, 1e-4), (1e4, 1e3, 20, 3e-5), (1e3, 1e3, 20, 1e-4), (1e4, 1e3, 40, 3e-5), (1e5, 1e4, 20, 1e-4))
    tot = 0; new = 0; E = Float64[]; EL = Float64[]; miss = 0
    for (k, A) in hist
        key = k[1:2]*"_"*match(r"_a(-?[\d.]+)_", k)[1]; haskey(way, key) || continue
        W = way[key]; seg = sort(unique(vcat(1, filter(<=(size(A, 1)), W), size(A, 1) + 1)))
        for i in 1:length(seg)-1
            a, b = seg[i], seg[i+1] - 1; b - a > 60 || continue; A[b, 2] <= 2e-6 || (b > a + 3 && minimum(A[b-3:b, 2]) <= 2e-6) || continue            # a flow that met its tolerances
            tot += b - a; j = findfirst(s -> s - a >= n && A[s, 2] <= fR*1e-6 && max(A[s, 3], A[s, 4]) <= fk*1e-6 && (h = A[s-n+1:s, 7]; maximum(h) - minimum(h) <= e*A[s, 7]) && (h = A[s-n+1:s, 6]; maximum(h) - minimum(h) <= e*A[s, 6]), a:b)
            j === nothing ? (miss += 1; new += b - a) : (new += j - 1; push!(E, abs(A[a+j-1, 7]/A[b, 7] - 1)); push!(EL, abs(A[a+j-1, 6]/A[b, 6] - 1)))
        end
    end
    println(@sprintf("R <= %.0e tol, k,w <= %.0e tol, still for %d steps within %.0e: %d flows, steps %d -> %d, drag error largest %.1e median %.1e, lift %.1e, never %d", fR, fk, n, e, length(E), tot, new, maximum(E), median(E), maximum(EL), miss))
end
