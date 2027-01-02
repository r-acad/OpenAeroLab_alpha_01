# read_edge.jl : rules W1 to W3 of PLAN.md from results/edge.txt (XFOIL's row) and results/edge_wake_row.txt (wake sources counted)
using Printf
function table(f); D = Dict{Tuple{String,Float64},Vector{String}}(); h = ""; for l in eachline(joinpath(@__DIR__, "results", f)); m = match(r"^\s+gap ([\d.]+)\s+(.*)$", l); m === nothing ? (h = replace(l, r", own gap.*" => "")) : (D[(h, parse(Float64, m[1]))] = strip.(split(m[2], '|'))); end; D; end
lift(s) = parse(Float64, match(r"lift ([\d.]+)", s)[1]); A, B = table("edge.txt"), table("edge_wake_row.txt")
for h in sort(unique(first.(keys(B)))); haskey(B, (h, 0.)) && haskey(B, (h, 1e-4)) || continue; c, o, old = lift.(B[(h, 0.)]), lift.(B[(h, 1e-4)]), lift.(A[(h, 0.)]); m = sum(c)/3
    @printf("%-28s closed %s  W1 largest from the mean %.2f %% %s   W2 from gap 0.0001: %s %% %s   as in XFOIL: %s %%\n", h, join([@sprintf("%.4f", v) for v in c], " "), 100maximum(abs.(c./m .- 1)), all(abs.(c./m .- 1) .<= .01) ? "met" : "MISSED", join([@sprintf("%+.2f", v) for v in 100 .* (c./o .- 1)], " "), all(abs.(c./o .- 1) .<= .02) ? "met" : "MISSED", join([@sprintf("%+.1f", v) for v in 100 .* (old./o .- 1)], " ")); end
K = [k for k in keys(B) if k[2] > 0]; println("W3, open edges: ", count(k -> A[k] == B[k], K), " of ", length(K), " lines identical")
