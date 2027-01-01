# drag_0012.jl : NACA 0012 at Re 6e6, drag and lift at the tunnel's angles against the low-speed solver with a turbulent nose (0012_turb) and with a short laminar one (0012_plain); Ladson, TM 4074, grit at 5 % (measured_drag.csv)
using DelimitedFiles, Printf, TOML
const T = joinpath(@__DIR__, "..", "..", "..", "stall_test_set_20261227"); D, h = readdlm(joinpath(T, "measured_drag.csv"), ','; header=true, comments=true); h = strip.(string.(vec(h)))
println("columns ", h); r = [i for i in axes(D, 1) if occursin("0012", string(D[i, 1]))]; println(length(r), " rows; sets ", unique(string.(D[r, 2])))
c(n) = findfirst(x -> occursin(n, lowercase(x)), h); ia, il, id = c("alpha"), c("cl"), c("cd")
run(d, n, a) = (f = joinpath(d, @sprintf("%s_%05.2f.toml", n, a)); n == "0012_turb" && !isfile(f) && (f = joinpath(d, @sprintf("0012_fill_%05.2f.toml", a))); isfile(f) ? (t = TOML.parsefile(f); t["outcome"] == "STEADY" ? (t["cl"], t["cd"]) : nothing) : nothing)
at(x, y, q) = (o = sortperm(x); x = x[o]; y = y[o]; q < x[1] || q > x[end] ? NaN : (i = clamp(searchsortedlast(x, q), 1, length(x)-1); y[i] + (y[i+1]-y[i])*(q-x[i])/(x[i+1]-x[i])))
S = [(n, [(a, run(d, n, a)...) for a in 8.:22 if run(d, n, a) !== nothing]) for (d, n) in ((@__DIR__, "0012_turb"), (@__DIR__, "0012_low"), (@__DIR__, "0012_up03"), (joinpath(T, "results", "runs_m"), "0012_plain"), (joinpath(T, "results", "runs_m"), "0012_griffin"))]
println("tunnel: alpha, lift, drag | at the same LIFT, drag of ", join(first.(S), ", "))
E = [Float64[] for _ in S]
for i in sort(r; by=i -> D[i, il] isa Number ? D[i, il] : 9.); D[i, il] isa Number && D[i, id] isa Number && D[i, il] > 1. || continue; cl, cd = D[i, il], D[i, id]; (ia === nothing || !(D[i, ia] isa Number) || D[i, ia] < 17.3) || continue
    v = [(P = s[2]; k = argmax([p[2] for p in P]); P = P[1:k]; at([p[2] for p in P], [p[3] for p in P], cl)) for s in S]; for j in eachindex(S); isfinite(v[j]) && push!(E[j], v[j]/cd - 1); end
    @printf("%-9s %6s  %.4f  %.5f | %s\n", string(D[i, 2]), ia === nothing ? "-" : string(D[i, ia]), cl, cd, join([isfinite(x) ? @sprintf("%.5f (%+5.1f %%)", x, 100(x/cd-1)) : "      -        " for x in v], "  ")); end
for j in eachindex(S); @printf("%s: mean %+.1f %%, mean size %.1f %% over %d points\n", S[j][1], 100sum(E[j])/length(E[j]), 100sum(abs, E[j])/length(E[j]), length(E[j])); end
