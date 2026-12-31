# e3_half.jl <plus.csv> <minus.csv> <steady lift> <out.csv> : steady lift + half the difference of the two lifts at the common times (no quadratic terms in the disturbance), as a file e3_read.jl reads
f(p) = Dict(parse(Float64, d[1]) => parse(Float64, d[2]) for d in (split(l, ',') for l in Iterators.drop(eachline(p), 1)) if length(d) == 6)
P, M, L0 = f(ARGS[1]), f(ARGS[2]), parse(Float64, ARGS[3]); t = sort!(collect(intersect(keys(P), keys(M))))
open(ARGS[4], "w") do io; println(io, "t,CL,mean"); for s in t; println(io, s, ',', L0 + (P[s] - M[s])/2, ',', (P[s] + M[s])/2 - L0); end; end
println(length(t), " common times to ", t[end], "; largest mean offset (even terms) ", maximum(abs((P[s] + M[s])/2 - L0) for s in t), "; first half difference ", (P[t[1]] - M[t[1]])/2)
