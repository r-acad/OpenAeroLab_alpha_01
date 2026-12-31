# own_march.jl <own .csv> <bdf2 .csv> <steady lift> : the solver's own march in physical time beside newton_time.jl's from the same disturbance; lift offsets at the common times (own one interpolated)
using Printf
function rd(p)
    D = [split(l, ',') for l in eachline(p)]; h = D[1]; a, b = findfirst(==("t"), h), findfirst(==("CL"), h)
    X = [(parse(Float64, d[a]), parse(Float64, d[b])) for d in D[2:end] if length(d) == length(h)]; first.(X), last.(X)
end
t, y = rd(ARGS[1]); s, z = rd(ARGS[2]); L0 = parse(Float64, ARGS[3]); w = Float64[]; top = z[1] - L0
for (q, v) in zip(s, z)
    t[1] <= q <= t[end] || continue; i = clamp(searchsortedlast(t, q), 1, length(t)-1); u = y[i] + (y[i+1] - y[i])*(q - t[i])/(t[i+1] - t[i]); push!(w, u - v)
    isinteger(q) && q % 3 == 0 && @printf("t %5.1f  own %+.6f  BDF2 %+.6f  difference %+.6f\n", q, u - L0, v - L0, u - v)
end
@printf("largest difference %.6f, %.1f %% of the start's %.6f, over %.1f to %.1f\n", maximum(abs, w), 100maximum(abs, w)/top, top, t[1], t[end])
