# sides.jl <field> <tilt, 0 for flat>: one saved field, the two walls read apart: mean speed along the stream (friction speeds) by distance from the lower and from the upper wall, in cells
using Printf, Statistics
rd(f) = open(f) do io; n = Vector{Int64}(undef, 3); read!(io, n); h = Vector{Float64}(undef, 8); read!(io, h); d = Array{Float32}(undef, n...); read!(io, d); u = Array{Float32}(undef, n..., 3); read!(io, u); (; n, H=h[1], ut=h[2], dir=h[3:5], d, u); end
q = rd(ARGS[1]); m = parse(Float64, ARGS[2]); nx, ny, nz = q.n; H = q.H; c = 1/sqrt(1 + m^2); P = 2H/c + 4
s = Dict((w, b) => Float64[] for w in 1:2, b in 0:round(Int, H)+1); v = Dict((w, b) => Float64[] for w in 1:2, b in 0:round(Int, H)+1); worst = 0.
for k in 1:nz, j in 1:ny, i in 1:nx; q.d[i, j, k] > 0 || continue; e = m == 0 ? k - 1. : mod(k - m*i - 2, P)*c; w = e <= H ? 1 : 2; global worst = max(worst, abs((w == 1 ? e : 2H - e) - q.d[i, j, k])); b = floor(Int, q.d[i, j, k])
    push!(s[w, b], (q.u[i, j, k, 1]*q.dir[1] + q.u[i, j, k, 3]*q.dir[3])/q.ut); push!(v[w, b], (-q.u[i, j, k, 1]*q.dir[3] + q.u[i, j, k, 3]*q.dir[1])/q.ut); end
@printf("%s  half-width %.2f cells, distance formula against the stored distance: largest difference %.3f\n cells from wall   lower wall: speed, across | upper wall: speed, across\n", basename(ARGS[1]), H, worst)
for b in [0:6; 8:3:round(Int, H)]; haskey(s, (1, b)) && !isempty(s[1, b]) && !isempty(s[2, b]) && @printf("  %2d to %2d   %6.2f %+5.2f (%d) | %6.2f %+5.2f (%d)\n", b, b+1, mean(s[1, b]), mean(v[1, b]), length(s[1, b]), mean(s[2, b]), mean(v[2, b]), length(s[2, b])); end
