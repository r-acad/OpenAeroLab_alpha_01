# layers.jl <bin> [rows]: speed, eddies' share and fluctuations row by row of cells (every distance from the wall that occurs), both walls together, from one saved field of channel.jl
using Printf
io = open(ARGS[1]); nx, ny, nz = read!(io, zeros(Int64, 3)); h = read!(io, zeros(Float64, 8)); H, ut = h[1:2]; dir = h[3:5]; nrm = h[6:8]; N = nx*ny*nz
dist = read!(io, zeros(Float32, N)); u = read!(io, zeros(Float32, 3N)); close(io); S = -nrm[1]/nrm[3]
sg = [(i = (c-1) % nx; k = (c-1) ÷ (nx*ny); mod(k + .5 - S*(i + .5) - 2, nz)*nrm[3] <= H ? 1 : -1) for c in 1:N]
R = Dict{Float64,Vector{Int}}(); for c in 1:N; dist[c] > 0 && push!(get!(R, round(Float64(dist[c]), digits=2), Int[]), c); end
for d in sort(collect(keys(R)))[1:min(end, length(ARGS) > 1 ? parse(Int, ARGS[2]) : 14)]; s = R[d]; m = Dict(q => (t = [c for c in s if sg[c] == q]; a = [u[c]*dir[1] + u[c+N]*dir[2] + u[c+2N]*dir[3] for c in t] ./ ut; w = [q*(u[c]*nrm[1] + u[c+2N]*nrm[3]) for c in t] ./ ut; ma = sum(a)/length(a); mw = sum(w)/length(w); (ma, sum(abs2, a .- ma)/length(a), sum(abs2, w .- mw)/length(w), -(sum(a .* w)/length(a) - ma*mw))) for q in (1, -1))
    @printf("  d %.2f  U %6.2f  u' %.2f  w' %.2f  eddies %.2f   law %.2f\n", d, (m[1][1] + m[-1][1])/2, sqrt((m[1][2] + m[-1][2])/2), sqrt((m[1][3] + m[-1][3])/2), (m[1][4] + m[-1][4])/2, (p = d*1990.6/H; log1p(.4p)/.4 + 7.8*(1 - exp(-p/11) - p/11*exp(-.33p)))); end
