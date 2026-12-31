# side.jl <bin>: the sideways speed by distance from the wall: its mean, the part that does not change along the stream (rolls), the rest; and which lengths along x and y carry it (one saved field of channel.jl)
using Printf
io = open(ARGS[1]); nx, ny, nz = read!(io, zeros(Int64, 3)); h = read!(io, zeros(Float64, 8)); H, ut = h[1:2]; dir = h[3:5]; nrm = h[6:8]; N = nx*ny*nz
dist = read!(io, zeros(Float32, N)); u = read!(io, zeros(Float32, 3N)); close(io); v = u[N+1:2N] ./ ut; id(i, j, k) = i + nx*(j-1) + nx*ny*(k-1)
S = -nrm[1]/nrm[3]; low(i, k) = mod(k - .5 - S*(i - .5) - 2, nz)*nrm[3] <= H; println("grid $nx x $ny x $nz")
for b in 1:10, q in (true, false); C = [(i, k) for k in 1:nz for i in 1:nx if dist[id(i,1,k)] > 0 && ceil(Int, dist[id(i,1,k)]) == b && low(i, k) == q]; isempty(C) && continue
    V = [v[id(i, j, k)] for (i, k) in C, j in 1:ny]; m = sum(V)/length(V); col = vec(sum(V, dims = 1))/size(V, 1); tot = sum(abs2, V)/length(V); rolls = sum(abs2, col .- m)/ny
    E = [abs2(sum(col[j]*cis(-2pi*n*j/ny) for j in 1:ny)/ny)*(n == ny÷2 ? 1 : 2) for n in 1:ny÷2]
    zig = [let w = V .* [isodd(i) ? 1 : -1 for (i, k) in C]; sum(abs2, sum(w, dims = 1) ./ size(V, 1))/ny; end]
    @printf("%s d %.2f: v mean %+.2f, rms %.2f, rolls %.2f (in waves across 1..4: %s; shortest %.2f), zigzag along x %.2f\n", q ? "low" : "up ", sum(dist[id(i,1,k)] for (i,k) in C)/length(C), m, sqrt(tot), sqrt(rolls), join([@sprintf("%.2f", sqrt(e)) for e in E[1:4]], " "), sqrt(E[end]), sqrt(zig[1])); end
