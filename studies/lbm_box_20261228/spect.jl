# spect.jl <saved field> ...: how long are the eddies near the wall? For cells at 2 to 3 and 4 to 5 cells from the wall: correlation of the speed along the stream (streaks) at a spanwise distance, along y (for climbing cases and flat), and the share of |grad u| noise between neighbours
using Printf, Statistics
include("box.jl"); const B = LBMBox
for file in ARGS; io = open(file); nx, ny, nz = read!(io, zeros(Int64, 3)); q = read!(io, zeros(8)); N = nx*ny*nz; d = read!(io, zeros(Float32, N)); u = read!(io, zeros(Float32, 3N)); close(io); dir = q[3:5]; nr = q[6:8]; ut = q[2]
    ix(i, j, k) = i + nx*(mod1(j, ny) - 1 + ny*(k - 1)); println(basename(file))
    for (a, b) in ((0, 1), (1, 2), (2, 3), (4, 5)); L = [(i, k) for i in 1:nx, k in 1:nz if a < d[ix(i, 1, k)] <= b]; isempty(L) && continue; s = zeros(9); w2 = zeros(9); n0 = 0
        m = mean(u[ix(i, j, k)]*dir[1] + u[ix(i, j, k)+2N]*dir[3] for (i, k) in L, j in 1:ny); Lp = Dict{Tuple{Int,Int},Float64}()
        for (i, k) in L; mm = mean(u[ix(i, j, k)]*dir[1] + u[ix(i, j, k)+2N]*dir[3] for j in 1:ny); for j in 1:ny, r in 0:8; c = ix(i, j, k); e = ix(i, j + r, k); s[r+1] += (u[c]*dir[1] + u[c+2N]*dir[3] - m)*(u[e]*dir[1] + u[e+2N]*dir[3] - m); w2[r+1] += (u[c]*nr[1] + u[c+2N]*nr[3])*(u[e]*nr[1] + u[e+2N]*nr[3]); end; end
        @printf("  %d-%d cells: streaks across the span, distance 0 to 8 cells: %s | up and down motion: %s\n", a, b, join([@sprintf("%.2f", x/s[1]) for x in s], " "), join([@sprintf("%.2f", x/w2[1]) for x in w2], " ")); end; end
