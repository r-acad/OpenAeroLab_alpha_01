# planes.jl <run> [x ...] : the speed along the stream in level planes (hump.jl plane=...): its fluctuation over time and rows (x 1000 of U2), how much of it stands still (the time mean's variation over the rows), and how far across the span the last flow stays alike
# (first zero of the correlation over the rows, in cells and chords; half the span means that whole rows move together)
using Printf
nx, ny, nh, np, M, U, x0, PL, A, L = open("results/runs/$(ARGS[1]).plane") do io; nx, ny, nh, np = read!(io, zeros(Int64, 4)); M, U, x0 = read!(io, zeros(3)); PL = read!(io, zeros(nh)); A = []; L = []; for _ in 1:nh; push!(A, read!(io, zeros(Float32, nx, ny, 2))); push!(L, read!(io, zeros(Float32, nx, ny))); end; nx, ny, nh, np, M, U, x0, PL, A, L; end
X = length(ARGS) > 1 ? parse.(Float64, ARGS[2:end]) : [.4, .6, .64, .68, .7, .72, .74, .76, .78, .8, .84, .88, .92, 1., 1.1]
@printf("%s: %d samples, %d rows\n", ARGS[1], np, ny)
for h in 1:nh; @printf("height %.3f\n    x     mean    fluctuation  standing (share)   alike over cells (chords)\n", PL[h])
    for x in X; i = round(Int, (x - x0)*M + .5); 3 < i < nx - 3 || continue; m = Float64.(A[h][i, :, 1]) ./ U; q = Float64.(A[h][i, :, 2]) ./ U^2; mm = sum(m)/ny; mm == 0 && continue; v = sum(q)/ny - mm^2; s = sum((m .- mm) .^ 2)/ny
        c = zeros(ny ÷ 2 + 1); for d in -2:2; l = Float64.(L[h][i+d, :]); l .-= sum(l)/ny; for k in 0:ny÷2; c[k+1] += sum(l[j]*l[mod1(j + k, ny)] for j in 1:ny); end; end; z = something(findfirst(<=(0), c), ny ÷ 2 + 1) - 1
        @printf("  %5.2f  %6.3f    %7.2f     %7.2f (%.2f)      %3d  (%.3f)\n", x, mm, 1000v, 1000s, s/max(v, 1e-12), z, z/M); end; end
