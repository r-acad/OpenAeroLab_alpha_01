# perwall.jl <bin>: speed, eddies' share and fluctuations for the lower (climbed) and the upper (descended) wall apart, from one saved field of channel.jl
using Printf
io = open(ARGS[1]); nx, ny, nz = read!(io, zeros(Int64, 3)); h = read!(io, zeros(Float64, 8)); H, ut = h[1:2]; dir = h[3:5]; nrm = h[6:8]; N = nx*ny*nz
dist = read!(io, zeros(Float32, N)); u = read!(io, zeros(Float32, 3N)); close(io)
S = -nrm[1]/nrm[3]; low = [(i = (c-1) % nx; k = (c-1) ÷ (nx*ny); m = mod(k + .5 - S*(i + .5) - 2, nz)*nrm[3]; m <= H) for c in 1:N]
for (nm, sg, q) in (("lower, climbed", 1, true), ("upper, descended", -1, false)); println(nm)
    for b in 1:10; s = [c for c in 1:N if dist[c] > 0 && ceil(Int, dist[c]) == b && low[c] == q]; isempty(s) && continue
        a = [u[c]*dir[1] + u[c+2N]*dir[3] for c in s] ./ ut; w = [sg*(u[c]*nrm[1] + u[c+2N]*nrm[3]) for c in s] ./ ut; ma = sum(a)/length(a); mw = sum(w)/length(w)
        @printf("  d %.2f  U %6.2f  mean wall-normal %+.3f  eddies %.2f  u' %.2f  w' %.2f\n", sum(dist[s])/length(s), ma, mw, -(sum(a .* w)/length(a) - ma*mw), sqrt(sum(abs2, a .- ma)/length(a)), sqrt(sum(abs2, w .- mw)/length(w))); end; end
