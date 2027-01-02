# t13_cause.jl <folder of runs> <name> <name> ... : why T13 misses. Largest differences of the block means of speed against the run "cpu", block by block, with the place of the largest one
using Printf
function load(f); open(f) do io; nx, nz, nb, ny = read!(io, zeros(Int64, 4)); M, U, x0, nu, blk, base = read!(io, zeros(6)); read!(io, zeros(2nx + 2)); vol = read!(io, zeros(Float32, nx, nz)); read!(io, zeros(Float32, 3nx*nz)); B = read!(io, zeros(Float32, nx, nz, 8, nb)); W = read!(io, zeros(Float32, 2nx, nb)); (; nx, nz, nb, U, M, x0, vol, B, W); end; end
for n in ARGS[2:end], s in ("", "_2"); a = load(joinpath(ARGS[1], "cpu$s.bin")); b = load(joinpath(ARGS[1], "$n$s.bin")); air = a.vol .> 0
    for k in 1:a.nb; d = [abs.(a.B[:, :, m, k] .- b.B[:, :, m, k]) .* air ./ a.U for m in 1:3]; q = argmax(d[2]); i = argmax(d[1])
        @printf("%-8s %-5s block %d: largest %.1e %.1e %.1e, root mean square %.1e %.1e %.1e; largest of the first at cell %d %d of %d %d, of the second at %d %d\n", n, s == "" ? "box" : "patch", k, maximum.(d)..., [sqrt(sum(abs2, x)/count(air)) for x in d]..., Tuple(i)..., a.nx, a.nz, Tuple(q)...); end; end
