# compare_s.jl <folder of runs> : the short run on the processor (cpu) against the card, box and patch: largest differences of the means in the last block
using Printf
function load(f); open(f) do io; nx, nz, nb, ny = read!(io, zeros(Int64, 4)); M, U, x0, nu, blk, base = read!(io, zeros(6)); read!(io, zeros(2nx + 2)); vol = read!(io, zeros(Float32, nx, nz)); read!(io, zeros(Float32, 3nx*nz)); B = read!(io, zeros(Float32, nx, nz, 8, nb)); W = read!(io, zeros(Float32, 2nx, nb)); (; nx, nz, nb, U, vol, B, W); end; end
for s in ("", "_2"); a = load(joinpath(ARGS[1], "cpu$s.bin")); b = load(joinpath(ARGS[1], "card$s.bin")); @assert (a.nx, a.nz, a.nb) == (b.nx, b.nz, b.nb); k = a.nb; in_air = a.vol .> 0
    d = [maximum(abs.(a.B[:, :, m, k] .- b.B[:, :, m, k])[in_air])/a.U for m in 1:3]; w = maximum(abs, a.W[1:a.nx, k] .- b.W[1:a.nx, k])/maximum(abs, a.W[1:a.nx, k])
    @printf("%s: %d x %d, %d blocks; speeds apart by %.1e %.1e %.1e of the stream, density by %.1e, friction by %.1e of its largest; the same to the last bit: %s\n", s == "" ? "box" : "patch", a.nx, a.nz, k, d..., maximum(abs.(a.B[:, :, 4, k] .- b.B[:, :, 4, k])[in_air]), w, isequal(a.B, b.B) && isequal(a.W, b.W)); end
