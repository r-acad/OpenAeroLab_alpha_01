# vspan.jl <folder of runs> <names...> : the speed across the span (it should be 0 without eddies): largest mean of each block, and largest in the last flow of the middle section
using Printf
function load(f); open(f) do io; nx, nz, nb, ny = read!(io, zeros(Int64, 4)); M, U, x0, nu, blk, base = read!(io, zeros(6)); read!(io, zeros(2nx + 2)); vol = read!(io, zeros(Float32, nx, nz)); L = read!(io, zeros(Float32, 3nx*nz)); B = read!(io, zeros(Float32, nx, nz, 8, nb)); (; nx, nz, nb, U, vol, L, B); end; end
for n in ARGS[2:end], s in ("", "_2"); a = load(joinpath(ARGS[1], "$n$s.bin")); air = a.vol .> 0
    println(rpad(n, 7), s == "" ? "box  " : "patch", "  means of v/U by block ", join([@sprintf("%.1e", maximum(abs.(a.B[:, :, 2, k]) .* air)/a.U) for k in 1:a.nb], " "), "  last flow, three speeds ", join([@sprintf("%.1e", maximum(abs, q)/a.U) for q in (reshape(a.L, 3, :)[1, :], reshape(a.L, 3, :)[2, :], reshape(a.L, 3, :)[3, :])], " ")); end
