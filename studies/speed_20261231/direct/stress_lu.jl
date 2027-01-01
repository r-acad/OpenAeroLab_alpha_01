# stress_lu.jl <fast_lu.jl> <seconds>: many small factorisations from several tasks at once, factors thrown away all the time, so that their clean-up runs as often as it can. Ends with "STRESS OK" or breaks off.
using SparseArrays, LinearAlgebra, Random
include(ARGS[1]); using .FastLU
function go(T)
    fast_lu_ready() || error("needs MKL"); Random.seed!(1); As = [sprandn(400 + 50k, 400 + 50k, 0.01) + 10I for k in 1:6]; bs = [randn(size(A, 1)) for A in As]; t0 = time(); n = Threads.Atomic{Int}(0); worst = Threads.Atomic{Float64}(0.0)
    while time() - t0 < T
        @sync for (A, b) in zip(As, bs); Threads.@spawn for _ in 1:20; F = fast_lu(A; threads=1); x = F \ b; Threads.atomic_max!(worst, norm(A*x - b)/norm(b)); Threads.atomic_add!(n, 1); end; end
        GC.gc(false)
    end
    sleep(0.5); GC.gc(); sleep(0.5); GC.gc()
    println("STRESS OK: ", n[], " factorisations, worst remainder ", worst[], ", bytes still held ", FastLU.HELD[])
end
go(parse(Float64, ARGS[2]))
