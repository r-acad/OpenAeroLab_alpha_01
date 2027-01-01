# try_fast.jl <repo> <matrices...>: fast_lu.jl on stored matrices: factors, new values on the kept ordering, solve, transposed solve, true residuals
using Serialization, SparseArrays, LinearAlgebra, Printf
include(joinpath(ARGS[1], "solvers", "shared", "linear", "fast_lu.jl")); using .FastLU
println("MKL found: ", fast_lu_ready(), ", ", Threads.nthreads(), " threads"); W = sprandn(200, 200, .05) + 5I; fast_lu(W) \ randn(200); fast_lu(W)' \ randn(200)
for f in ARGS[2:end]
    M = deserialize(f); A = M.B; t = @elapsed F = fast_lu(A); t2 = @elapsed (F2 = fast_lu!(F, A)); a = @elapsed x = F2 \ M.rhs; i = F2.its; b = @elapsed y = F2' \ M.g
    @printf("%-12s factors %.1f s, again %.1f s, %d million entries; solve %.2f s (%d steps), residual %.1e; transposed %.2f s (%d steps), residual %.1e; fallbacks %d; same object %s\n", basename(f), t, t2, nnz(F2)/1e6, a, i, norm(A*x .- M.rhs)/norm(M.rhs), b, F2.its, norm(transpose(A)*y .- M.g)/norm(M.g), F2.fallbacks, F2 === F); flush(stdout); FastLU.free!(F2); GC.gc()
end
