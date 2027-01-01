# race.jl <matrix .jls> <threads> <variants...>: times, memory and true residuals of PARDISO; `umf`: UMFPACK as sensitivity.jl uses it
using Serialization, SparseArrays, LinearAlgebra, Printf
include("pardiso.jl"); using .Pardiso
M = deserialize(ARGS[1]); A = M.B; b = M.rhs; nt = parse(Int, ARGS[2]); Pardiso.threads!(nt); println(size(A, 1), " unknowns, ", nnz(A), " entries, ", nt, " threads")
sc = 1 ./ [1.0; 1.0]; left(x) = maximum(abs, A*x .- b)/maximum(abs, b); leftt(y, g) = maximum(abs, transpose(A)*y .- g)/maximum(abs, g)
for v in ARGS[3:end]
    if v == "umf"
        set = SparseArrays.UMFPACK.get_umfpack_control(Float64, Int); set[SparseArrays.UMFPACK.JL_UMFPACK_ORDERING] = 3; set[6] = 3; BLAS.set_num_threads(4)
        t = @elapsed F = lu(A; control=set); ts = @elapsed x = F \ b; @printf("%-28s factors %.1f s, %.0f million entries; one solve %.2f s, residual %.1e\n", "UMFPACK (today)", t, nnz(F)/1e6, ts, left(x)); flush(stdout); continue
    end
    kw = Dict("full" => (;), "nomatch" => (; matching=false), "sym" => (; matching=false, type=1), "single" => (; single=true), "singlesym" => (; single=true, matching=false, type=1), "sym8" => (; matching=false, type=1, eps=8), "one" => (; matching=false, type=1, two=false))[v]
    F, t1, t2 = Pardiso.Factors(A; kw...); ts = @elapsed x = Pardiso.solve(F, b); tt = @elapsed y = Pardiso.solve(F, M.g; transposed=true); t3 = @elapsed Pardiso.refactor!(F, A)
    @printf("%-28s ordering %.1f s, factors %.1f s (again %.1f), %.0f million entries, %.1f GB; one solve %.2f s, residual %.1e; transposed %.1e; pivots raised %d\n", "PARDISO "*v, t1, t2, t3, F.iparm[18]/1e6, max(F.iparm[15], F.iparm[16] + F.iparm[17])/2^20, ts, left(x), leftt(y, M.g), F.iparm[14]); flush(stdout); Pardiso.free!(F); GC.gc()
end
