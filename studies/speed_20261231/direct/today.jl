# today.jl <matrix .jls> <blas threads> <ordering: 0 as the hydrofoil solver has it, 3 METIS>: UMFPACK as the solvers use it today
using Serialization, SparseArrays, LinearAlgebra, Printf
M = deserialize(ARGS[1]); A = M.B; b = M.rhs; BLAS.set_num_threads(parse(Int, ARGS[2])); set = SparseArrays.UMFPACK.get_umfpack_control(Float64, Int); o = parse(Int, ARGS[3]); o > 0 && (set[SparseArrays.UMFPACK.JL_UMFPACK_ORDERING] = o; set[6] = 3)
At = o == 0 ? A : A; t = @elapsed F = lu(At; control=set); ts = @elapsed x = F \ b; tt = @elapsed transpose(F) \ M.g
@printf("UMFPACK, %s BLAS threads, ordering %d: factors %.1f s (%.0f million entries), solve %.2f s, transposed %.2f s, residual %.1e\n", ARGS[2], o, t, nnz(F)/1e6, ts, tt, maximum(abs, A*x .- b)/maximum(abs, b))
