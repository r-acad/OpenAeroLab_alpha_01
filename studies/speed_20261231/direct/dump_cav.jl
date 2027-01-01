# dump_cav.jl <cav_lin.jl's folder> <state.jls> <out.jls> [step=1e3]: the hydrofoil solver's exact matrix at a stored flow (wetted: without the vapour rows), scaled by rows and columns, and the gradient's right side of the lift; also with the pseudo-time term of a Newton step at that CFL number
using Serialization, SparseArrays, LinearAlgebra, Printf
include(joinpath(ARGS[1], "cav_lin.jl"))
S = deserialize(ARGS[2]); P = S.par; G = Geo(S.X, S.Y, S.NIW, S.NIF, S.kind); C = Cav(G, P); q = S.q; try; apply_options!(saved_options(S)); catch e; println("options not applied: ", sprint(showerror, e)[1:min(end, 200)]); end
tj = @elapsed J = jacobian(C, q); N = size(J, 1); wet = maximum(q[4, :, :]) < 1e-12; keep = wet ? [k for k in 1:N if (k - 1) % NQ + 1 != 4] : collect(1:N); A = J[keep, keep]
r = zeros(size(A, 1)); for (i, v) in zip(rowvals(A), nonzeros(A)); r[i] = max(r[i], abs(v)); end; B = Diagonal(1 ./ r)*A; c = vec(maximum(abs, B; dims=1)); B = B*Diagonal(1 ./ c)
@printf("%d x %d cells, wetted %s, Jacobian %.1f s, %d unknowns, %d entries, zero diagonals %d, smallest diagonal %.1e\n", G.NI, G.NJ, wet, tj, size(B, 1), nnz(B), count(iszero, diag(B)), minimum(abs, diag(B)))
g = randn(size(B, 1)); serialize(ARGS[3], (; B=SparseMatrixCSC{Float64,Int}(B), rhs=B*randn(size(B, 1)), g))
