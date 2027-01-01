# dump_ks.jl <folder of exact_lin.jl> <state.jls> <out.jls>: the transonic solver's exact matrix at a stored flow, scaled by rows and columns
using Serialization, SparseArrays, LinearAlgebra, Printf
include(joinpath(ARGS[1], "exact_lin.jl"))
st = deserialize(ARGS[2]); L = load_job(joinpath(CAMPAIGN, st.dir); level=st.level, vortex=isodd(length(st.x))); x = copy(st.x); setq!(L, x)
tj = @elapsed ((J, _) = jacobian(L, x; verbose=false)); A = SparseMatrixCSC{Float64,Int}(J); gl, gd = load_gradient(L, x)
r = zeros(size(A, 1)); for (i, v) in zip(rowvals(A), nonzeros(A)); r[i] = max(r[i], abs(v)); end; B = Diagonal(1 ./ r)*A; c = vec(maximum(abs, B; dims=1)); B = B*Diagonal(1 ./ c)
@printf("%s level %d: Jacobian %.1f s, %d unknowns, %d entries, zero diagonals %d, smallest diagonal %.1e\n", st.dir, st.level, tj, size(B, 1), nnz(B), count(iszero, diag(B)), minimum(abs, diag(B)))
serialize(ARGS[3], (; B=SparseMatrixCSC{Float64,Int}(B), rhs=B*randn(size(B, 1)), g=Vector(gd ./ c)))
