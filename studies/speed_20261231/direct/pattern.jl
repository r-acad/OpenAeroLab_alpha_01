# pattern.jl <matrices...>: is the pattern of each symmetric (what PARDISO's type 1 needs)?
using Serialization, SparseArrays
for f in ARGS; B = deserialize(f).B; S = sparse(transpose(B)); println(basename(f), ": ", nnz(B), " entries, pattern symmetric: ", B.colptr == S.colptr && B.rowval == S.rowval, "; without a partner: ", nnz(B) - count(!iszero, nonzeros(SparseMatrixCSC(size(B)..., B.colptr, B.rowval, ones(nnz(B))) .* SparseMatrixCSC(size(S)..., S.colptr, S.rowval, ones(nnz(S)))))); end
