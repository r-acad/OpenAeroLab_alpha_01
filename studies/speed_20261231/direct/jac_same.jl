# jac_same.jl <repo with the new assembly> <old cav_lin.jl> <state.jls>: the matrix of both, entry by entry, for three states and both turbulence treatments, and the seconds of each
using Serialization, Printf, SparseArrays
module Old; include(ARGS[2]); end
module New; include(joinpath(ARGS[1], "solvers", "hydrofoil", "cav_lin.jl")); end
S = deserialize(ARGS[3]); const PARF = Dict(string(k) => getfield(S.par, k) for k in fieldnames(typeof(S.par)))
