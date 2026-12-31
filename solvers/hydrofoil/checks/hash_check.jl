# Identity check of the operator after a code change: hashes of the residual and of the exact Jacobian at a saved state, under
# the state's own options (key=value arguments override them). The pair recorded for the default operator on c_t106 with
# comp_bound=1e30 (ledger, 24 Nov 2026) is 652ebe3b5dead49a, 24a202e0205a870f.
#   julia --startup-file=no --threads=6 --project=src hash_check.jl <tag> [key=value ...]
include(joinpath(@__DIR__, "..", "cav_lin.jl"))
tag = ARGS[1]; kv = Dict{String,String}(split(a, '=')[1] => split(a, '=')[2] for a in ARGS[2:end])
S = deserialize(joinpath(RESULTS, tag, "state.jls")); P = S.par; G = Geo(S.X, S.Y, S.NIW, S.NIF, S.kind); C = Cav(G, P)
foreach(println, apply_options!(merge(saved_options(S), kv)))
R = residual(C, S.q); J = jacobian(C, S.q); hx(x) = string(hash(x); base=16)
println(tag, ": residual ", hx(R), " (vector ", hx(vec(R)), "), Jacobian ", hx(J), " (values ", hx(J.nzval), "); largest residual over the reference ", maximum(norms(C, R) ./ reference(C)))
