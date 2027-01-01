# jac_out.jl <repo> <state.jls> <out.jls>: the exact matrix at the saved flow, at a disturbed flow, with the lagged turbulence rows, with the two-equation model and with vapour allowed; seconds of each
include(joinpath(ARGS[1], "solvers", "hydrofoil", "cav_lin.jl"))
S = deserialize(ARGS[2]); P = S.par; G = Geo(S.X, S.Y, S.NIW, S.NIF, S.kind); C = Cav(G, P); q = copy(S.q); apply_options!(saved_options(S)); out = Dict{String,Any}()
jacobian(C, q); GC.gc()
rec(name, q; lag=0) = (best = minimum(@elapsed(out[name] = jacobian(C, q; lag)) for _ in 1:3); @printf("%-12s %.2f s, %d entries, norm %.15e\n", name, best, nnz(out[name]), norm(out[name].nzval)))
rec("saved", q); p = copy(q); for k in eachindex(p); p[k] *= 1 + 0.02 * sin(1.7k); end; p[4, :, :] .= [0.3 * max(0.0, sin(0.05i) * cos(0.1j)) for i in 1:G.NI, j in 1:G.NJ]
rec("disturbed", p); rec("lagged", p; lag=1); SA_ON[] = false; p[6, :, :] .= P.winf .* [1 + 50 / j for i in 1:G.NI, j in 1:G.NJ]; p[5, :, :] .= P.kinf .* [1 + 200 / j for i in 1:G.NI, j in 1:G.NJ]
rec("two-equation", p); rec("two-eq. lag", p; lag=1); serialize(ARGS[3], out)
