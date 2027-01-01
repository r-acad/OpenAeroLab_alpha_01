# jac_prof.jl <repo> <state.jls>: where the exact matrix's assembly spends its time
include(joinpath(ARGS[1], "solvers", "hydrofoil", "cav_adjoint.jl")); using Profile
S = deserialize(ARGS[2]); P = S.par; G = Geo(S.X, S.Y, S.NIW, S.NIF, S.kind); C = Cav(G, P); q = copy(S.q); apply_options!(saved_options(S))
println("LSOLVE ", LSOLVE[], "; saved options ", saved_options(S)); jacobian(C, q); GC.gc()
for _ in 1:3; s = @timed jacobian(C, q); @printf("jacobian %.2f s, %.0f MB, garbage collection %.2f s\n", s.time, s.bytes/2^20, s.gctime); end
Profile.clear(); @profile (for _ in 1:4; jacobian(C, q); end); io = IOBuffer(); Profile.print(IOContext(io, :displaysize => (200, 230)); format=:flat, sortedby=:count, mincount=60, C=false)
ls = split(String(take!(io)), "\n"); println(join([l for l in ls if occursin("cav_lin", l) || occursin("sparse", l) || occursin("sort", l)][max(1, end-45):end], "\n"))
