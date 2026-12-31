# r3_hydro.jl : both readings of the wall pressures of the hydrofoil solver's stored converged flows (no flow runs)
using Printf
const N = normpath(joinpath(@__DIR__, "..", "cav_newton_20261122")); include(joinpath(N, "cav_adjoint.jl")); include(joinpath(N, "cav_trans.jl"))
println("flow       trips of the run    older: upper, lower                     low-speed rule: upper, lower")
K = []
for (t, nc) in (("n12E0", 9.0), ("n12E2", 9.0), ("n12E4", 9.0), ("n66E0", 9.0), ("n66E2", 9.0), ("n66E2c", 9.0), ("n66E4", 9.0), ("n66E4c", 9.0), ("n66E0n5", 5.0))
    f = joinpath(N, "results", t, "state.jls"); isfile(f) || (println(t, ": no state"); continue)
    S = deserialize(f); G = Geo(S.X, S.Y, S.NIW, S.NIF, S.kind); C = Cav(G, S.par); o = saved_options(S); apply_options!(o)
    push!(K, (; t, nc, C, q=S.q, o, al=S.par.alpha_deg, a=trans_read(C, S.q; ncrit=nc)))
end
include(joinpath(N, "cav_trans_low.jl"))
for (; t, nc, C, q, o, al, a) in K
    apply_options!(o); b = trans_read(C, q; ncrit=nc)
    @printf("%-8s %5.2f deg  %.4f (%s) %.4f (%s)   %.4f (%s) %.4f (%s)\n", t, al, a.upper, a.how_upper, a.lower, a.how_lower, b.upper, b.how_upper, b.lower, b.how_lower)
end
