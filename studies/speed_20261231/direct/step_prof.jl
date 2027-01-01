# step_prof.jl <repo> <state.jls>: where a Newton step of the flow without vapour spends its time (direct solve), 8 steps at a large time step
include(joinpath(ARGS[1], "solvers", "hydrofoil", "cav_adjoint.jl")); using Profile
S = deserialize(ARGS[2]); P = S.par; G = Geo(S.X, S.Y, S.NIW, S.NIF, S.kind); q = copy(S.q); kv = saved_options(S); apply_options!(kv); LSOLVE[] = :direct; C = Cav(G, P)
kw = (cfl=1e3, growth=3.0, cflmax=1e6, cflramp=20.0, tol=1e-16, ref=reference(C), tupdate=:log, tlim=3.0, wet=true, verbose=false)
newton!(C, copy(q); steps=2, kw...); GC.gc(); Profile.init(delay=0.005, n=10^7); Profile.clear()
p = copy(q); s = @timed @profile newton!(C, p; steps=6, kw...); n = 6
@printf("%.2f s a step, %.0f MB a step, garbage collection %.2f s a step\n", s.time/n, s.bytes/2^20/n, s.gctime/n)
io = IOBuffer(); Profile.print(IOContext(io, :displaysize => (4000, 200)); format=:tree, maxdepth=26, mincount=12, C=false, threads=1:1, groupby=:thread); print(String(take!(io)))
