# hydro_steps.jl <repo> <state.jls> [steps]: seconds of a Newton step's parts and of the exact derivatives on a design's mesh; the loads and derivatives to all digits, to compare two direct solvers on one state
include(joinpath(ARGS[1], "solvers", "hydrofoil", "cav_adjoint.jl"))
S = deserialize(ARGS[2]); P = S.par; G = Geo(S.X, S.Y, S.NIW, S.NIF, S.kind); C = Cav(G, P); q = copy(S.q); apply_options!(saved_options(S)); println("MKL ", fast_lu_ready(), ", ", Threads.nthreads(), " threads, ", G.NI, " x ", G.NJ)
jacobian(C, q); GC.gc(); tj = @elapsed J = jacobian(C, q); tr = @elapsed residual(C, q); @printf("Jacobian %.2f s, residual %.3f s\n", tj, tr)
n = length(ARGS) > 2 ? parse(Int, ARGS[3]) : 4; p = copy(q); p[2:3, :, :] .*= 1 .+ 1e-6 .* sin.(1:G.NI)' .* ones(2, 1, G.NJ)[:, :, :] .* 1.0 .* reshape(sin.(1:G.NI), 1, :, 1)
kw = (cfl=1e8, growth=1.5, cflmax=1e10, cflramp=20.0, tol=1e-13, ref=reference(C), tupdate=:log, tlim=3.0, wet=true, verbose=false)
newton!(C, copy(p); steps=1, kw...); GC.gc(); t = @elapsed h = newton!(C, p; steps=n, kw...)[2]; F = functionals(C, p); @printf("%d Newton steps %.1f s (%.2f s each), residual %.1e to %.1e; C_L %.12f C_D %.12f\n", length(h)-1, t, t/max(1, length(h)-1), h[1], h[end], F.cl, F.cd)
adjoints(C, q; names=(:cl,), wet=true); GC.gc(); t = @elapsed (psi, res) = adjoints(C, q; names=(:cl, :cd, :cpmin), wet=true); w = [sin(0.1k) for k in 1:length(q)]
@printf("exact derivatives (matrix, factors, three solves) %.1f s; left %s; projections %.14e %.14e %.14e\n", t, join((@sprintf("%.1e", r) for r in values(res)), " "), dot(vec(psi.cl), w), dot(vec(psi.cd), w), dot(vec(psi.cpmin), w))
