# solve.jl <repo> <state.jls> <lsolve or as saved> [relaxation of the outer vortex] [verbose]: the flow at an angle 0.1 degrees away from the saved one, with the settings of the design tool, and the exact derivatives there: seconds, steps, loads to all digits
include(joinpath(ARGS[1], "solvers", "hydrofoil", "cav_adjoint.jl"))
S = deserialize(ARGS[2]); P = S.par; G = Geo(S.X, S.Y, S.NIW, S.NIF, S.kind); q = copy(S.q); kv = saved_options(S); apply_options!(kv); ARGS[3] == "saved" || (LSOLVE[] = Symbol(ARGS[3]))
length(ARGS) > 3 && (VORTEX[] = parse(Float64, ARGS[4]))
name = "vortex $(VORTEX[]) " * "$(LSOLVE[]) $(isdefined(Main, :fast_lu_ready) && fast_lu_ready() ? "fast" : "umfpack")"; C = Cav(G, P)
kw = (cfl=length(ARGS) > 6 ? parse(Float64, ARGS[7]) : 1e3, growth=3.0, cflmax=length(ARGS) > 6 ? 1e12 : 1e6, tol=1e-9, ref=reference(C), tupdate=:log, tlim=3.0, wet=true, wdiag=true, verbose=length(ARGS) > 4, blowup=length(ARGS) > 5 ? parse(Float64, ARGS[6]) : 20.0)
newton!(C, copy(q); steps=2, kw...); adjoints(C, q; names=(:cl,), wet=true); LS_KEEP[] = nothing; GC.gc()                       # (compilation)
function turn!(P, da); c = cosd(da); s = sind(da); P.uinf, P.vinf = P.uinf * c - P.vinf * s, P.uinf * s + P.vinf * c; P.alpha_deg += da; end
turn!(P, 0.1); p = copy(q)
t = @elapsed h = newton!(C, p; steps=25, kw...)[2]; F = functionals(C, p); @printf("%-30s flow %5.1f s, %d steps (%.2f s each), residual %.1e to %.1e; C_L %.12f C_D %.12f\n", name, t, length(h)-1, t/max(1, length(h)-1), h[1], h[end], F.cl, F.cd)
t = @elapsed (psi, res) = adjoints(C, p; names=(:cl, :cd, :cpmin), wet=true); w = [sin(0.1k) for k in 1:length(q)]
@printf("%-30s derivatives %.1f s; left %s; projections %.12e %.12e %.12e\n", name, t, join((@sprintf("%.1e", r) for r in values(res)), " "), dot(vec(psi.cl), w), dot(vec(psi.cd), w), dot(vec(psi.cpmin), w))
LSOLVE[] === :direct || println("   ", name, ": ", ls_keeper().nfac, " factorisations, ", ls_keeper().ngm, " GMRES solves, ", ls_keeper().nits, " iterations")
