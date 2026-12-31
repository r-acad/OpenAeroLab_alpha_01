# Check of cav_adjoint.jl at a converged state: the adjoint's derivative of each functional along a few displacements of the
# section (Hicks-Henne bumps along the wall normal) against the central difference of two re-converged flows (the mesh
# displaced by +h and -h, Newton from the base state on each).
#   julia --startup-file=no --threads=6 --project=src test_adjoint.jl <tag> [h=1e-4] [bumps=upper:0.3,lower:0.3,upper:0.05] [steps=12] [tol=5e-10] [wet=1] [cfl=1e5] [cflramp=20] [trust=rel|mix: the re-converged flows] [hmesh=1e-7: the step of the adjoint's mesh derivative; 8 Dec 2026: at 1e-6 it straddled a switch at one cell of cyT5_12_d, 1e-7 did not] [options overriding the state's]
include(joinpath(@__DIR__, "..", "cav_adjoint.jl"))
tag = ARGS[1]; kv = Dict{String,String}(split(a, '=')[1] => split(a, '=')[2] for a in ARGS[2:end]); num(k, d) = parse(Float64, get(kv, k, string(d)))
S = deserialize(joinpath(RESULTS, tag, "state.jls")); P = S.par; G = Geo(S.X, S.Y, S.NIW, S.NIF, S.kind); C = Cav(G, P); q = S.q
foreach(println, apply_options!(merge(saved_options(S), kv))); h = num("h", 1e-4); steps = Int(num("steps", 12)); tol = num("tol", 5e-10); wet = num("wet", 0) > 0
bumps = [(Symbol(split(b, ':')[1]), parse(Float64, split(b, ':')[2])) for b in split(get(kv, "bumps", "upper:0.3,lower:0.3,upper:0.05"), ',')]
F0 = functionals(C, q); r0 = maximum(norms(C, residual(C, q)) ./ reference(C))
@printf("%s: %d x %d cells, sigma %.3f; C_L %.6f, C_D %.7f, vapour %.4e, smooth minimum Cp %.5f (hard minimum %.5f); residual over the reference %.1e\n",
    tag, G.NI, G.NJ, P.sigma, F0.cl, F0.cd, F0.vapour, F0.cpmin, F0.cpmin_hard, r0); flush(stdout)
names = F0.vapour > 0 ? (:cl, :cd, :vapour, :cpmin) : (:cl, :cd, :cpmin)
t = time(); psi, res = adjoints(C, q; names, wet)
println("adjoint solves (Jacobian, one factorisation of its transpose, ", length(names), " solves): ", round(time() - t; digits=0), " s; relative residuals ", join([@sprintf("%s %.1e", nm, getfield(res, nm)) for nm in names], ", ")); flush(stdout)
for (side, xb) in bumps
    vx, vy = bump(G, xb, side); t = time()
    d = shape_derivative(C, q, psi, vx, vy; h=num("hmesh", 1e-7)); ta = time() - t; Fd = Any[]; t = time(); info = String[]
    for sgn in (1.0, -1.0)
        Cd = on_mesh(C, displaced(G, sgn * h .* vx, sgn * h .* vy)); qd = copy(q)
        _, hist = newton!(Cd, qd; steps, cfl=num("cfl", 1e5), growth=2.0, tol, ref=reference(Cd), verbose=false, tupdate=:log, tlim=3.0, wet, trust=Symbol(get(kv, "trust", "rel")), cflramp=num("cflramp", 20.0))
        push!(Fd, functionals(Cd, qd)); push!(info, @sprintf("%d steps to %.1e", length(hist), isempty(hist) ? NaN : hist[end]))
    end
    @printf("bump on the %s side at x/c %.2f (height %.0e chord for the difference; re-converged: %s; adjoint part %.1f s, two flows %.0f s)\n", side, xb, h, join(info, ", "), ta, time() - t)
    for nm in names
        fd = (getfield(Fd[1], nm) - getfield(Fd[2], nm)) / (2h); a = getfield(d, nm)
        @printf("   d %-7s per chord of bump height: adjoint %+.6e (of it at fixed flow %+.3e), re-converged difference %+.6e, ratio %.5f\n", nm, a.total, a.partial, fd, a.total / fd)
    end
    flush(stdout)
end
