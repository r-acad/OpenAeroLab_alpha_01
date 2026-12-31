# Check of cav_adjoint_en.jl (cross-transfer plan item L3) at a free-transition state (run_case.jl trans=en): the coupled adjoint's
# derivative of the lift, the drag and the two transition stations along displacements of the section (Hicks-Henne bumps along the
# wall normal) against the central difference of two re-converged flows, each with its own trips iterated to the e^N reading of its
# own wall pressure (the mesh displaced by +h and -h, from the base state). The base state's fixed point is tightened first (the
# run stops at en_tol 1e-3; the difference needs the trips far closer than their change).
#   julia --startup-file=no --threads=6 --project=src test_adjoint_en.jl <tag> [h=1e-4] [bumps=upper:0.3,lower:0.3] [steps=40] [tol=5e-10]
#       [entol=1e-7] [enpasses=30] [enrelax=1.0] [ncrit=9] [enmach=0.02] [enh=1e-3] [cfl=20] [growth=1.5] [cflmax=1e8] [cflramp=1e4]
#       [adjointonly=1: no re-converged flows] [options overriding the state's]
include(joinpath(@__DIR__, "..", "cav_adjoint.jl"))
include(joinpath(@__DIR__, "..", "cav_adjoint_en.jl"))
tag = ARGS[1]; kv = Dict{String,String}(split(a, '=')[1] => split(a, '=')[2] for a in ARGS[2:end])
S = deserialize(joinpath(RESULTS, tag, "state.jls")); P = S.par; G = Geo(S.X, S.Y, S.NIW, S.NIF, S.kind); C = Cav(G, P); q = copy(S.q)
opt = merge(saved_options(S), kv); num(k, d) = parse(Float64, get(opt, k, string(d)))
foreach(println, apply_options!(opt)); TRIP_ON[] || error("the state ", tag, " carries no trips")
h = num("h", 1e-4); wet = num("wet", 0) > 0; ncrit = num("ncrit", 9.0); mach = num("enmach", 0.02); entol = num("entol", 1e-7); relax = num("enrelax", 1.0)
bumps = [(Symbol(split(b, ':')[1]), parse(Float64, split(b, ':')[2])) for b in split(get(kv, "bumps", "upper:0.3,lower:0.3"), ',')]
march!(Cx, qx) = newton!(Cx, qx; steps=Int(num("steps", 40)), cfl=parse(Float64, get(kv, "cfl", "20")), growth=parse(Float64, get(kv, "growth", "1.5")),
    cflmax=parse(Float64, get(kv, "cflmax", "1e8")), cflramp=parse(Float64, get(kv, "cflramp", "1e4")), tol=parse(Float64, get(kv, "tol", "5e-10")), ref=reference(Cx),
    verbose=false, tupdate=Symbol(get(opt, "tupdate", "clamp")), tlim=num("tlim", 3.0), wet=wet, trust=Symbol(get(opt, "trust", "rel")), wdiag=num("wdiag", 0) > 0)
"Trips and flow iterated to the fixed point on Cx from qx (changed in place) and the current trips: (trips, passes, Newton steps, last gap, lastres residual)."
function fixed_point!(Cx, qx)
    nst = 0; gap = NaN; lastres = NaN
    for pass in 1:Int(num("enpasses", 30))
        r = trans_read(Cx, qx; ncrit=ncrit, mach=mach); o = (TRIP_UPPER[], TRIP_LOWER[]); gap = max(abs(r.upper - o[1]), abs(r.lower - o[2]))
        gap < entol && return (o, pass - 1, nst, gap, lastres)
        TRIP_UPPER[] = clamp(o[1] + relax * (r.upper - o[1]), 0.005, 1.0); TRIP_LOWER[] = clamp(o[2] + relax * (r.lower - o[2]), 0.005, 1.0)
        _, hist = march!(Cx, qx); nst += length(hist); isempty(hist) || (lastres = hist[end])
    end
    ((TRIP_UPPER[], TRIP_LOWER[]), Int(num("enpasses", 30)), nst, gap, lastres)
end
t0 = time(); tb, passes, nst, gap, lastres = fixed_point!(C, q); F0 = functionals(C, q); r0 = maximum(norms(C, residual(C, q)) ./ reference(C))
@printf("%s: %d x %d cells, Re %.3g, Ncrit %.1f; base fixed point: trips %.7f / %.7f (upper / lower) after %d passes, %d Newton steps, last gap %.1e (%.0f s); C_L %.6f, C_D %.7f; residual over the reference %.1e\n",
    tag, G.NI, G.NJ, P.Re, ncrit, tb[1], tb[2], passes, nst, gap, time() - t0, F0.cl, F0.cd, r0); flush(stdout)
names = (:cl, :cd); t = time(); a = adjoints_en(C, q; names, wet, ncrit, mach, h=num("enh", 1e-3))
@printf("coupled adjoint (%.0f s): |dR/dt| %.3e %.3e, |dT/dq| %.3e %.3e; I + U'Z = [%.4f %.4f; %.4f %.4f]; trips following the reading: %s %s; plain solves' residuals %s\n", time() - t,
    a.normU..., a.normV..., a.M2[1, 1], a.M2[1, 2], a.M2[2, 1], a.M2[2, 2], a.active[1], a.active[2], join([@sprintf("%s %.1e", nm, getfield(a.res, nm)) for nm in names], ", ")); flush(stdout)
for (side, xb) in bumps
    vx, vy = bump(G, xb, side); tk = time(); d = shape_derivative_en(C, q, a, vx, vy; ncrit, mach); ta = time() - tk
    @printf("bump on the %s side at x/c %.2f (adjoint part %.1f s)\n", side, xb, ta)
    for nm in keys(d)
        x = getfield(d, nm)
        @printf("   d %-10s per chord of bump height: coupled adjoint %+.6e (trips held %+.6e; at fixed flow %+.3e)\n", nm, x.total, x.frozen, x.partial)
    end
    flush(stdout)
    num("adjointonly", 0) > 0 && continue
    Fd = Any[]; Td = Any[]; info = String[]; tk = time()
    for sgn in (1.0, -1.0)
        Cd = on_mesh(C, displaced(G, sgn * h .* vx, sgn * h .* vy)); qd = copy(q); TRIP_UPPER[] = tb[1]; TRIP_LOWER[] = tb[2]
        _, hist = march!(Cd, qd)                                             # the displaced mesh with the base trips first
        tt, ps, ns, gp, ls = fixed_point!(Cd, qd)
        push!(Fd, functionals(Cd, qd)); push!(Td, tt); push!(info, @sprintf("%d passes, %d steps, gap %.1e, residual %.1e", ps, ns + length(hist), gp, isnan(ls) ? (isempty(hist) ? NaN : hist[end]) : ls))
    end
    TRIP_UPPER[] = tb[1]; TRIP_LOWER[] = tb[2]
    @printf("   re-converged flows with their own trips (height %.0e chord; %s; %.0f s)\n", h, join(info, " | "), time() - tk)
    for nm in keys(d)
        fd = nm === :trip_upper ? (Td[1][1] - Td[2][1]) / (2h) : nm === :trip_lower ? (Td[1][2] - Td[2][2]) / (2h) : (getfield(Fd[1], nm) - getfield(Fd[2], nm)) / (2h)
        x = getfield(d, nm)
        @printf("   d %-10s: coupled adjoint %+.6e, re-converged difference %+.6e, ratio %.5f (trips held: ratio %.5f)\n", nm, x.total, fd, x.total / fd, x.frozen / fd)
    end
    flush(stdout)
end
