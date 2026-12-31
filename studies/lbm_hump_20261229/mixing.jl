# mixing.jl <run> ... : speed and the eddies' own stresses (resolved part) over the height at the tunnel's stations, against the tunnel (noflow_vel_and_turb.exp.dat); means of 20 to 40 chords. x 1000, in U^2.
include("read_hump.jl")
wallh(r, x) = (i = clamp((x - r.x0)*r.M, 0., r.nx - 1e-6); k = floor(Int, i); t = i - k; ((1 - t)*r.zl[k+1] + t*r.zl[k+2] - r.base)/r.M)
runs = isempty(ARGS) ? ["hump_a2", "w300"] : ARGS; R = [(r = load(n); (n, r, means(r, 20., 40.)[1])) for n in runs]
E = merge(EXP); D = Dict(k => sort(v; by=a -> a[2]) for (k, v) in E)
for x in (.65, .66, .8, .9, 1.)
    d = D[x]; ye = [a[2] for a in d]; h = wallh(R[1][2], x); @printf("x/c %.2f, wall at %.4f\n  above   u: tunnel %s   |  uu: tunnel %s   |  ww   |  -uw\n", x, h, join(runs, " "), join(runs, " "))
    C = [map(q -> column(r, S, x, q; w=1.), ((S, i, k) -> S[i, k, 1]/r.U, (S, i, k) -> (S[i, k, 5] - S[i, k, 1]^2)/r.U^2, (S, i, k) -> (S[i, k, 7] - S[i, k, 3]^2)/r.U^2, (S, i, k) -> -(S[i, k, 8] - S[i, k, 1]*S[i, k, 3])/r.U^2)) for (n, r, S) in R]
    for a in (.001, .002, .003, .005, .0075, .01, .015, .02, .03, .04, .06, .08, .1); y = h + a; e(c) = ye[1] - .001 <= y <= ye[end] ? lin(ye, [b[c] for b in d], y) : NaN
        @printf("  %.4f  %6.3f %s | %6.2f %s | %6.2f %s | %6.2f %s\n", a, e(3), join([@sprintf("%6.3f", lin(c[1]..., y)) for c in C], " "), 1000e(5), join([@sprintf("%6.2f", 1000lin(c[2]..., y)) for c in C], " "), 1000e(6), join([@sprintf("%6.2f", 1000lin(c[3]..., y)) for c in C], " "), -1000e(7), join([@sprintf("%6.2f", 1000lin(c[4]..., y)) for c in C], " ")); end; end
