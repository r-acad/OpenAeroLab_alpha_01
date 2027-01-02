# read_decay.jl <file .csv> <growth> <strouhal> <steady lift> <scheme bdf2|be|exact> <dt> [from=0] [to=Inf]: the lift of a march in time against the mode's prediction. First the mode's own rate and frequency
# (carried over to the time scheme), only its start fitted; then rate and frequency free. steps.sh calls it.
using LinearAlgebra, Printf
f, g, st, L0, sch, dt = ARGS[1], parse.(Float64, ARGS[2:4])..., ARGS[5], parse(Float64, ARGS[6]); a = length(ARGS) > 6 ? parse(Float64, ARGS[7]) : 0.; b = length(ARGS) > 7 ? parse(Float64, ARGS[8]) : Inf
D = [split(l, ',') for l in eachline(f)]; h = D[1]; it = findfirst(==("t"), h); il = findfirst(==("CL"), h); X = [(parse(Float64, d[it]), parse(Float64, d[il])) for d in D[2:end] if length(d) == length(h)]; X = [x for x in X if a <= x[1] <= b]; t = first.(X); y = last.(X) .- L0
lam = complex(g, 2pi*st); ld = sch == "exact" ? lam : sch == "be" ? -log(1 - lam*dt)/dt : (z = (2 - sqrt(4 - 4*.5*(1.5 - lam*dt)))/(2*.5); -log(z)/dt)
fit(l) = (M = [real.(exp.(l .* t)) -imag.(exp.(l .* t))]; c = M\y; (c, y .- M*c))
c, r = fit(ld); amp = hypot(c...); @printf("%s: %d points, t %.2f to %.2f; mode %.5f, St %.5f, in the scheme %.5f, %.5f\n", f, length(t), t[1], t[end], g, st, real(ld), imag(ld)/2pi)
@printf("  prediction laid over: start amplitude %.6f, largest difference %.6f (%.1f %%)\n", amp, maximum(abs, r), 100maximum(abs, r)/amp)
best = (Inf, ld); for s in range(-.25, .05; length=121), w in range(0, .05; length=101); l = complex(s, 2pi*w); q = norm(fit(l)[2]); global best; q < best[1] && (best = (q, l)); end
let l = best[2], q = best[1], d = [.0025, 2pi*.0005]; for _ in 1:200; ok = false; for (i, j) in ((1, 0), (-1, 0), (0, 1), (0, -1)); m = l + complex(i*d[1], j*d[2]); v = norm(fit(m)[2]); v < q && (l = m; q = v; ok = true); end; ok || (d ./= 2); end; global best = (q, l); end
l = best[2]; c2, r2 = fit(l); @printf("  free fit: growth %.5f (%+.1f %% of the prediction), Strouhal %.5f (%+.1f %%), largest difference %.6f (%.1f %%)\n", real(l), 100(real(l)/real(ld) - 1), imag(l)/2pi, 100(imag(l)/imag(ld) - 1), maximum(abs, r2), 100maximum(abs, r2)/hypot(c2...))
