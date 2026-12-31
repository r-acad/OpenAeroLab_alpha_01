# nose.jl <angle> : wall friction and pressure on the upper side near the nose, turbulent from the nose against laminar to a station (stored surface files); where the friction really rises behind the station
using DelimitedFiles, Printf
const A = parse(Float64, ARGS[1]); const R = joinpath(@__DIR__, "..", "..", "..", "stall_test_set_20261227", "results", "runs_m")
function up(f)
    L = filter(l -> !startswith(l, "#"), readlines(f)); h = strip.(split(L[1], ',')); D = [parse.(Float64, split(l, ',')) for l in L[2:end] if !isempty(l)]; c(n) = findfirst(==(n), lowercase.(h)); x = [d[c("x")] for d in D]; y = [d[c("y")] for d in D]; p = [d[c("cp")] for d in D]; i = findfirst(n -> occursin("cf", n), lowercase.(h)); q = [d[i] for d in D]
    k = argmax(p); a = y[max(1, k-20)] > y[min(end, k+20)] ? reverse(1:k) : (k:length(x)); a = [j for j in a if true]; s = [0.; cumsum(hypot.(diff(x[a]), diff(y[a])))]; (x=x[a], y=y[a], cp=p[a], cf=abs.(q[a]), s)
end
T = up(joinpath(@__DIR__, @sprintf("0012_turb_%05.2f.toml.surface.csv", A))); P = up(joinpath(R, @sprintf("0012_plain_%05.2f.toml.surface.csv", A)))
at(r, q) = (i = clamp(searchsortedlast(r.s, q), 1, length(r.s)-1); w = (q - r.s[i])/(r.s[i+1] - r.s[i]); f(v) = v[i] + w*(v[i+1] - v[i]); (f(r.x), f(r.y), f(r.cp), f(r.cf)))
println("angle ", A, "; along the wall from the stagnation point, chords;  x/c, speed at the edge from the pressure (U), friction x 1000 of U^2/2: turbulent nose | laminar nose")
for q in (.002, .005, .01, .015, .02, .025, .03, .035, .04, .045, .05, .06, .07, .08, .1, .15, .2, .3, .5); a, b = at(T, q), at(P, q); @printf("s %.3f  x %.4f  U %.2f  cf %6.2f | x %.4f  U %.2f  cf %6.2f\n", q, a[1], sqrt(max(0, 1 - a[3])), 1e3a[4], b[1], sqrt(max(0, 1 - b[3])), 1e3b[4]); end
