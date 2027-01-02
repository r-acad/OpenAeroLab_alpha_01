# shock_tube.jl : Sod's shock tube with the three-dimensional card solver on its 39-direction lattice
#   julia shock_tube.jl make <folder>      writes <folder>/CASES/sod_default and sod_low_floor (config.yaml beside this program, and a marker body)
#   then, from the repository's folder, for each of the two names:   julia --project=src -t 4 --check-bounds=no -O3 src/main.jl --case <folder>/CASES/<name>
#   julia shock_tube.jl read <folder> <output folder>      profiles.csv and errors.csv
# The program works in groups of 8 steps and names a file after the last multiple of 10 it has passed: the files 10, 20, 30 hold the states after 16, 24 and 32 steps.
# Left: density 1, temperature 1; right: 0.125, 0.8; pressure = density x temperature, ratio of the specific heats 1.4. One step of the program is sqrt(2/3)/48 of the tube's unit of time, because the lattice's own speed squared is 2/3.
using Printf
const V3 = NTuple{3,Float64}; const T0 = sqrt(2/3)/48; const CASES = ("sod_default" => "0.42", "sod_low_floor" => "0.05")
function box(path, hi::V3)
    p = [(x, y, z) for (x, y, z) in ((0., 0., 0.), (hi[1], 0., 0.), (hi[1], hi[2], 0.), (0., hi[2], 0.), (0., 0., hi[3]), (hi[1], 0., hi[3]), hi, (0., hi[2], hi[3]))]; T = [(p[q[1]], p[q[i]], p[q[i+1]]) for q in ((1, 4, 3, 2), (5, 6, 7, 8), (1, 2, 6, 5), (4, 8, 7, 3), (1, 5, 8, 4), (2, 3, 7, 6)) for i in 2:3]
    open(path, "w") do o; write(o, zeros(UInt8, 80), UInt32(length(T))); for (a, b, c) in T; u = b .- a; w = c .- a; n = (u[2]*w[3] - u[3]*w[2], u[3]*w[1] - u[1]*w[3], u[1]*w[2] - u[2]*w[1]); n = n ./ sqrt(sum(abs2, n)); for v in (n, a, b, c), q in v; write(o, Float32(q)); end; write(o, UInt16(0)); end; end; end
"Exact solution of a tube with the states L and R (density, speed, pressure): a function of place over time, and the speed of the shock on the right."
function tube(L, R; g=1.4)
    a(s) = sqrt(g*s[3]/s[1]); f(p, s) = p > s[3] ? (p - s[3])*sqrt(2/((g+1)*s[1])/(p + (g-1)/(g+1)*s[3])) : 2a(s)/(g-1)*((p/s[3])^((g-1)/2g) - 1)
    lo, hi = 1e-8, 10max(L[3], R[3]); for _ in 1:200; p = (lo+hi)/2; f(p, L) + f(p, R) + R[2] - L[2] > 0 ? (hi = p) : (lo = p); end; p = (lo+hi)/2; u = (L[2]+R[2])/2 + (f(p, R) - f(p, L))/2
    rs(s) = p > s[3] ? s[1]*((p/s[3] + (g-1)/(g+1))/((g-1)/(g+1)*p/s[3] + 1)) : s[1]*(p/s[3])^(1/g); shock(s, sg) = s[2] + sg*a(s)*sqrt((g+1)/2g*p/s[3] + (g-1)/2g)
    function side(s, q, sg); p > s[3] && return sg*(q - shock(s, sg)) > 0 ? s : (rs(s), u, p); h = s[2] + sg*a(s); t = u + sg*a(s)*(p/s[3])^((g-1)/2g); sg*(q - h) > 0 && return s; sg*(q - t) < 0 && return (rs(s), u, p)
        c = 2/(g+1)*(a(s) + sg*(g-1)/2*(q - s[2])); (s[1]*(c/a(s))^(2/(g-1)), q - sg*c, s[3]*(c/a(s))^(2g/(g-1))); end
    (q -> q < u ? side(L, q, -1) : side(R, q, 1)), shock(R, 1); end
if ARGS[1] == "make"
    for (name, low) in CASES; d = joinpath(ARGS[2], "CASES", name); mkpath(d); box(joinpath(d, "marker.stl"), (1., 1., 1.)); write(joinpath(d, "config.yaml"), replace(read(joinpath(@__DIR__, "config.yaml"), String), "FLOOR" => low)); println(d); end
else
    folder, out = ARGS[2], ARGS[3]; mkpath(out); W, vs = tube((1., 0., 1.), (.125, 0., .1)); P = open(joinpath(out, "profiles.csv"), "w"); E = open(joinpath(out, "errors.csv"), "w"); println(P, "case,step,x,density,speed,pressure,temperature,exact_density,exact_speed,exact_pressure,exact_temperature"); println(E, "case,step,time,density,speed,pressure,temperature,shock,exact_shock")
    for (name, _) in CASES, (label, step) in ((10, 16), (20, 24), (30, 32)); d = joinpath(folder, "CASES", name, "RESULTS", "SLICES"); p = !isdir(d) ? String[] : [joinpath(a, q) for (a, _, b) in walkdir(d) for q in b if q == @sprintf("sod_profile_%06d.csv", label)]; isempty(p) && (println("not there: ", name, " ", step); continue)
        t = step*T0; R = [parse.(Float64, split(l, ',')) for l in eachline(p[1]) if !startswith(l, "#") && !isempty(l)]; x0 = (R[1][1] + R[end][1])/2; x = [r[1] - x0 for r in R]; N = [(r[2], r[3]*sqrt(1.5), r[4], r[5]) for r in R]; X = [(w = W(q/t); (w..., w[3]/w[1])) for q in x]; inner = findall(q -> abs(q) < 1.05vs*t + .1, x)
        m(k) = sum(abs(N[i][k] - X[i][k]) for i in inner)/length(inner)/maximum(abs(q[k]) for q in X); J = [i for i in inner if x[i] > .5vs*t]; s = J[argmin([N[min(i+1, end)][1] - N[max(i-1, 1)][1] for i in J])]
        @printf(E, "%s,%d,%.5f,%.5f,%.5f,%.5f,%.5f,%.4f,%.4f\n", name, step, t, m(1), m(2), m(3), m(4), x[s], vs*t); for i in eachindex(x); @printf(P, "%s,%d,%.5f,%s\n", name, step, x[i], join([@sprintf("%.5f", v) for v in (N[i]..., X[i]...)], ",")); end; end
    close(P); close(E); print(read(joinpath(out, "errors.csv"), String))
end
