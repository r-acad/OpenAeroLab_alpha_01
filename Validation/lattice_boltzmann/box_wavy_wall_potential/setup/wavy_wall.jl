# wavy_wall.jl <output folder> [slim a L ...] : flow without friction in a channel whose lower wall is a wave of height +-a and length L (cells); the upper wall is flat, L above.
#   from the repository's folder:  julia --project=solvers/pbcav_s1030/src/pbcav --threads=4 Validation/lattice_boltzmann/box_wavy_wall_potential/setup/wavy_wall.jl my_results
# Exact flow: a series for the stream function, fitted on the wall. Compared: pressure at the centroids of the cells within 1.5 cells of the wall, shifted to the same mean, over the exact swing there.
# slim: extra viscosity in thin cut cells (0: none; 0.02: the value used for the flow over NASA's hump). Read after four wavelengths of travel, mean over the fifth.
using KernelAbstractions, Printf, LinearAlgebra
const BOX = get(ENV, "TURBULENCE_BOX", joinpath(@__DIR__, "..", "..", "..", "..", "solvers", "turbulence_box")); include(joinpath(BOX, "hbox.jl")); using .HBox; const T = Float64
function exact(a, L, H, U)      # stream function: 0 on the upper wall, -U H on the wave
    k = 2pi/L; n = 24; xs = range(0, L; length=121)[1:end-1]; h(x) = a*cos(k*x); g(m, z) = m == 0 ? z - H : sinh(m*k*(z - H))/cosh(m*k*H)
    A = [cos(m*k*x)*g(m, h(x)) for x in xs, m in 0:n]; b = A \ fill(-U*H, length(xs)); rest = maximum(abs, A*b .+ U*H)/(U*H)
    u(x, z) = sum(b[m+1]*cos(m*k*x)*(m == 0 ? 1. : m*k*cosh(m*k*(z - H))/cosh(m*k*H)) for m in 0:n); w(x, z) = sum(b[m+1]*m*k*sin(m*k*x)*g(m, z) for m in 1:n); u, w, rest
end
function wave(a, L, slim; U=.04)
    H = float(L); z0 = 2.3 + a; u, w, rest = exact(a, L, H, U); zl = [z0 + a*cos(2pi*i/L) for i in 0:L]; zu = fill(z0 + H, L + 1); nz = ceil(Int, z0 + H) + 2
    s = HBox.setup(; nx=L, ny=4, nz, zl, zu, nu=1e-4*L/40, friction=(false, false), sgs=:none, mix=0., sw=1., sp=1., slim, u2=(x, z) -> (u(x, z - z0), 0., w(x, z - z0), 0.), T)
    HBox.step!(s, round(Int, 4L/U)); HBox.clear!(s); for _ in 1:round(Int, L/U)÷10; HBox.step!(s, 10); HBox.sample!(s); end
    st = Array(s.st) ./ s.nst; R = NTuple{5,Float64}[]
    for i in 1:L, k in 1:nz; (s.vol[i, k] > 0 && s.dist[i, k] < 1.5 && k < z0 + H/2) || continue; x = i - 1 + s.loc[1, i, k]; z = k - 1 + s.loc[3, i, k] - z0
        push!(R, (x/L, s.dist[i, k], -(u(x, z)^2 + w(x, z)^2)/U^2, 2st[i, k, 4]/3/U^2, (hypot(st[i, k, 1], st[i, k, 3]) - hypot(u(x, z), w(x, z)))/U)); end
    me = sum(r[3] for r in R)/length(R); mc = sum(r[4] for r in R)/length(R); R = [(r[1], r[2], r[3] - me, r[4] - mc, r[5]) for r in R]; sw = maximum(r[3] for r in R) - minimum(r[3] for r in R); R, sw, rest, minimum(v for v in s.vol if v > 0)
end
const OUT = ARGS[1]; mkpath(OUT); V = parse.(Float64, ARGS[2:end]); JOBS = isempty(V) ? [(sl, a, L) for sl in (0., .02) for (a, L) in ((2., 40), (4., 80), (1., 80), (4., 40), (8., 160))] : [(V[i], V[i+1], Int(V[i+2])) for i in 1:3:length(V)]
open(joinpath(OUT, "errors.csv"), "w") do e; open(joinpath(OUT, "wall_pressure.csv"), "w") do p
    println(e, "extra,height,length,slope,smallest_cell,mean_square_percent,largest_percent,speed_mean_square_percent,series_rest"); println(p, "extra,height,length,x,distance,exact,computed")
    for (sl, a, L) in JOBS; R, sw, rest, small = wave(a, L, sl); d = [r[4] - r[3] for r in R]; rms(v) = sqrt(sum(abs2, v)/length(v))
        for h in (stdout, e); @printf(h, "%g,%g,%d,%.3f,%.4f,%.3f,%.2f,%.3f,%.1e\n", sl, a, L, 2pi*a/L, small, 100rms(d)/sw, 100maximum(abs, d)/sw, 100rms([r[5] for r in R]), rest); flush(h); end
        for r in R; @printf(p, "%g,%g,%d,%.5f,%.4f,%.6f,%.6f\n", sl, a, L, r[1:4]...); end; flush(p); end; end; end
