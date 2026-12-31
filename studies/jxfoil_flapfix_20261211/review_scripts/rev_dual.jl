# Reviewer's dual-number check of close = :intersect (11 Dec 2026).
#   julia --project=<pkg_new> rev_dual.jl
# Directions: 1 a y bump x(1-x)^2, 2 an x stretch x(1-x), 3 the deflection, 4 the hinge x. Dual values must equal the plain outline
# bit for bit; partials against central differences (h = 1e-6, 1e-7) of the whole outline.
using JXfoil, Printf
include(joinpath(@__DIR__, "rev_sections.jl"))
const PRIV = normpath(joinpath(@__DIR__, "..", ".."))
const BATT = joinpath(PRIV, "validation", "jxfoil_battery_20261211", "sections")
S = Dict(rev_sections())
S["n652415"] = load_airfoil(joinpath(BATT, "n652415.dat")); S["n66"] = load_airfoil(joinpath(BATT, "n66.dat"))
cases = [("n6409", 0.50, 1.0, :xfoil, 0.5), ("n0006_n61", 0.90, -0.3, :xfoil, 0.5), ("n4412_coarse25", 0.75, 12.0, :xfoil, 0.5),
         ("n2412_noisy", 0.60, -25.0, :inscribed, 0.5), ("n23012", 0.80, 40.0, :xfoil, 0.5), ("n652415", 0.75, -5.0, :xfoil, 0.3),
         ("n0024", 0.95, 20.0, :inscribed, 0.5), ("n66", 0.75, 5.0, :xfoil, 0.5), ("n0012_coarse15", 0.70, -10.0, :xfoil, 0.5),
         ("n2412_gap1pc", 0.85, 7.5, :inscribed, 0.5), ("n6409", 0.90, -45.0, :xfoil, 0.5), ("n2415_n101", 0.55, 0.1, :xfoil, 0.5)]
io = open(joinpath(@__DIR__, "out", "dual.txt"), "w"); pr(s) = (println(s); println(io, s); flush(io))
worst = 0.0
for (lab, xh, d, arc, yht) in cases
    af = S[lab]; n = length(af.x); xc = clamp.(af.x, 0, 1)
    yb = 0.02 .* xc .* (1 .- xc) .^ 2; xs = 0.01 .* xc .* (1 .- xc)
    afd = dual_airfoil(af, hcat(zeros(n), xs), hcat(yb, zeros(n)); extra = 2)
    f0 = deflect_flap(af, xh, d; arc = arc, yhinge = yht, close = :intersect)
    fd = try
        deflect_flap(afd, dual_scalar(xh, 4, 4), dual_scalar(d, 4, 3); arc = arc, yhinge = yht, close = :intersect)
    catch e
        pr("$lab xh=$xh d=$d $arc: dual call failed: " * first(sprint(showerror, e), 200)); continue
    end
    same = length(fd.x) == length(f0.x) && all(jx_value.(fd.x) .=== f0.x) && all(jx_value.(fd.y) .=== f0.y)
    line = @sprintf("%-15s xh=%.2f d=%+6.2f %-9s yh=%.1f n=%d dual values == plain: %s |", lab, xh, d, arc, yht, length(f0.x), same)
    for (k, mk) in enumerate((h -> (Airfoil(af.name, af.x, af.y .+ h .* yb), xh, d), h -> (Airfoil(af.name, af.x .+ h .* xs, af.y), xh, d),
                              h -> (af, xh, d + h), h -> (af, xh + h, d)))
        errs = Float64[]
        for h in (1e-6, 1e-7)
            ap, xp, dp = mk(h); am, xm, dm = mk(-h)
            p = deflect_flap(ap, xp, dp; arc = arc, yhinge = yht, close = :intersect); m = deflect_flap(am, xm, dm; arc = arc, yhinge = yht, close = :intersect)
            if length(p.x) != length(fd.x) || length(m.x) != length(fd.x)
                push!(errs, NaN); continue
            end
            gx = [jx_gradient(v)[k] for v in fd.x]; gy = [jx_gradient(v)[k] for v in fd.y]
            push!(errs, max(maximum(abs.(gx .- (p.x .- m.x) ./ 2h)), maximum(abs.(gy .- (p.y .- m.y) ./ 2h))))
        end
        global worst = max(worst, isnan(errs[1]) ? 0.0 : errs[1])
        line *= @sprintf(" d%d %.1e/%.1e", k, errs...)
    end
    pr(line)
end
pr(@sprintf("largest |dual - FD| at h = 1e-6: %.2e", worst))

# continuity of the corner along a deflection sweep (the plain search must not jump between crossings)
pr("\ncorner continuity sweeps (largest |corner step| / |deflection step|, rad; node count range)")
function corner_of(af, f, d)
    x0 = af.x; ile0 = argmin(x0); up = d < 0
    xs = up ? af.x[ile0:-1:1] : af.x[ile0:end]; ys = up ? af.y[ile0:-1:1] : af.y[ile0:end]
    ile = argmin(f.x); fx = up ? f.x[ile:-1:1] : f.x[ile:end]; fy = up ? f.y[ile:-1:1] : f.y[ile:end]
    k = 0; while fx[k+1] == xs[k+1] && fy[k+1] == ys[k+1]; k += 1; end
    (fx[k+1], fy[k+1])
end
for (lab, xh, d0, d1, arc) in (("n652415", 0.75, -3.0, -24.0, :xfoil), ("n66", 0.75, 3.0, 20.0, :xfoil), ("n4412_coarse25", 0.6, 0.05, 30.0, :xfoil),
                                ("n2412_noisy", 0.8, -0.05, -30.0, :inscribed), ("n0006_n61", 0.9, 0.01, 2.0, :xfoil))
    af = S[lab]; ds = range(d0, d1; length = 4001); mx = 0.0; nmin = typemax(Int); nmax = 0; prev = nothing
    for d in ds
        f = deflect_flap(af, xh, d; arc = arc, close = :intersect); c = corner_of(af, f, d)
        nmin = min(nmin, length(f.x)); nmax = max(nmax, length(f.x))
        prev === nothing || (mx = max(mx, hypot(c[1] - prev[1], c[2] - prev[2]) / deg2rad(step(ds) |> abs)))
        prev = c
    end
    pr(@sprintf("  %-15s xh=%.2f d %+.2f..%+.2f %-9s: %.3e (nodes %d..%d)", lab, xh, d0, d1, arc, mx, nmin, nmax))
end
close(io)
