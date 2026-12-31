# D-1 fix study (11 Dec 2026): the dual-number derivatives of deflect_flap(...; close = :intersect) against central differences in
# Float64 (the outline is pure Float64 arithmetic: no Float32 region), and the dual values against the plain outline bit for bit.
#   julia --startup-file=no --threads=1 --project=<worktree JXfoil> dual_check.jl
# 7 sections x hinges 0.70, 0.75 x deflections -15, -5, 5, 15 x both arcs; four directions: a thickness scaling (dY = y), a camber-like
# bump (dY = 0.01 sin^2(pi x)), a chordwise node motion (dX = 0.01 sin^2(pi x)) and the deflection (deg). Steps h = 1e-6 and 1e-7.
# Writes out/dual_check.txt.
using JXfoil, Printf
include(joinpath(@__DIR__, "common.jl"))
io = open(joinpath(HERE_FF, "out", "dual_check.txt"), "w"); pr(s) = (println(s); println(io, s))
pr("case | nodes | values bitwise | max |dual - FD(h=1e-6)| per direction (thickness, camber, chordwise, deflection) | same with h=1e-7 | max |dual| ")
worst6 = 0.0; worst7 = 0.0; nbit = 0; ncase = 0; nskip = 0
for (lab, af) in sections(), xh in (0.70, 0.75), d in (-15.0, -5.0, 5.0, 15.0), arc in (:xfoil, :inscribed)
    n = length(af.x); bump = 0.01 .* sin.(pi .* clamp.(af.x, 0, 1)) .^ 2
    afd = dual_airfoil(af, hcat(zeros(n, 2), bump), hcat(collect(af.y), bump, zeros(n)); extra = 1)
    fd = deflect_flap(afd, xh, dual_scalar(d, 4, 4); arc = arc, close = :intersect)
    f0 = deflect_flap(af, xh, d; arc = arc, close = :intersect)
    bit = all(jx_value.(fd.x) .=== f0.x) && all(jx_value.(fd.y) .=== f0.y); global nbit += bit; global ncase += 1
    mk = (s -> (Airfoil(af.name, af.x, af.y .* (1 + s)), d), s -> (Airfoil(af.name, af.x, af.y .+ s .* bump), d),
          s -> (Airfoil(af.name, af.x .+ s .* bump, af.y), d), s -> (af, d + s))
    errs = Dict{Float64,Vector{Float64}}(); big = 0.0; ok = true
    for h in (1e-6, 1e-7)
        e = Float64[]
        for (k, m) in enumerate(mk)
            ap, dp = m(h); am, dm = m(-h)
            p = deflect_flap(ap, xh, dp; arc = arc, close = :intersect); q = deflect_flap(am, xh, dm; arc = arc, close = :intersect)
            if !(length(p.x) == length(q.x) == length(fd.x))           # the cut moved to another segment within the step: not comparable
                ok = false; push!(e, NaN); continue
            end
            gx = [jx_gradient(v)[k] for v in fd.x]; gy = [jx_gradient(v)[k] for v in fd.y]
            push!(e, max(maximum(abs.(gx .- (p.x .- q.x) ./ (2h))), maximum(abs.(gy .- (p.y .- q.y) ./ (2h)))))
            big = max(big, maximum(abs.(gx)), maximum(abs.(gy)))
        end
        errs[h] = e
    end
    ok || (global nskip += 1)
    global worst6 = max(worst6, maximum(filter(!isnan, errs[1e-6]); init = 0.0)); global worst7 = max(worst7, maximum(filter(!isnan, errs[1e-7]); init = 0.0))
    pr(@sprintf("%s xh=%.2f d=%+.0f %s | %d | %s | %s | %s | %.3f", lab, xh, d, arc, length(fd.x), bit ? "yes" : "NO",
                join([@sprintf("%.1e", v) for v in errs[1e-6]], " "), join([@sprintf("%.1e", v) for v in errs[1e-7]], " "), big))
end
pr(@sprintf("cases %d; dual values bitwise equal to the plain outline in %d; largest |dual - FD| %.2e (h = 1e-6), %.2e (h = 1e-7); cases with a node-count change inside a step: %d",
            ncase, nbit, worst6, worst7, nskip))
close(io)
