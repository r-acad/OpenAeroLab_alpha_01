# F4 of the review (11 Dec 2026): how many crossings does close = :intersect's search see, and how many pass its ordering test?
# Every crossing of the closing surface (leading edge aft) with its image rotated about the hinge, enumerated as cut_whole does
# (JXfoil._seg_intersect on plain values; ordering i + t <= j + u + 1e-9), counted as accepted or wrong-order.
#   julia --startup-file=no --threads=1 --project=<JXfoil> crossing_census.jl
# (1) real sections: the study's 7 and the reviewer's 10, hinges 0.30..0.95 inside the section (arc :xfoil at y/t 0.1, 0.5, 0.9;
#     arc :inscribed), deflections +-0.5..120 deg. (2) the hinge outside the section, beyond the closing surface (y/t -0.3 with
#     d > 0, 1.3 with d < 0). (3) a synthetic slab with a short wave on both surfaces near the hinge (the test's case), where the
#     distance from the hinge along the closing surface has several extrema. Writes out/crossing_census.txt.
using JXfoil, Printf
include(joinpath(@__DIR__, "common.jl"))
include(joinpath(PRIV_FF, "TEMP_DELETEABLE", "review_flapfix_20261211", "rev_sections.jl"))
io = open(joinpath(HERE_FF, "out", "crossing_census.txt"), "w"); pr(s) = (println(s); println(io, s); flush(io))

"All crossings for one case: a list of (accepted, r, i, t, j, u, point)."
function crossings(af, xh, d; arc = :xfoil, yhinge = 0.5)
    hx, hy = flap_hinge(af, xh; arc = arc, yhinge = yhinge); x = af.x; y = af.y; ile = argmin(x)
    idx = d > 0 ? (ile:length(x)) : (ile:-1:1); F = [(x[k], y[k]) for k in idx]; m = length(F)
    c = cos(deg2rad(d)); s = sin(deg2rad(d)); R = [(hx + (p[1] - hx) * c + (p[2] - hy) * s, hy - (p[1] - hx) * s + (p[2] - hy) * c) for p in F]
    dr(p, q) = (ax = p[1] - hx; ay = p[2] - hy; ex = q[1] - p[1]; ey = q[2] - p[2]; l2 = ex^2 + ey^2;
                w = l2 > 0 ? clamp(-(ax * ex + ay * ey) / l2, 0.0, 1.0) : 0.0; (hypot(ax + w * ex, ay + w * ey), max(hypot(ax, ay), hypot(q[1] - hx, q[2] - hy))))
    rg = [dr(F[k], F[k+1]) for k in 1:m-1]
    out = Tuple{Bool,Float64,Int,Float64,Int,Float64,Tuple{Float64,Float64}}[]
    for i in 1:m-1, j in 1:m-1
        (rg[i][1] > rg[j][2] + 1e-9 || rg[j][1] > rg[i][2] + 1e-9) && continue    # radius ranges apart: no crossing possible
        ok, p, t, u = JXfoil._seg_intersect(F[i], F[i+1], R[j], R[j+1]); ok || continue
        push!(out, (i + t <= j + u + 1e-9, hypot(p[1] - hx, p[2] - hy), i, t, j, u, p))
    end
    out
end

secs = vcat(sections(), rev_sections())
defl = [0.5, 1.0, 2.0, 3.0, 5.0, 10.0, 15.0, 20.0, 30.0, 45.0, 60.0, 90.0, 120.0]
pr("(1) real sections, hinge inside: $(length(secs)) sections x hinges 0.30..0.95 x deflections +-$(defl) x (xfoil y/t 0.1, 0.5, 0.9; inscribed)")
hist = Dict{Int,Int}(); nwrong = 0; ncase = 0; worst = ""; multi = []; nonec = String[]
for (lab, af) in secs, xh in 0.30:0.05:0.95, dd in defl, sg in (1, -1), (arc, yt) in ((:xfoil, 0.1), (:xfoil, 0.5), (:xfoil, 0.9), (:inscribed, 0.5))
    d = sg * dd; cr = try crossings(af, xh, d; arc = arc, yhinge = yt) catch e; continue end
    global ncase += 1; na = count(c -> c[1], cr); nw = count(c -> !c[1], cr); hist[na] = get(hist, na, 0) + 1; global nwrong += nw
    nw > 0 && length(worst) < 600 && (global worst *= @sprintf("\n    %s xh=%.2f d=%+g %s y/t %.1f: %d accepted, %d wrong-order", lab, xh, d, arc, yt, na, nw))
    na == 0 && push!(nonec, @sprintf("%s xh=%.2f d=%+g %s y/t %.1f", lab, xh, d, arc, yt))
    if na > 1
        acc = sort(filter(c -> c[1], cr); by = c -> (c[3], c[5])); rs = sort([c[2] for c in acc])
        f = deflect_flap(af, xh, d; arc = arc, yhinge = yt, close = :intersect)
        push!(multi, (lab = lab, xh = xh, d = d, arc = arc, yt = yt, na = na, firstnear = acc[1][2] == rs[1], r1 = rs[1], r2 = rs[2],
                      xfirst = acc[1][7][1], ok = isempty(x_reversals(f.x, f.y, xh))))
    end
end
pr(@sprintf("  %d cases; accepted crossings per case: %s; wrong-order crossings in all: %d%s", ncase,
            join(["$k: $(hist[k])" for k in sort(collect(keys(hist)))], ", "), nwrong, worst))
pr("  no crossing at all (ArgumentError expected): " * join(nonec, "; "))
pr(@sprintf("  cases with more than one accepted crossing: %d; by |deflection|: %s; by section: %s", length(multi),
            join(["$(a): $(count(q -> abs(q.d) == a, multi))" for a in defl if any(q -> abs(q.d) == a, multi)], ", "),
            join(["$(s): $(count(q -> q.lab == s, multi))" for s in unique([q.lab for q in multi])], ", ")))
pr(@sprintf("    of them, the first crossing in search order is not the nearest in %d; the chosen (nearest) outline x-monotone near the hinge in %d of %d;",
            count(q -> !q.firstnear, multi), count(q -> q.ok, multi), length(multi)))
pr(@sprintf("    nearest crossing at r %.4f..%.4f, the next at r %.4f..%.4f (ratio next/nearest at least %.2f)", minimum(q.r1 for q in multi), maximum(q.r1 for q in multi),
            minimum(q.r2 for q in multi), maximum(q.r2 for q in multi), minimum(q.r2 / q.r1 for q in multi)))
for q in multi[1:min(12, end)]
    pr(@sprintf("      %s xh=%.2f d=%+g %s y/t %.1f: %d accepted; nearest r %.4f, next %.4f; first in order at x %.4f%s", q.lab, q.xh, q.d, q.arc, q.yt, q.na, q.r1, q.r2,
                q.xfirst, q.firstnear ? " (= nearest)" : ""))
end
let small = filter(q -> abs(q.d) <= 30, multi)
    pr(@sprintf("    with |deflection| <= 30 deg: %d cases%s", length(small), isempty(small) ? "" : ": " * join([@sprintf("%s xh=%.2f d=%+g %s y/t %.1f", q.lab, q.xh, q.d, q.arc, q.yt) for q in small[1:min(10, end)]], "; ")))
end

pr("\n(2) the hinge outside the section, beyond the closing surface (arc :xfoil)")
for (lab, af) in secs[1:7], xh in (0.6, 0.75, 0.9), d in (5.0, -5.0, 20.0, -20.0)
    yt = d > 0 ? -0.3 : 1.3; cr = crossings(af, xh, d; yhinge = yt)
    r = try deflect_flap(af, xh, d; yhinge = yt, close = :intersect); "returns an outline" catch e; e isa ArgumentError ? "ArgumentError" : string(typeof(e)) end
    (lab == "n0012file" || lab == "naca4412") && pr(@sprintf("  %-9s xh=%.2f d=%+5.1f y/t %4.1f: %d accepted, %d wrong-order; deflect_flap: %s", lab, xh, d, yt,
                                                             count(c -> c[1], cr), count(c -> !c[1], cr), r))
end

pr("\n(3) synthetic slab, half-thickness 0.05, a wave A cos(2 pi (x - 0.75) / 0.04) with A = 0.004 on both surfaces within 0.08 of x = 0.75 (nodes")
pr("    every 0.002 there, symmetric about 0.75), hinge (0.75, 0): arc :xfoil, y/t 0.5")
function wavy_slab(; A = 0.004, lam = 0.04)
    xs = sort(unique(round.(vcat(0.0:0.02:0.6, 0.75 .+ (-75:75) .* 0.002, 0.9:0.02:1.0); digits = 12)))
    h(x) = x < 0.1 ? 0.05 * sqrt(x / 0.1) : x > 0.9 ? 0.05 * (1 - x) / 0.1 : 0.05
    win(x) = (a = abs(x - 0.75); a <= 0.08 ? 1.0 : a >= 0.12 ? 0.0 : 0.5 * (1 + cos(pi * (a - 0.08) / 0.04)))
    wv(x) = A * cos(2pi * (x - 0.75) / lam) * win(x)
    yu = [h(x) - wv(x) for x in xs]; yl = [-h(x) + wv(x) for x in xs]
    Airfoil("wavy slab", vcat(reverse(xs), xs[2:end]), vcat(reverse(yu), yl[2:end]))
end
ws = wavy_slab()
for d in (2.0, 4.0, 8.0, -4.0)
    cr = sort(filter(c -> c[1], crossings(ws, 0.75, d)); by = c -> (c[3], c[5]))     # cut_whole's loop order: fixed segment i, then j
    f = deflect_flap(ws, 0.75, d; close = :intersect); ile = argmin(f.x); idx = d > 0 ? (ile:length(f.x)) : (ile:-1:1)
    onf(p) = minimum(hypot(f.x[k] - p[1], f.y[k] - p[2]) for k in idx) < 1e-12
    pr(@sprintf("  d = %+g: %d accepted crossings, in search order:", d, length(cr)))
    for c in cr
        pr(@sprintf("      fixed segment %3d, t %.3f: point (%.6f, %+.6f), r %.6f%s%s", c[3], c[4], c[7][1], c[7][2], c[2],
                    c[2] == minimum(q[2] for q in cr) ? "  nearest" : "", onf(c[7]) ? "  <- deflect_flap's corner" : ""))
    end
    pr(@sprintf("    the first in search order is at x %.6f; outline x-monotone near the hinge: %s", cr[1][7][1], isempty(x_reversals(f.x, f.y, 0.75))))
end
close(io)
