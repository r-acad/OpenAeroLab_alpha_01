# Reviewer (11 Dec 2026): KS stage-21 final-reading outlines (t78_read seed/base/ctrl, t83_read base) at +-30 deg, hinge 0.70, default
# arc (jx_separation.jl: deflect_flap(af, 0.70, delta; arc = :xfoil)): legacy against close = :intersect, and the margin: the smallest
# |delta| from which the legacy cut finds the crossing on each side (below it the closing side is left uncut).
using JXfoil, Printf
const SD = normpath(joinpath(@__DIR__, "..", "..", "validation", "ks_paper_20261114", "stage21_design", "opt"))
rd(f) = (r = [parse.(Float64, split(l)[1:2]) for l in eachline(f) if length(split(l)) >= 2 && all(t -> tryparse(Float64, t) !== nothing, split(l)[1:2])];
         ([p[1] for p in r], [p[2] for p in r]))
function xrev(x, xh; w = 0.15)
    ile = argmin(x); n = 0
    for idx in (ile:-1:1, ile:length(x)), k in 2:length(idx)
        a = x[idx[k-1]]; b = x[idx[k]]; (xh - w < a < xh + w || xh - w < b < xh + w) && b <= a && (n += 1)
    end
    n
end
# uncut: the legacy closing side still holds the hinge-line point (x = xh exactly) as a node
uncut(af, f, xh, d) = (ile = argmin(af.x); xs = d < 0 ? af.x[ile:-1:1] : af.x[ile:end]; ys = d < 0 ? af.y[ile:-1:1] : af.y[ile:end];
                       yhs = JXfoil._surface_y_at(xs, ys, xh); any(f.x[k] == xh && f.y[k] == yhs for k in eachindex(f.x)))
for (dir, lab) in (("t78_read", "seed"), ("t78_read", "base"), ("t78_read", "ctrl"), ("t83_read", "base"))
    x, y = rd(joinpath(SD, dir, "t78_outline_$(lab).dat")); af = Airfoil("$dir $lab", reverse(x), reverse(y))
    for d in (30.0, -30.0)
        f = deflect_flap(af, 0.70, d); g = deflect_flap(af, 0.70, d; close = :intersect)
        same = length(f.x) == length(g.x)
        @printf("%s %-4s %+5.1f: nodes %d / %d, max node difference %s, legacy uncut %s, x reversals legacy %d intersect %d\n", dir, lab, d,
                length(f.x), length(g.x), same ? @sprintf("%.1e", max(maximum(abs.(f.x .- g.x)), maximum(abs.(f.y .- g.y)))) : "-",
                uncut(af, f, 0.70, d), xrev(f.x, 0.70), xrev(g.x, 0.70))
    end
    for sg in (1, -1)
        dmin = nothing
        for d in 0.5:0.5:30.0
            f = deflect_flap(af, 0.70, sg * d); uncut(af, f, 0.70, sg * d) || (dmin = d; break)
        end
        @printf("    %s %s: legacy cut first found at |delta| = %s deg (%s)\n", dir, lab, dmin === nothing ? "never <= 30" : string(dmin), sg > 0 ? "TE down" : "TE up")
    end
end
