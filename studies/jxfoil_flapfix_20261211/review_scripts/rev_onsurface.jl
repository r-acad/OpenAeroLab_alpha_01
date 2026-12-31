# Reviewer (11 Dec 2026): hinge on the closing surface (y/t 0 with d > 0, y/t 1 with d < 0). The correct cut (XFOIL's SSS returns
# S1 = S2 = SS when the hinge is on the surface) is the hinge point itself: fixed surface up to it, rotated flap from it.
using JXfoil, Printf
include(joinpath(@__DIR__, "rev_sections.jl"))
side(f, up) = (ile = argmin(f.x); up ? (f.x[ile:-1:1], f.y[ile:-1:1]) : (f.x[ile:end], f.y[ile:end]))
minseg(x, y) = minimum(hypot(x[k+1] - x[k], y[k+1] - y[k]) for k in 1:length(x)-1)
function xrev(x, xh; w = 0.15)
    n = 0; for k in 2:length(x); a = x[k-1]; b = x[k]; (xh - w < a < xh + w || xh - w < b < xh + w) && b <= a && (n += 1); end; n
end
cnt = Dict{String,Int}(); add(k) = (cnt[k] = get(cnt, k, 0) + 1); exs = String[]
for (lab, af) in rev_sections(), xh in (0.6, 0.7, 0.75, 0.8, 0.9), d in (1.0, 3.0, 5.0, 10.0, 20.0, 30.0), sg in (1, -1)
    dd = sg * d; yht = dd > 0 ? 0.0 : 1.0
    hx, hy = flap_hinge(af, xh; yhinge = yht)
    for cl in (:legacy, :intersect)
        add("$cl cases")
        f = try deflect_flap(af, xh, dd; yhinge = yht, close = cl) catch e; add("$cl error"); length(exs) < 8 && push!(exs, "$cl $lab $xh $dd: " * first(sprint(showerror, e), 80)); continue end
        cx, cy = side(f, dd < 0)
        dh = minimum(hypot(cx[k] - hx, cy[k] - hy) for k in eachindex(cx))       # is the hinge a node of the closing side?
        dh > 1e-12 && add("$cl hinge not on closing side")
        dh > 1e-12 && cl == :intersect && length(exs) < 8 && push!(exs, @sprintf("intersect %s xh=%.2f d=%+.0f: closing side misses the hinge by %.1e", lab, xh, dd, dh))
        xrev(cx, xh) > 0 && add("$cl closing xrev")
        minseg(cx, cy) < 1e-10 && add("$cl closing sliver")
    end
end
for k in sort(collect(keys(cnt))); @printf("  %-34s %d\n", k, cnt[k]); end
foreach(println, exs)
