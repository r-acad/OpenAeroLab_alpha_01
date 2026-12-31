# Reviewer (11 Dec 2026): classify the adversarial flags. For hinges >= 0.3 and y/t in (0.1, 0.5, 0.9): which flags sit on the closing
# side (LE -> TE of the closing surface of the output) and whether the legacy cut has the same flag. Also the unflapped sections.
using JXfoil, Printf
include(joinpath(@__DIR__, "rev_sections.jl"))
const PRIV = normpath(joinpath(@__DIR__, "..", ".."))
const BATT = joinpath(PRIV, "validation", "jxfoil_battery_20261211", "sections")
secs = rev_sections()
push!(secs, ("n652415", load_airfoil(joinpath(BATT, "n652415.dat")))); push!(secs, ("n66", load_airfoil(joinpath(BATT, "n66.dat"))))
push!(secs, ("n0012file", load_airfoil(joinpath(BATT, "n0012.dat")))); push!(secs, ("n0006", naca4_airfoil(6)))
function crosses(ax, ay, bx, by, cx, cy, dx, dy)            # proper crossings only (no touching)
    o(px, py, qx, qy, rx, ry) = sign((qx - px) * (ry - py) - (qy - py) * (rx - px))
    o1 = o(ax, ay, bx, by, cx, cy); o2 = o(ax, ay, bx, by, dx, dy); o3 = o(cx, cy, dx, dy, ax, ay); o4 = o(cx, cy, dx, dy, bx, by)
    o1 * o2 < 0 && o3 * o4 < 0
end
"Proper self-crossings of a polyline (x, y), segment pairs not adjacent."
function selfx(x, y)
    n = length(x); c = 0
    for p in 1:n-1, q in p+2:n-1
        crosses(x[p], y[p], x[p+1], y[p+1], x[q], y[q], x[q+1], y[q+1]) && (c += 1)
    end
    c
end
minseg(x, y) = length(x) < 2 ? Inf : minimum(hypot(x[k+1] - x[k], y[k+1] - y[k]) for k in 1:length(x)-1)
function xrev(x, xh; w = 0.15)
    n = 0
    for k in 2:length(x)
        a = x[k-1]; b = x[k]; (xh - w < a < xh + w || xh - w < b < xh + w) && b <= a && (n += 1)
    end
    n
end
side(f, up) = (ile = argmin(f.x); up ? (f.x[ile:-1:1], f.y[ile:-1:1]) : (f.x[ile:end], f.y[ile:end]))
pr(s) = println(s)
pr("unflapped sections: proper self-crossings, shortest segment")
for (lab, af) in secs; pr(@sprintf("  %-15s %d  %.2e", lab, selfx(af.x, af.y), minseg(af.x, af.y))); end
cnt = Dict{String,Int}()
add(k) = (cnt[k] = get(cnt, k, 0) + 1)
examples = Dict{String,Vector{String}}()
ex(k, s) = (v = get!(examples, k, String[]); length(v) < 6 && push!(v, s))
for (lab, af) in secs, xh in (0.3, 0.5, 0.6, 0.75, 0.9, 0.95, 0.98), d in (-60.0, -45.0, -30.0, -20.0, -10.0, -3.0, -1.0, -0.3, -0.1, -0.01, 0.01, 0.1, 0.3, 1.0, 3.0, 10.0, 20.0, 30.0, 45.0, 60.0),
    arc in (:xfoil, :inscribed), yht in (0.1, 0.5, 0.9)
    arc === :inscribed && yht != 0.5 && continue
    key = @sprintf("%s xh=%.2f d=%+.2f %s yh=%.1f", lab, xh, d, arc, yht)
    add("cases")
    fi = try deflect_flap(af, xh, d; arc = arc, yhinge = yht, close = :intersect) catch e; add("intersect error"); ex("intersect error", key * " " * first(sprint(showerror, e), 90)); nothing end
    fl = try deflect_flap(af, xh, d; arc = arc, yhinge = yht) catch e; add("legacy error"); nothing end
    fi === nothing && continue
    up = d < 0
    cx, cy = side(fi, up); ox, oy = side(fi, !up)
    flags_i = (selfx(fi.x, fi.y) > 0, minseg(fi.x, fi.y) < 1e-10, xrev(cx, xh) > 0, selfx(cx, cy) > 0, minseg(cx, cy) < 1e-10, xrev(ox, xh) > 0, minseg(ox, oy) < 1e-10)
    names = ("outline selfx", "outline sliver", "closing xrev", "closing selfx", "closing sliver", "opening xrev", "opening sliver")
    if fl !== nothing
        lx, ly = side(fl, up)
        flags_l = (selfx(fl.x, fl.y) > 0, minseg(fl.x, fl.y) < 1e-10, xrev(lx, xh) > 0, selfx(lx, ly) > 0, minseg(lx, ly) < 1e-10, false, false)
    else
        flags_l = ntuple(_ -> false, 7)
    end
    for k in 1:7
        if flags_i[k]
            add("intersect " * names[k]); k <= 5 && !flags_l[k] && (add("intersect only " * names[k]); ex("intersect only " * names[k], key))
        end
        k <= 5 && flags_l[k] && add("legacy " * names[k])
    end
end
pr("\ncounts (hinges 0.3..0.98, y/t 0.1/0.5/0.9):")
for k in sort(collect(keys(cnt))); pr(@sprintf("  %-32s %d", k, cnt[k])); end
pr("\nexamples:")
for k in sort(collect(keys(examples))); pr("  " * k * ":"); foreach(s -> pr("    " * s), examples[k]); end
