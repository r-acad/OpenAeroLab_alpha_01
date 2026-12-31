# D-1 fix study (11 Dec 2026): shared helpers of the scripts in this folder. Needs `using JXfoil, Printf` in the caller.
#   sections()            the test sections: the battery's three coordinate files (XFOIL's NACA 0012 with 280 nodes, NACA 65(2)-415
#                         from TN 2149 Table 1, NACA 66(mod)-312 a=0.8) and JXfoil's NACA 4-digit sections, as Airfoil objects
#   fold_report(f, xh)    the fold tests of one flapped outline: x reversals on either surface near the hinge, self-intersections
#   readxy(file)          the battery's coordinate reader (flap_geometry.jl), also for XFOIL's SAVE files
const HERE_FF = @__DIR__
const PRIV_FF = normpath(joinpath(HERE_FF, "..", ".."))
const BATT_SEC = joinpath(PRIV_FF, "validation", "jxfoil_battery_20261211", "sections")

"The battery's reader: the first two numeric fields of every line that has them."
readxy(f) = (r = [parse.(Float64, split(l)[1:2]) for l in eachline(f) if length(split(l)) >= 2 && all(t -> tryparse(Float64, t) !== nothing, split(l)[1:2])];
             ([p[1] for p in r], [p[2] for p in r]))

"Write a coordinate file as the battery does (sections.jl: %12.8f), name line first."
function write_dat(file, name, x, y)
    open(file, "w") do io
        println(io, name)
        for k in eachindex(x); @printf(io, "%12.8f %12.8f\n", x[k], y[k]); end
    end
end

"The sections of the study: (label, Airfoil). Files from the battery; 4-digit sections from JXfoil's generator."
function sections(; files = true)
    s = Tuple{String,Airfoil}[]
    if files
        push!(s, ("n0012file", load_airfoil(joinpath(BATT_SEC, "n0012.dat"))))
        push!(s, ("n652415", load_airfoil(joinpath(BATT_SEC, "n652415.dat"))))
        push!(s, ("n66", load_airfoil(joinpath(BATT_SEC, "n66.dat"))))
    end
    for code in (12, 2412, 4412, 18); push!(s, ("naca$(lpad(code, 4, '0'))", naca4_airfoil(code))); end
    s
end

"Upper and lower surface node indices of a counter-clockwise outline, each from the leading edge (smallest x) aft."
surf_idx(x) = (ile = argmin(x); (collect(ile:-1:1), collect(ile:length(x))))

"""x reversals along either surface (leading edge aft) for nodes with xh - w < x < xh + w: a list of (surface, k, x[k-1], x[k]).
A reversal is x[k] <= x[k-1] (a vertical or backward step: the review's criterion with a zero margin)."""
function x_reversals(x, y, xh; w = 0.15)
    out = Tuple{Symbol,Int,Float64,Float64}[]
    for (lab, idx) in zip((:upper, :lower), surf_idx(x))
        for m in 2:length(idx)
            a = x[idx[m-1]]; b = x[idx[m]]
            (xh - w < b < xh + w || xh - w < a < xh + w) && b <= a && push!(out, (lab, idx[m], a, b))
        end
    end
    out
end

"The smallest x step along either surface within the window (positive: monotone)."
function min_xstep(x, xh; w = 0.15)
    best = Inf
    for idx in surf_idx(x), m in 2:length(idx)
        a = x[idx[m-1]]; b = x[idx[m]]
        (xh - w < b < xh + w || xh - w < a < xh + w) && (best = min(best, b - a))
    end
    best
end

orient(ax, ay, bx, by, cx, cy) = (d = (bx - ax) * (cy - ay) - (by - ay) * (cx - ax); d > 0 ? 1 : d < 0 ? -1 : 0)
onseg(ax, ay, bx, by, cx, cy) = min(ax, bx) <= cx <= max(ax, bx) && min(ay, by) <= cy <= max(ay, by)
"Whether segments a-b and c-d intersect or touch (exact orientation tests on the Float64 values)."
function seg_hit(ax, ay, bx, by, cx, cy, dx, dy)
    (max(ax, bx) < min(cx, dx) || max(cx, dx) < min(ax, bx) || max(ay, by) < min(cy, dy) || max(cy, dy) < min(ay, by)) && return false
    o1 = orient(ax, ay, bx, by, cx, cy); o2 = orient(ax, ay, bx, by, dx, dy); o3 = orient(cx, cy, dx, dy, ax, ay); o4 = orient(cx, cy, dx, dy, bx, by)
    (o1 != o2 && o3 != o4) && return true
    (o1 == 0 && onseg(ax, ay, bx, by, cx, cy)) || (o2 == 0 && onseg(ax, ay, bx, by, dx, dy)) ||
        (o3 == 0 && onseg(cx, cy, dx, dy, ax, ay)) || (o4 == 0 && onseg(cx, cy, dx, dy, bx, by))
end

"""Self-intersections of the outline as a closed polygon (the trailing-edge base included when the two end nodes differ): pairs of
non-adjacent segments that intersect or touch. Segments sharing an end point (equal coordinates) count as adjacent."""
function self_intersections(x, y)
    n = length(x); segs = [(k, k + 1) for k in 1:n-1]
    (x[1] != x[n] || y[1] != y[n]) && push!(segs, (n, 1))
    ns = length(segs); hits = Tuple{Int,Int}[]
    shares(s, t) = any((x[a] == x[b] && y[a] == y[b]) for a in s, b in t)
    for p in 1:ns-1, q in p+1:ns
        s = segs[p]; t = segs[q]
        shares(s, t) && continue
        seg_hit(x[s[1]], y[s[1]], x[s[2]], y[s[2]], x[t[1]], y[t[1]], x[t[2]], y[t[2]]) && push!(hits, (s[1], t[1]))
    end
    hits
end

"Duplicate consecutive nodes (zero-length segments)."
dup_nodes(x, y) = [k for k in 1:length(x)-1 if x[k] == x[k+1] && y[k] == y[k+1]]

"All fold tests of one flapped outline: (reversals, self-intersections, duplicates, smallest x step, ok)."
function fold_report(f, xh; w = 0.15)
    x = Float64.(collect(f.x)); y = Float64.(collect(f.y))
    r = x_reversals(x, y, xh; w = w); s = self_intersections(x, y); d = dup_nodes(x, y)
    (rev = r, selfx = s, dup = d, minstep = min_xstep(x, xh; w = w), ok = isempty(r) && isempty(s) && isempty(d))
end

"Distance of a point to a polyline."
function dpoly(px, py, x, y)
    d = Inf
    for k in 1:length(x)-1
        ax, ay, bx, by = x[k], y[k], x[k+1], y[k+1]; l2 = (bx - ax)^2 + (by - ay)^2
        t = l2 > 0 ? clamp(((px - ax) * (bx - ax) + (py - ay) * (by - ay)) / l2, 0.0, 1.0) : 0.0
        d = min(d, hypot(px - ax - t * (bx - ax), py - ay - t * (by - ay)))
    end
    d
end
"Directed distance of polyline a's nodes to polyline b, restricted to a's nodes passing `sel`: (largest, at x, at y)."
function directed(xa, ya, xb, yb; sel = (x, y) -> true)
    best = (0.0, NaN, NaN)
    for i in eachindex(xa)
        sel(xa[i], ya[i]) || continue
        d = dpoly(xa[i], ya[i], xb, yb); d > best[1] && (best = (d, xa[i], ya[i]))
    end
    best
end
