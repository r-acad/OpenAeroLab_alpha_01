# JXfoil tests of deflect_flap's closing side cut as XFOIL's GDES FLAP cuts it (close = :intersect, 11 Dec 2026): no fold over a
# sweep of deflections and hinge positions, the corner where XFOIL puts it, the derivatives through it, and the default unchanged;
# then the degenerate cases: the hinge on the closing surface, no crossing, the hinge beyond the closing surface, two crossings.
# Included by runtests.jl; also runs alone, from the package folder (third_party/JXfoil): julia --project=. test/flap_close.jl
using JXfoil, Test, Printf

# NACA 65(2)-415, NACA TN 2149 Table 1 (per cent chord): the section on which the default construction folds (defect D-1)
const _UP652415 = [0 0; 0.313 1.208; 0.542 1.480; 1.016 1.900; 2.231 2.680; 4.697 3.863; 7.184 4.794; 9.682 5.578; 14.697 6.842;
    19.726 7.809; 24.764 8.550; 29.807 9.093; 34.854 9.455; 39.903 9.639; 44.953 9.617; 50.000 9.374; 55.043 8.910; 60.079 8.260;
    65.106 7.462; 70.124 6.542; 75.131 5.532; 80.126 4.447; 85.109 3.320; 90.080 2.175; 95.040 1.058; 100.000 0]
const _LO652415 = [0 0; 0.687 -1.008; 0.958 -1.200; 1.484 -1.472; 2.769 -1.936; 5.303 -2.599; 7.816 -3.098; 10.318 -3.510;
    15.303 -4.150; 20.274 -4.625; 25.236 -4.970; 30.193 -5.205; 35.146 -5.335; 40.097 -5.355; 45.047 -5.237; 50.000 -4.962;
    54.957 -4.530; 59.921 -3.976; 64.894 -3.342; 69.876 -2.654; 74.869 -1.952; 79.874 -1.263; 84.891 -0.628; 89.920 -0.107;
    94.960 0.206; 100.000 0]
# XFOIL 6.97's GDES FLAP (FLAP x, 999, 0.5, deflection) on naca4_airfoil(12) and (4412) written with 8 decimals: the fixed break it
# prints on the closing side (5 decimals), deflections of 10 deg or more (at a few degrees the crossing is too shallow to place a
# corner to 1e-5 from two descriptions of one surface: XFOIL's spline, JXfoil's polyline)
const XFOIL_CORNERS_FLAP_CLOSE = ((12, 0.75, 10.0, 0.75053, -0.03155), (12, 0.70, -20.0, 0.69715, 0.03692), (12, 0.80, 30.0, 0.79594, -0.02668),
    (4412, 0.75, -15.0, 0.75159, 0.05805), (4412, 0.70, 20.0, 0.69466, -0.00665), (4412, 0.80, -30.0, 0.79832, 0.04915))
_af652415() = Airfoil("NACA 65(2)-415", vcat(_UP652415[end:-1:1, 1], _LO652415[2:end, 1]) ./ 100, vcat(_UP652415[end:-1:1, 2], _LO652415[2:end, 2]) ./ 100)

# fold tests: x must increase along each surface (leading edge aft) near the hinge; no two non-adjacent segments may meet
function _x_monotone(f, xh; w = 0.15)
    x = f.x; ile = argmin(x)
    for idx in (ile:-1:1, ile:length(x)), k in 2:length(idx)
        a = x[idx[k-1]]; b = x[idx[k]]
        (xh - w < a < xh + w || xh - w < b < xh + w) && b <= a && return false
    end
    true
end
function _crosses(ax, ay, bx, by, cx, cy, dx, dy)
    o(px, py, qx, qy, rx, ry) = sign((qx - px) * (ry - py) - (qy - py) * (rx - px))
    (max(ax, bx) < min(cx, dx) || max(cx, dx) < min(ax, bx) || max(ay, by) < min(cy, dy) || max(cy, dy) < min(ay, by)) && return false
    o1 = o(ax, ay, bx, by, cx, cy); o2 = o(ax, ay, bx, by, dx, dy); o3 = o(cx, cy, dx, dy, ax, ay); o4 = o(cx, cy, dx, dy, bx, by)
    (o1 != o2 && o3 != o4) || (o1 == 0 && o2 == 0)              # a proper crossing, or collinear and overlapping boxes
end
function _self_intersects(f)
    x = f.x; y = f.y; n = length(x)
    same(a, b) = x[a] == x[b] && y[a] == y[b]
    for p in 1:n-1, q in p+2:n-1
        (same(p, q + 1) || same(p + 1, q) || same(p, q) || same(p + 1, q + 1)) && continue
        _crosses(x[p], y[p], x[p+1], y[p+1], x[q], y[q], x[q+1], y[q+1]) && return true
    end
    false
end
_dup(f) = any(f.x[k] == f.x[k+1] && f.y[k] == f.y[k+1] for k in 1:length(f.x)-1)
"Distance of (px, py) to the polyline of af."
_dpoly(af, px, py) = minimum(begin
        ax, ay, bx, by = af.x[k], af.y[k], af.x[k+1], af.y[k+1]; l2 = (bx - ax)^2 + (by - ay)^2
        t = l2 > 0 ? clamp(((px - ax) * (bx - ax) + (py - ay) * (by - ay)) / l2, 0.0, 1.0) : 0.0
        hypot(px - ax - t * (bx - ax), py - ay - t * (by - ay))
    end for k in 1:length(af.x)-1)

@testset "plain flap, closing side cut as XFOIL's FLAP (close = :intersect)" begin
    a12 = naca4_airfoil(12); a4412 = naca4_airfoil(4412); a65 = _af652415()
    # the earlier construction folds on the 65(2)-415 at -5 deg (D-1): kept under its name, for the earlier results
    @test !_x_monotone(deflect_flap(a65, 0.75, -5.0; close = :legacy), 0.75)
    @test _x_monotone(deflect_flap(a65, 0.75, -5.0), 0.75)
    @test deflect_flap(a65, 0.75, -5.0; close = :intersect).x == deflect_flap(a65, 0.75, -5.0).x
    @test_throws ArgumentError deflect_flap(a12, 0.75, 5.0; close = :other)
    # no fold: -30..30 deg, hinges 0.60..0.85, three sections, both arcs
    bad = String[]
    for (nm, af) in (("0012", a12), ("4412", a4412), ("65(2)-415", a65)), arc in (:xfoil, :inscribed), xh in 0.60:0.05:0.85, d in -30.0:1.0:30.0
        d == 0 && continue
        f = deflect_flap(af, xh, d; arc = arc, close = :intersect)
        (_x_monotone(f, xh) && !_self_intersects(f) && !_dup(f) && all(isfinite, f.x) && all(isfinite, f.y)) || push!(bad, "$nm $arc $xh $d")
    end
    isempty(bad) || println("folded: ", join(bad, "; "))
    @test isempty(bad)
    # the corner is XFOIL's (SSS): a point of the unflapped surface whose image turned back about the hinge (the flap point before
    # the deflection) is a point of the unflapped surface too, behind it, at the same distance from the hinge
    for (af, xh, d, arc) in ((a65, 0.75, -5.0, :xfoil), (a12, 0.70, 10.0, :xfoil), (a4412, 0.80, -20.0, :inscribed), (a4412, 0.65, 3.0, :xfoil))
        f = deflect_flap(af, xh, d; arc = arc, close = :intersect); xh_, yh_ = flap_hinge(af, xh; arc = arc)
        ile = argmin(f.x); idx = d < 0 ? (ile:-1:1) : (ile:length(f.x))
        # the corner: the closing-side node at which the surface turns by about the deflection
        function turn(k)
            i0, i1, i2 = idx[k-1], idx[k], idx[k+1]
            rad2deg(abs(atan((f.x[i1] - f.x[i0]) * (f.y[i2] - f.y[i1]) - (f.y[i1] - f.y[i0]) * (f.x[i2] - f.x[i1]),
                             (f.x[i1] - f.x[i0]) * (f.x[i2] - f.x[i1]) + (f.y[i1] - f.y[i0]) * (f.y[i2] - f.y[i1]))))
        end
        k = argmax([abs(f.x[idx[m]] - xh) < 0.05 ? turn(m) : 0.0 for m in 2:length(idx)-1]) + 1; c = idx[k]
        px, py = f.x[c], f.y[c]; r = deg2rad(-d)                       # the inverse rotation: anticlockwise by d
        qx = xh_ + (px - xh_) * cos(r) + (py - yh_) * sin(r); qy = yh_ - (px - xh_) * sin(r) + (py - yh_) * cos(r)
        @test _dpoly(af, px, py) < 1e-12 && _dpoly(af, qx, qy) < 1e-12
        @test qx > px && isapprox(hypot(px - xh_, py - yh_), hypot(qx - xh_, qy - yh_); atol = 1e-12)
    end
    # XFOIL's GDES FLAP on the same coordinates (naca4_airfoil written with 8 decimals; FLAP x, 999, y/t 0.5, deflection): its printed
    # fixed break on the closing side ("Top breaks" for a negative deflection, "Bot breaks" for a positive one), 5 decimals
    for (af, xh, d, xref, yref) in XFOIL_CORNERS_FLAP_CLOSE
        f = deflect_flap(af == 12 ? a12 : a4412, xh, d; close = :intersect)
        @test minimum(hypot(f.x[k] - xref, f.y[k] - yref) for k in eachindex(f.x)) < 3e-5
    end
    # a symmetric section: -d is the mirror of +d, node for node
    for xh in (0.65, 0.75, 0.85), d in (3.0, 10.0, 25.0)
        up = deflect_flap(a12, xh, d; close = :intersect); dn = deflect_flap(a12, xh, -d; close = :intersect)
        @test length(up.x) == length(dn.x) && maximum(abs.(reverse(dn.x) .- up.x)) < 1e-12 && maximum(abs.(reverse(dn.y) .+ up.y)) < 1e-12
    end
    # with the inscribed arc the earlier construction finds the crossing too: with merge = 0 the two cuts agree to rounding (with merge > 0
    # the legacy split also drops a closing-side node near the tangent point: at merge 0.1 up to 8e-5 chord apart on these sections)
    @test all(begin
            g = deflect_flap(af, xh, d; arc = :inscribed, close = :legacy); h = deflect_flap(af, xh, d; arc = :inscribed, close = :intersect)
            length(g.x) == length(h.x) && maximum(abs.(g.x .- h.x)) < 1e-12 && maximum(abs.(g.y .- h.y)) < 1e-12
        end for af in (a12, a4412, a65), xh in (0.65, 0.75, 0.85), d in (-25.0, -10.0, -3.0, 3.0, 10.0, 25.0))
    # derivatives through the cut (dual numbers against central differences, Float64): a thickness scaling, a camber-like
    # displacement and the deflection itself
    for (af, xh, d, arc) in ((a65, 0.75, -5.0, :xfoil), (a12, 0.75, 10.0, :xfoil), (a4412, 0.70, -12.0, :inscribed))
        n = length(af.x); bump = 0.01 .* sin.(pi .* clamp.(af.x, 0, 1)) .^ 2
        afd = dual_airfoil(af, zeros(n, 2), hcat(af.y, bump); extra = 1)
        fd = deflect_flap(afd, xh, dual_scalar(d, 3, 3); arc = arc, close = :intersect)
        f0 = deflect_flap(af, xh, d; arc = arc, close = :intersect)
        @test all(jx_value.(fd.x) .=== f0.x) && all(jx_value.(fd.y) .=== f0.y)     # the dual values are the plain outline's
        h = 1e-6
        for (k, mk) in enumerate((s -> (Airfoil(af.name, af.x, af.y .* (1 + s)), d), s -> (Airfoil(af.name, af.x, af.y .+ s .* bump), d),
                                  s -> (af, d + s)))
            ap, dp = mk(h); am, dm = mk(-h)
            p = deflect_flap(ap, xh, dp; arc = arc, close = :intersect); m = deflect_flap(am, xh, dm; arc = arc, close = :intersect)
            @test length(p.x) == length(fd.x) == length(m.x)
            fdx = (p.x .- m.x) ./ (2h); fdy = (p.y .- m.y) ./ (2h)
            @test maximum(abs.([jx_gradient(v)[k] for v in fd.x] .- fdx)) < 2e-6 && maximum(abs.([jx_gradient(v)[k] for v in fd.y] .- fdy)) < 2e-6
        end
    end
end

# The closing surface (leading edge aft) of a flapped outline, and of the unflapped section, as node indices.
_closing(f, d) = (ile = argmin(f.x); d > 0 ? (ile:length(f.x)) : (ile:-1:1))
"Crossings of the closing surface with its image rotated about the hinge that pass the ordering test (fixed point ahead), as counted
by the search in deflect_flap: (distance from the hinge, x of the crossing)."
function _accepted_crossings(af, xh, d; arc = :xfoil, yhinge = 0.5)
    hx, hy = flap_hinge(af, xh; arc = arc, yhinge = yhinge); F = [(af.x[k], af.y[k]) for k in _closing(af, d)]
    c = cos(deg2rad(d)); s = sin(deg2rad(d)); R = [(hx + (p[1] - hx) * c + (p[2] - hy) * s, hy - (p[1] - hx) * s + (p[2] - hy) * c) for p in F]
    out = Tuple{Float64,Float64}[]
    for i in 1:length(F)-1, j in 1:length(F)-1
        ok, p, t, u = JXfoil._seg_intersect(F[i], F[i+1], R[j], R[j+1])
        ok && i + t <= j + u + 1e-9 && push!(out, (hypot(p[1] - hx, p[2] - hy), p[1]))
    end
    out
end

@testset "close = :intersect, degenerate cases: hinge on the closing surface, no crossing, hinge outside, two crossings" begin
    a06 = naca4_airfoil(6; n = 61); a12 = naca4_airfoil(12); a18 = naca4_airfoil(18); a4412 = naca4_airfoil(4412)
    doesnotcross(f) = (e = try f(); nothing catch err; err end; e isa ArgumentError && occursin("does not cross", e.msg))
    # the hinge on the closing surface (y/t 0 with d > 0, 1 with d < 0): the only crossing is the hinge itself (t = u), which becomes
    # a closing-side node, as in XFOIL (SSS returns S1 = S2) and the legacy cut. Without the ordering test's tolerance, rounding
    # (i + t a few 1e-15 above j + u) rejected it on the first four cases (review F1)
    for (af, xh, d) in ((a06, 0.6, 10.0), (a06, 0.6, -10.0), (a06, 0.7, 5.0), (a06, 0.7, -5.0), (a4412, 0.75, 3.0), (a4412, 0.8, -20.0))
        yt = d > 0 ? 0.0 : 1.0; hx, hy = flap_hinge(af, xh; yhinge = yt)
        f = try deflect_flap(af, xh, d; yhinge = yt, close = :intersect) catch err; err end
        @test f isa Airfoil
        f isa Airfoil || continue
        @test minimum(hypot(f.x[k] - hx, f.y[k] - hy) for k in _closing(f, d)) < 1e-12
        @test _x_monotone(f, xh) && !_dup(f) && !_self_intersects(f)
    end
    # no crossing at all (a deflection near 180 deg; a flat two-node surface): an ArgumentError, not an outline
    @test doesnotcross(() -> deflect_flap(a4412, 0.75, 170.0; close = :intersect))
    @test doesnotcross(() -> deflect_flap(Airfoil("flat lower", [1.0, 0.5, 0.0, 1.0], [0.0, 0.06, 0.0, 0.0]), 0.7, 178.0; close = :intersect))
    # the ordering test: with the hinge beyond the closing surface every crossing has its fixed point behind the flap point, so none
    # passes: an ArgumentError. (With the hinge inside a section the polar angle about it grows along the closing surface, so no
    # crossing has the wrong order and only this case can show the test at work.)
    for (af, xh, d) in ((a12, 0.75, 5.0), (a12, 0.75, -5.0), (a4412, 0.6, 20.0), (a4412, 0.6, -20.0))
        yt = d > 0 ? -0.3 : 1.3
        @test doesnotcross(() -> deflect_flap(af, xh, d; yhinge = yt, close = :intersect))
    end
    # the nearest crossing: at small deflections the distance from the hinge along the closing surface also has a maximum near the
    # nose, which gives a second crossing there, found first by the search and far from the hinge. The cut is the one near the
    # hinge: the closing side keeps the section's own nodes well ahead of the hinge line.
    for (af, xh, d, arc, yt) in ((a18, 0.60, 0.5, :xfoil, 0.9), (a18, 0.60, -0.5, :xfoil, 0.1), (a18, 0.30, 3.0, :xfoil, 0.9),
                                 (a4412, 0.30, 0.5, :inscribed, 0.5))
        cr = _accepted_crossings(af, xh, d; arc = arc, yhinge = yt)
        @test length(cr) >= 2 && minimum(first.(cr)) < 0.6 * maximum(first.(cr)) && minimum(last.(cr)) < 0.01   # the case is degenerate as meant
        f = deflect_flap(af, xh, d; arc = arc, yhinge = yt, close = :intersect); orig = _closing(af, d)
        fwd = [k for k in _closing(f, d) if f.x[k] < xh - 0.05]
        @test !isempty(fwd) && all(any(f.x[k] == af.x[q] && f.y[k] == af.y[q] for q in orig) for k in fwd)
        @test _x_monotone(f, xh) && !_self_intersects(f)
    end
end
