# W1.10 battery, check A4 (REGISTRATION.md section 1): JXfoil's deflect_flap (arc = :xfoil, hinge x/c 0.75 at y/t 0.5) against
# XFOIL's GDES FLAP on the same input file. Reads sections/<s>_f<d>.dat (JXfoil) and sections/<s>_f<d>_xf.dat (XFOIL, with its log
# <s>_f<d>_xf.log for the hinge it printed). Writes one line per case to stdout (captured as out/A4_flap_geometry.txt).
#   julia --startup-file=no --project=<public>/third_party/JXfoil flap_geometry.jl <sections dir>
using JXfoil, Printf
dir = ARGS[1]
readxy(f) = (r = [parse.(Float64, split(l)[1:2]) for l in eachline(f) if length(split(l)) >= 2 && all(t -> tryparse(Float64, t) !== nothing, split(l)[1:2])];
             ([p[1] for p in r], [p[2] for p in r]))
function dpoly(px, py, x, y)
    d = Inf
    for k in 1:length(x)-1
        ax, ay, bx, by = x[k], y[k], x[k+1], y[k+1]; l2 = (bx - ax)^2 + (by - ay)^2
        t = l2 > 0 ? clamp(((px - ax) * (bx - ax) + (py - ay) * (by - ay)) / l2, 0.0, 1.0) : 0.0
        d = min(d, hypot(px - ax - t * (bx - ax), py - ay - t * (by - ay)))
    end
    d
end
directed(xa, ya, xb, yb) = (d = [dpoly(xa[i], ya[i], xb, yb) for i in eachindex(xa)]; i = argmax(d); (d[i], xa[i], ya[i]))
println("case | hinge JX | hinge XF | dhinge | TE JX (upper, lower) | TE XF | dTE | dist JX->XF (at) | dist XF->JX (at) | inviscid C_L 0 deg JX outline, XF outline, d | reading")
for s in ("n0012", "n652415", "n66"), d in (5, -5, 10)
    tag = d < 0 ? "m$(abs(d))" : "$(d)"
    xj, yj = readxy(joinpath(dir, "$(s)_f$(tag).dat")); xx, yx = readxy(joinpath(dir, "$(s)_f$(tag)_xf.dat"))
    log = read(joinpath(dir, "$(s)_f$(tag)_xf.log"), String)
    m = match(r"Flap hinge: x,y =\s*([-\d.]+)\s+([-\d.]+)", log); hx = parse.(Float64, m.captures)
    hj = flap_hinge(load_airfoil(joinpath(dir, "$(s).dat")), 0.75)
    dh = hypot(hj[1] - hx[1], hj[2] - hx[2])
    dte = max(hypot(xj[1] - xx[1], yj[1] - yx[1]), hypot(xj[end] - xx[end], yj[end] - yx[end]))
    a = directed(xj, yj, xx, yx); b = directed(xx, yx, xj, yj)
    cj = solve_inviscid_case(Airfoil("jx", xj, yj), 0.0).cl; cx = solve_inviscid_case(Airfoil("xf", xx, yx), 0.0).cl
    ok = dh <= 1e-5 && dte <= 2e-5 && max(a[1], b[1]) <= 5e-5 && abs(cj - cx) <= 5e-4
    @printf("%s %+d | %.5f %.5f | %.5f %.5f | %.1e | (%.6f %.6f) (%.6f %.6f) | (%.6f %.6f) (%.6f %.6f) | %.1e | %.2e (%.4f %.5f) | %.2e (%.4f %.5f) | %.5f %.5f %+.5f | %s\n",
            s, d, hj[1], hj[2], hx[1], hx[2], dh, xj[1], yj[1], xj[end], yj[end], xx[1], yx[1], xx[end], yx[end], dte, a[1], a[2], a[3], b[1], b[2], b[3], cj, cx, cj - cx, ok ? "HIT" : "MISS")
end
