# Reviewer's reproduction of the B5 c2 change (11 Dec 2026): n66, flap +5 deg at 0.75 (y/t 0.5), Re 3e6, Mach 0.15, free transition
# (Ncrit 9), alpha 0. The flap-0 C_L and the default outline are recomputed here, not taken from the battery's files.
#   julia --project=<pkg_new> rev_b5c2.jl
using JXfoil, Printf
const PRIV = normpath(joinpath(@__DIR__, "..", ".."))
const BATT = joinpath(PRIV, "validation", "jxfoil_battery_20261211", "sections")
pr(s) = (println(s); flush(stdout))
function write8(file, name, x, y)                     # 8 decimals, as the battery writes its files
    open(file, "w") do io
        println(io, name)
        for k in eachindex(x); @printf(io, "%12.8f %12.8f\n", x[k], y[k]); end
    end
end
af = load_airfoil(joinpath(BATT, "n66.dat"))
fdef = deflect_flap(af, 0.75, 5.0); fint = deflect_flap(af, 0.75, 5.0; close = :intersect)
stored = load_airfoil(joinpath(BATT, "n66_f5.dat"))
pr(@sprintf("stored n66_f5.dat vs deflect_flap default: nodes %d / %d, max |diff| %.2e", length(stored.x), length(fdef.x),
            length(stored.x) == length(fdef.x) ? max(maximum(abs.(stored.x .- fdef.x)), maximum(abs.(stored.y .- fdef.y))) : NaN))
# the notch: closing-side nodes of the default that are not on the intersect outline
function dpoly(px, py, x, y)
    d = Inf
    for k in 1:length(x)-1
        ax, ay, bx, by = x[k], y[k], x[k+1], y[k+1]; l2 = (bx - ax)^2 + (by - ay)^2
        t = l2 > 0 ? clamp(((px - ax) * (bx - ax) + (py - ay) * (by - ay)) / l2, 0.0, 1.0) : 0.0
        d = min(d, hypot(px - ax - t * (bx - ax), py - ay - t * (by - ay)))
    end
    d
end
pr(@sprintf("largest distance of a default node to the intersect outline: %.2e", maximum(dpoly(fdef.x[k], fdef.y[k], fint.x, fint.y) for k in eachindex(fdef.x))))
tmp = joinpath(@__DIR__, "out", "n66_f5_intersect_rev.dat"); write8(tmp, "n66 flap 0.75 5 deg close=:intersect (reviewer)", fint.x, fint.y)
xfo = joinpath(BATT, "n66_f5_xf.dat")
run1(a) = solve_coupled_polar_viscal(a, [0.0]; reynolds = 3e6, ncrit = 9.0, sweep_anchor = 0.0, xtr_top = 1.0, xtr_bot = 1.0, mach = 0.15)[1]
row(r) = r.provenance.converged ? @sprintf("C_L %.5f C_D %.6f xtr top %.4f bot %.4f", r.cl, r.cd, r.top_xtr, r.bot_xtr) : "NOT CONVERGED"
t0 = time(); r0 = run1(af); cl0 = r0.cl
pr(@sprintf("flap 0 (n66.dat):                      %s   (%.0f s)", row(r0), time() - t0))
for (lab, a) in (("default, in memory", fdef), ("default, stored file", stored), ("intersect, 8-decimal file", load_airfoil(tmp)),
                 ("intersect, in memory", fint), ("XFOIL's FLAP outline", load_airfoil(xfo)))
    t = time(); r = run1(a)
    pr(@sprintf("flap 5 %-30s %s   increment %.5f  (%.0f s)", lab * ":", row(r), r.cl - cl0, time() - t))
end
