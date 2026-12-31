# r5_nose.jl : R5, the control's nose in the transonic design tools (arc :inscribed, :xfoil) against the app's (arc :tangent, height 0.5), hinge 0.70, +-30, 10 degrees
using JXfoil, Printf
const JX = JXfoil; const B = normpath(joinpath(@__DIR__, "..")); const F = [("naca0012", joinpath(B, "ks_paper_20261114", "transition_aft", "naca0012_tmr_sharp_jx.dat")), ("nlf0416", joinpath(B, "laminar_transition", "data", "nlf0416.dat"))]
function dist(a, b)                                                              # greatest distance of a node of one outline from the line of the other
    maximum(1:length(a.x)) do i; minimum(1:length(b.x)-1) do k; dx = b.x[k+1] - b.x[k]; dy = b.y[k+1] - b.y[k]; l = dx^2 + dy^2; t = l > 0 ? clamp(((a.x[i] - b.x[k])*dx + (a.y[i] - b.y[k])*dy)/l, 0, 1) : 0.0; hypot(a.x[i] - b.x[k] - t*dx, a.y[i] - b.y[k] - t*dy); end; end
end
turn(x, y) = maximum(2:length(x)-1) do i; a = atan(y[i] - y[i-1], x[i] - x[i-1]); b = atan(y[i+1] - y[i], x[i+1] - x[i]); .6 < x[i] < .8 ? abs(rem2pi(b - a, RoundNearest)) : 0.0; end
for (n, f) in F
    isfile(f) || (println(n, ": no file ", f); continue); P = [parse.(Float64, split(l)[1:2]) for l in eachline(f) if occursin(r"^\s*[-0-9.]+[eE0-9+-]*\s+[-0-9.]", l)]; af = JX.Airfoil(n, getindex.(P, 1), getindex.(P, 2))
    for d in (30.0, 10.0, -30.0)
        a = JX.deflect_flap(af, .70, d; arc=:inscribed, narc=24); t = JX.deflect_flap(af, .70, d; arc=:tangent, yhinge=.5, narc=24); x = JX.deflect_flap(af, .70, d; arc=:xfoil, narc=24)
        @printf("%-9s %+5.0f deg: inscribed against the app's %.1e chord; XFOIL's old arc against the app's %.1e\n", n, d, max(dist(a, t), dist(t, a)), max(dist(x, t), dist(t, x)))
    end
end
