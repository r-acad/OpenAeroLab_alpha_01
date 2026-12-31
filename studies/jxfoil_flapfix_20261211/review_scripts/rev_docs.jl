using JXfoil, Printf
include(joinpath(@__DIR__, "rev_sections.jl"))
const BATT = normpath(joinpath(@__DIR__, "..", "..", "validation", "jxfoil_battery_20261211", "sections"))
function xrev(x, xh; w = 0.15)
    ile = argmin(x); n = 0
    for idx in (ile:-1:1, ile:length(x)), k in 2:length(idx)
        a = x[idx[k-1]]; b = x[idx[k]]; (xh - w < a < xh + w || xh - w < b < xh + w) && b <= a && (n += 1)
    end
    n
end
n12 = load_airfoil(joinpath(BATT, "n0012.dat")); n65 = load_airfoil(joinpath(BATT, "n652415.dat"))
f12 = [d for d in -30:30 if d != 0 && xrev(deflect_flap(n12, 0.75, Float64(d)).x, 0.75) > 0]
f65 = [d for d in -30:30 if d != 0 && xrev(deflect_flap(n65, 0.75, Float64(d)).x, 0.75) > 0]
println("README fold examples, hinge 0.75, legacy, integer deflections -30..30 with an x reversal near the hinge:")
println("  XFOIL's 280-node NACA 0012: ", f12); println("  NACA 65(2)-415: ", f65)
println("  with close = :intersect: ", [d for d in -30:30 if d != 0 && (xrev(deflect_flap(n12, 0.75, Float64(d); close = :intersect).x, 0.75) > 0 || xrev(deflect_flap(n65, 0.75, Float64(d); close = :intersect).x, 0.75) > 0)])
xf = (r = [parse.(Float64, split(l)[1:2]) for l in eachline(joinpath(BATT, "n652415_fm5_xf.dat")) if length(split(l)) >= 2 && all(t -> tryparse(Float64, t) !== nothing, split(l)[1:2])]; Airfoil("xf", [p[1] for p in r], [p[2] for p in r]))
for m in (0.0, 0.15)
    @printf("inviscid C_L at 0 deg, Mach %.2f, 65(2)-415 flap -5 at 0.75: legacy %.4f  intersect %.4f  XFOIL's FLAP outline %.4f\n", m,
            solve_inviscid_case(deflect_flap(n65, 0.75, -5.0), 0.0; mach = m).cl, solve_inviscid_case(deflect_flap(n65, 0.75, -5.0; close = :intersect), 0.0; mach = m).cl,
            solve_inviscid_case(xf, 0.0; mach = m).cl)
end
# how often more than one crossing passes cut_whole's filter (i + t <= j + u)
secs = rev_sections(); push!(secs, ("n652415", n65), ("n66", load_airfoil(joinpath(BATT, "n66.dat"))), ("n0012file", n12))
multi = 0; tot = 0; ex = String[]
for (lab, af) in secs, xh in (0.3, 0.5, 0.6, 0.75, 0.9, 0.95), d in (-45.0, -30.0, -10.0, -3.0, -1.0, 1.0, 3.0, 10.0, 30.0, 45.0), arc in (:xfoil, :inscribed)
    hx, hy = flap_hinge(af, xh; arc = arc); ile = argmin(af.x)
    xs = d < 0 ? af.x[ile:-1:1] : af.x[ile:end]; ys = d < 0 ? af.y[ile:-1:1] : af.y[ile:end]; m = length(xs)
    c = cos(deg2rad(d)); s = sin(deg2rad(d)); rot(px, py) = (hx + (px - hx) * c + (py - hy) * s, hy - (px - hx) * s + (py - hy) * c)
    F = [(xs[i], ys[i]) for i in 1:m]; R = [rot(q...) for q in F]; rs = Float64[]
    for i in 1:m-1, j in 1:m-1
        ok, p, t, u = JXfoil._seg_intersect(F[i], F[i+1], R[j], R[j+1]); (ok && i + t <= j + u) && push!(rs, hypot(p[1] - hx, p[2] - hy))
    end
    global tot += 1
    if length(rs) > 1
        global multi += 1; sort!(rs); length(ex) < 6 && push!(ex, @sprintf("%s xh=%.2f d=%+.0f %s: %d crossings, r = %s", lab, xh, d, arc, length(rs), join([@sprintf("%.4f", v) for v in rs[1:min(end, 4)]], ", ")))
    end
end
println("cases with more than one accepted crossing: $multi of $tot"); foreach(println, ex)
