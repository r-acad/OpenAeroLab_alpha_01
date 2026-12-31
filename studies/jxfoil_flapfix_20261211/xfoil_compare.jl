# D-1 fix study (11 Dec 2026): JXfoil's deflect_flap (arc = :xfoil, yhinge 0.5) with the default closing side (close = :legacy) and
# with close = :intersect, against native XFOIL 6.97's GDES FLAP on the same coordinate files (the battery's route: the private
# headless build, commands on stdin, LOAD by relative path; the saved outlines read by the battery's reader).
#   julia --startup-file=no --threads=1 --project=<worktree JXfoil> xfoil_compare.jl [--skip-xfoil]
# Sections: the battery's n0012.dat (XFOIL's NACA 0012, 280 nodes), n652415.dat, n66.dat, and naca4_airfoil(12), (4412) written with
# 8 decimals (n0012jx.dat, n4412.dat). Hinges x/c 0.70, 0.75, 0.80; deflections +-3, 5, 10, 15, 20, 30 deg.
# Per case: XFOIL's printed hinge and closing-side fixed break (its corner, 5 decimals); for each JXfoil construction the distance
# from that corner to the nearest closing-side node, the outline distances to XFOIL's outline (closing side near the hinge, and
# whole), the fold tests, and the inviscid C_L at 0 deg (JXfoil's solver, repanelled) on JXfoil's and on XFOIL's outline.
# Writes out/xfoil_compare.txt (one line per case) and out/xfoil_summary.txt.
using JXfoil, Printf, Dates
include(joinpath(@__DIR__, "common.jl"))
const XFEXE = joinpath(PRIV_FF, "Xfoil_code_2026_10_18_BASELINE", "SCRATCH", "build", "bin", "xfoil.exe")
const XD = joinpath(HERE_FF, "xf"); mkpath(XD)
madrid() = Dates.format(now() - Second(3428), "HH:MM:SS")
skipxf = "--skip-xfoil" in ARGS
files = ["n0012", "n652415", "n66", "n0012jx", "n4412"]
for s in ("n0012", "n652415", "n66"); cp(joinpath(BATT_SEC, s * ".dat"), joinpath(XD, s * ".dat"); force = true); end
a = naca4_airfoil(12); write_dat(joinpath(XD, "n0012jx.dat"), "NACA 0012 (JXfoil naca4_airfoil, 161 nodes)", a.x, a.y)
a = naca4_airfoil(4412); write_dat(joinpath(XD, "n4412.dat"), "NACA 4412 (JXfoil naca4_airfoil, 161 nodes)", a.x, a.y)
hinges = (0.70, 0.75, 0.80); defls = (-30, -20, -15, -10, -5, -3, 3, 5, 10, 15, 20, 30)
tag(s, xh, d) = @sprintf("%s_h%02d_%s%02d", s, round(Int, 100xh), d < 0 ? "m" : "p", abs(d))
function xfoil(cmds, log)
    open(log, "w") do io
        run(pipeline(Cmd(`$XFEXE`; dir = XD, ignorestatus = true); stdin = IOBuffer(cmds), stdout = io, stderr = io))
    end
end
if !skipxf
    println("XFOIL runs start ", madrid(), " Madrid")
    for s in files, xh in hinges, d in defls
        t = tag(s, xh, d); rm(joinpath(XD, t * ".dat"); force = true)
        xfoil("LOAD $s.dat\nGDES\nFLAP\n$xh\n999\n0.5\n$d\nX\n\nSAVE $t.dat\n\nQUIT\n", joinpath(XD, t * ".log"))
    end
    println("XFOIL runs end ", madrid(), " Madrid")
end
num(s) = parse(Float64, s)
lines = String[]; summary = Dict{Tuple{Symbol,String},Vector{NTuple{6,Float64}}}()
push!(lines, "case | XF hinge | XF corner | close | n | corner dist | closing JX->XF / XF->JX | whole JX->XF / XF->JX | fold (rev, selfx, dup) | min x step | C_L JX | C_L XF | dC_L | XF outline fold")
for s in files, xh in hinges, d in defls
    t = tag(s, xh, d); log = read(joinpath(XD, t * ".log"), String)
    mh = match(r"Flap hinge: x,y =\s*([-\d.]+)\s+([-\d.]+)", log)
    mt = match(r"Top breaks: x,y =\s*([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)", log)
    mb = match(r"Bot breaks: x,y =\s*([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)", log)
    (mh === nothing || mt === nothing || mb === nothing || !isfile(joinpath(XD, t * ".dat"))) && (push!(lines, "$t | XFOIL gave no outline"); continue)
    hx, hy = num.(mh.captures); cx, cy = d < 0 ? num.(mt.captures[1:2]) : num.(mb.captures[1:2])
    xx, yx = readxy(joinpath(XD, t * ".dat")); fx = fold_report(Airfoil("xf", xx, yx), xh)
    af = load_airfoil(joinpath(XD, s * ".dat")); jh = flap_hinge(af, xh)
    clx = solve_inviscid_case(Airfoil("xf", xx, yx), 0.0).cl
    for cl in (:legacy, :intersect)
        f = deflect_flap(af, xh, Float64(d); close = cl); x = collect(f.x); y = collect(f.y); fr = fold_report(f, xh)
        ile = argmin(x); idx = d < 0 ? (ile:-1:1) : (ile:length(x))
        dc = minimum(hypot(x[i] - cx, y[i] - cy) for i in idx)
        # the closing surface near the hinge: on the closing side of the hinge, |x - xh| < 0.06
        selc = d < 0 ? ((px, py) -> py > jh[2] && abs(px - xh) < 0.06) : ((px, py) -> py < jh[2] && abs(px - xh) < 0.06)
        c1 = directed(x, y, xx, yx; sel = selc); c2 = directed(xx, yx, x, y; sel = selc)
        w1 = directed(x, y, xx, yx); w2 = directed(xx, yx, x, y)
        clj = solve_inviscid_case(f, 0.0).cl
        push!(lines, @sprintf("%s | (%.5f %.5f) d %.1e | (%.5f %.5f) | %s | %d | %.2e | %.2e / %.2e | %.2e / %.2e | %d %d %d | %+.2e | %.5f | %.5f | %+.5f | %s",
                              t, hx, hy, hypot(hx - jh[1], hy - jh[2]), cx, cy, cl, length(x), dc, c1[1], c2[1], w1[1], w2[1],
                              length(fr.rev), length(fr.selfx), length(fr.dup), fr.minstep, clj, clx, clj - clx, fx.ok ? "none" : "FOLD"))
        push!(get!(summary, (cl, s), NTuple{6,Float64}[]), (dc, max(c1[1], c2[1]), max(w1[1], w2[1]), abs(clj - clx), fr.ok ? 0.0 : 1.0, Float64(d)))
    end
end
open(joinpath(HERE_FF, "out", "xfoil_compare.txt"), "w") do io; foreach(l -> println(io, l), lines); end
open(joinpath(HERE_FF, "out", "xfoil_summary.txt"), "w") do io
    for o in (stdout, io)
        println(o, "per section and construction over its ", length(hinges) * length(defls), " cases: largest corner distance, closing-side outline distance, whole outline distance, |dC_L| (inviscid, 0 deg); folded outlines (deflections)")
        for cl in (:legacy, :intersect), s in files
            v = summary[(cl, s)]
            @printf(o, "  %-9s %-8s corner %.2e  closing %.2e  whole %.2e  |dC_L| max %.5f median %.5f  folds %d %s\n", cl, s,
                    maximum(first.(v)), maximum(getindex.(v, 2)), maximum(getindex.(v, 3)), maximum(getindex.(v, 4)),
                    sort(getindex.(v, 4))[(length(v) + 1) ÷ 2], count(q -> q[5] > 0, v),
                    isempty(filter(q -> q[5] > 0, v)) ? "" : "(" * join(sort(unique(Int.(getindex.(filter(q -> q[5] > 0, v), 6)))), " ") * ")")
        end
    end
end
println("written out/xfoil_compare.txt and out/xfoil_summary.txt ", madrid(), " Madrid")
