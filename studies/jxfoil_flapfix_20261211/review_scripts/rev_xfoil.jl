# Reviewer (11 Dec 2026): close = :intersect against native XFOIL 6.97 GDES FLAP on sections the author did not use: XFOIL's printed
# fixed break on the closing side (5 decimals) against the nearest closing-side node of JXfoil's outline (legacy and intersect).
#   julia --project=<pkg_new> rev_xfoil.jl
using JXfoil, Printf
const PRIV = normpath(joinpath(@__DIR__, "..", ".."))
const XFEXE = joinpath(PRIV, "Xfoil_code_2026_10_18_BASELINE", "SCRATCH", "build", "bin", "xfoil.exe")
const XD = joinpath(@__DIR__, "xf"); mkpath(XD)
function write8(file, name, x, y)
    open(file, "w") do io
        println(io, name); for k in eachindex(x); @printf(io, "%12.8f %12.8f\n", x[k], y[k]); end
    end
end
secs = (("n6409", naca4_airfoil(6409)), ("n0006", naca4_airfoil(6)), ("n2415r", repanel_airfoil(naca4_airfoil(2415); npan = 120)))
pr(s) = (println(s); flush(stdout))
worst = Dict{Tuple{String,Symbol},Float64}()
for (lab, a) in secs
    write8(joinpath(XD, lab * ".dat"), lab, a.x, a.y)
    af = load_airfoil(joinpath(XD, lab * ".dat"))                  # the same 8-decimal coordinates in both codes
    for xh in (0.5, 0.9), d in (-45, -30, -10, -3, -1, 1, 3, 10, 30, 45)
        cmds = "LOAD $lab.dat\nGDES\nFLAP\n$xh\n999\n0.5\n$d\nX\n\n\nQUIT\n"
        log = read(pipeline(Cmd(`$XFEXE`; dir = XD, ignorestatus = true); stdin = IOBuffer(cmds), stderr = devnull), String)
        mt = match(r"Top breaks: x,y =\s*([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)", log)
        mb = match(r"Bot breaks: x,y =\s*([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)\s+([-\d.]+)", log)
        (mt === nothing || mb === nothing) && (pr("$lab $xh $d: XFOIL printed no breaks"); continue)
        cx, cy = parse.(Float64, d < 0 ? mt.captures[1:2] : mb.captures[1:2])
        sssfail = occursin("SSS: failed", log)
        line = @sprintf("%-6s xh=%.2f d=%+4d XFOIL fixed break (%.5f %.5f)%s |", lab, xh, d, cx, cy, sssfail ? " SSS FAILED" : "")
        for cl in (:legacy, :intersect)
            f = deflect_flap(af, xh, Float64(d); close = cl); ile = argmin(f.x); idx = d < 0 ? (ile:-1:1) : (ile:length(f.x))
            dc = minimum(hypot(f.x[i] - cx, f.y[i] - cy) for i in idx)
            sssfail || (worst[(lab, cl)] = max(get(worst, (lab, cl), 0.0), dc))
            line *= @sprintf(" %s %.1e", cl, dc)
        end
        pr(line)
    end
end
pr("largest corner distance per section (cases where SSS converged):")
for k in sort(collect(keys(worst))); pr(@sprintf("  %-6s %-9s %.1e", k[1], k[2], worst[k])); end
