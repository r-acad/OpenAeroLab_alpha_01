# How much of the missing drag can the grains on the nose explain? Two estimates from a wind tunnel, beside every run of the water tunnel without vapour.
# From the repository's folder:  julia --startup-file=no Validation/hydrofoil_and_cavitation/naca66mod_9pc_wetted/setup/roughness.jl      writes results/roughness.csv
# Wind tunnel: NACA 66-209, 9 % thick, rough nose at Reynolds number 6 million, smooth nose at 3 million (case panel_method/naca66209_langley_panel). Values between two points: straight lines over the lift.
#   curve     = the wind tunnel's curve for the same kind of nose, as measured, at the lift of the water tunnel's run
#   grains    = that curve minus our panel method for a smooth wall that is turbulent from 1 % of the chord, both at Re 6 million: the drag that the grains themselves add. Nothing is scaled. Rough nose only.
#   curve_1_9, curve_1_6, curve_1_5 = the curve times (its Re / Re of the run)^(1/9, 1/6, 1/5), the range of the usual rules for turbulent friction. Whether the drag of grains follows them is not known.
#   gap       = drag in the water tunnel minus ours at the same angle (rough nose, test of 1987); share = grains/gap; share_1_9 ... = (curve_1_9 - ours)/gap ...
#   above_1_6 = water tunnel against curve_1_6 in per cent. end_of_curve = yes: the lift lies beyond the curve's last point (rough 0.749, smooth 0.728); that last point is used.
using Printf
const HERE = normpath(joinpath(@__DIR__, "..")); const WIND = normpath(joinpath(HERE, "..", "..", "panel_method", "naca66209_langley_panel"))
function rows(file); L = [strip.(split(l, ',')) for l in eachline(file) if !startswith(l, '#') && !isempty(strip(l))]; [Dict(String(h) => String(v) for (h, v) in zip(L[1], r)) for r in L[2:end]]; end
num(r, k) = parse(Float64, r[k])
function line(P, x); k = clamp(searchsortedlast(first.(P), x), 1, length(P) - 1); (a, b) = (P[k], P[k+1]); a[2] + (b[2] - a[2])*(x - a[1])/(b[1] - a[1]); end
wind(surface, re) = sort([(num(r, "cl"), num(r, "cd")) for r in rows(joinpath(WIND, "reference", "drag.csv")) if r["surface"] == surface && num(r, "re") == re])
const CURVE = Dict("rough" => (wind("rough", 6e6), 6.0), "smooth" => (wind("smooth", 3e6), 3.0))
wall = sort([(num(r, "cl"), num(r, "cd")) for r in rows(joinpath(WIND, "results", "polars.csv")) if r["polar"] == "re6m_rough" && r["equations"] == "rfoil" && r["settled"] == "yes" && num(r, "alpha") <= 6])
ours = Dict(num(r, "angle") => num(r, "cd") for r in rows(joinpath(HERE, "results", "less_compressible.csv")))      # 2 and 6 degrees
ours[4.0] = num(first(rows(joinpath(HERE, "results", "loads.csv"))), "cd")                                          # 4 degrees: the run judged on the page
open(joinpath(HERE, "results", "roughness.csv"), "w") do io
    println(io, "# The grains' drag in a wind tunnel beside the drag missing in the water tunnel; written by setup/roughness.jl, which explains the columns. Empty: no run of ours at that angle, or nothing to compare with")
    println(io, "test,run,nose,angle,re,cl,cd_tunnel,cd_ours,gap,grains,share,curve,curve_1_9,curve_1_6,curve_1_5,share_1_9,share_1_6,share_1_5,above_1_6,end_of_curve")
    for r in rows(joinpath(HERE, "reference", "loads_other_angles.csv"))
        haskey(CURVE, r["nose"]) && r["run"] != "135" && num(r, "re") > 1.2 || continue      # run 135: drag not corrected; about 1 million: drag uncertain by 0.005
        (P, re0) = CURVE[r["nose"]]; num(r, "cl") >= P[1][1] || continue
        cl, cd, re = min(num(r, "cl"), P[end][1]), num(r, "cd"), num(r, "re"); w = line(P, cl); c = [w*(re0/re)^p for p in (1/9, 1/6, 1/5)]; g = r["nose"] == "rough" ? w - line(wall, cl) : NaN
        o = r["test"] == "1987" && r["nose"] == "rough" ? get(ours, num(r, "angle"), NaN) : NaN; d = cd - o; f(x) = isnan(x) ? "" : @sprintf("%.5f", x); s(x) = isnan(x) ? "" : @sprintf("%.2f", x)
        println(io, join([r["test"], r["run"], r["nose"], r["angle"], r["re"], r["cl"], r["cd"], f(o), f(d), f(g), s(g/d), f(w), f.(c)..., s.((c .- o)./d)..., @sprintf("%+.0f", 100*(cd/c[2] - 1)), num(r, "cl") > P[end][1] ? "yes" : ""], ","))
    end
end
print(read(joinpath(HERE, "results", "roughness.csv"), String))
