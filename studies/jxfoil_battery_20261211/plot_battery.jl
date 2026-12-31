# W1.10 battery: the two pictures of READING.md, from the raw outputs in out/.
#   jxfoil_battery_naca0012.png  NACA 0012, Ladson Re 6e6 tripped at 0.05 c (three grits): lift curve and drag polar, JXfoil and XFOIL
#   jxfoil_battery_flap.png      NACA 65(2)-415 with a 0.25 c plain flap, TN 2149 Re 2.2e6: rough and smooth lift curves at flap 0 and
#                                5 deg, and the flap increment at alpha 0 along the B5 chain (both codes; data increments as lines)
#   julia --startup-file=no --project=<public>/third_party/JXfoil plot_battery.jl [out dir]
using CairoMakie, Printf
include(joinpath(@__DIR__, "cases.jl"))
OUT = length(ARGS) >= 1 ? ARGS[1] : joinpath(HERE, "out")
ink = "#191919"; ink2 = "#666666"; surface = "#ffffff"; gridc = "#e6e6e6"; cj = "#257de0"; cx = "#f47230"   # JXfoil slot 1, XFOIL slot 2
function pts(code, id)                                      # converged points sorted by alpha: (alpha, cl, cd)
    f = joinpath(OUT, code, id * ".txt"); r = NTuple{3,Float64}[]
    isfile(f) || return r
    for l in eachline(f)
        startswith(l, "a ") || continue
        (occursin("NOT CONVERGED", l) || occursin("MISSING", l) || occursin("NaN", l)) && continue
        w = split(l); push!(r, (parse(Float64, w[2]), parse(Float64, w[4]), parse(Float64, w[8])))
    end
    sort!(r)
end
axk = (; backgroundcolor = surface, xgridcolor = gridc, ygridcolor = gridc, xlabelcolor = ink, ylabelcolor = ink, xticklabelcolor = ink,
       yticklabelcolor = ink, titlecolor = ink, titlealign = :left, leftspinecolor = ink2, bottomspinecolor = ink2, topspinevisible = false, rightspinevisible = false)

# ---- figure 1: NACA 0012 ---------------------------------------------------------------------------------------------------------
T = ladson_tmr()
fig = Figure(size = (1400, 600), backgroundcolor = surface, fontsize = 17)
a1 = Axis(fig[1, 1]; xlabel = "incidence (deg)", ylabel = "lift coefficient", title = "(a) NACA 0012 lift, Re 6e6, Mach 0.15, tripped at 0.05 c", axk...)
a2 = Axis(fig[1, 2]; xlabel = "lift coefficient", ylabel = "drag coefficient", title = "(b) drag polar, same conditions", axk...)
mk = Dict("80" => :circle, "120" => :rect, "180" => :diamond)
for g in ("80", "120", "180")
    r = T[g]
    scatter!(a1, first.(r), getindex.(r, 2); marker = mk[g], color = :transparent, strokecolor = ink, strokewidth = 1.5, markersize = 11, label = "Ladson, No. $g grit")
    scatter!(a2, getindex.(r, 2), getindex.(r, 3); marker = mk[g], color = :transparent, strokecolor = ink, strokewidth = 1.5, markersize = 11, label = "Ladson, No. $g grit")
end
for (code, col, nm, ls) in (("jx", cj, "JXfoil", :solid), ("xf", cx, "XFOIL 6.97", :dash))
    r = pts(code, "L6t")
    lines!(a1, first.(r), getindex.(r, 2); color = col, linewidth = 2, linestyle = ls, label = nm)
    lines!(a2, getindex.(r, 2), getindex.(r, 3); color = col, linewidth = 2, linestyle = ls, label = nm)
end
ylims!(a2, 0.006, 0.026)
axislegend(a1; position = :rb, framevisible = false, labelcolor = ink)
save(joinpath(@__DIR__, "jxfoil_battery_naca0012.png"), fig; px_per_unit = 1.5)

# ---- figure 2: the flap ----------------------------------------------------------------------------------------------------------
TN = tn2149()
fig = Figure(size = (1700, 600), backgroundcolor = surface, fontsize = 17)
b = [Axis(fig[1, k]; xlabel = "incidence (deg)", ylabel = "lift coefficient", title = t, axk...) for (k, t) in
     enumerate(("(a) NACA 65(2)-415, rough (strips at 0.05 c)", "(b) the same, smooth (free transition, Ncrit 9)"))]
for (k, s) in enumerate(("rough", "smooth"))
    ax = b[k]; tag = s[1:1]
    for (fl, ls, mkr) in (("0", :solid, :circle), ("5", :dash, :utriangle))
        d = TN[("LIFT", s * fl)]
        scatter!(ax, first.(d), getindex.(d, 2); marker = mkr, color = :transparent, strokecolor = ink, strokewidth = 1.5, markersize = 12, label = "TN 2149, flap $fl deg")
        rj = pts("jx", "T$(fl)$(tag)"); rx = pts("xf", fl == "0" ? "T0$(tag)" : "T5$(tag)_xg")
        # XFOIL wide and pale underneath, JXfoil thin on top: where the two codes coincide both stay visible
        lines!(ax, first.(rx), getindex.(rx, 2); color = (cx, 0.55), linewidth = 5, linestyle = ls, label = "XFOIL, flap $fl deg")
        lines!(ax, first.(rj), getindex.(rj, 2); color = cj, linewidth = 1.8, linestyle = ls, label = "JXfoil, flap $fl deg")
    end
    xlims!(ax, -12.5, 20.5)
end
axislegend(b[1]; position = :rb, framevisible = false, labelcolor = ink, labelsize = 14)
# (c) the increment chain
c = Axis(fig[1, 3]; ylabel = "flap increment at alpha 0, flap 5 deg", title = "(c) the B5 chain: one factor at a time", axk...,
         xticks = (1:7, ["c0\nn66 Re3e6\nXTR 0.01", "c1\nn66\nXTR 0.05", "c2\nn66\nfree", "c3\n65-415\nXTR 0.01", "c4\n65-415\nXTR 0.05", "c5\n65-415\nXTR 0.08", "c6\n65-415\nfree"]),
         xticklabelsize = 12)
function incr(code, i0, i5)
    p0 = filter(r -> r[1] == 0.0, pts(code, i0)); p5 = filter(r -> r[1] == 0.0, pts(code, i5))
    isempty(p0) || isempty(p5) ? NaN : p5[1][2] - p0[1][2]
end
pairs = [(("c0_N0", "c0_N5"), ("c0_N0", "c0_N5")), (("c1_N0", "c1_N5"), ("c1_N0", "c1_N5")), (("c2_N0", "c2_N5"), ("c2_N0", "c2_N5")),
         (("c3_T0", "c3_T5"), ("c3_T0", "c3_T5")), (("T0r", "T5r"), ("T0r", "c4_T5")), (("c5_T0", "c5_T5"), ("c5_T0", "c5_T5")), (("T0s", "T5s"), ("T0s", "c6_T5"))]
ij = [incr("jx", p[1]...) for p in pairs]; ix = [incr("xf", p[2]...) for p in pairs]
function dat0(s)
    r = TN[("LIFT", s)]; k = findfirst(x -> x[1] >= 0, r); r[k][1] == 0 ? r[k][2] : r[k-1][2] + (0 - r[k-1][1]) * (r[k][2] - r[k-1][2]) / (r[k][1] - r[k-1][1])
end
dr = dat0("rough5") - dat0("rough0"); ds = dat0("smooth5") - dat0("smooth0")
band!(c, [3.6, 6.4], [dr - 0.04, dr - 0.04], [dr + 0.04, dr + 0.04]; color = (ink2, 0.12))   # the tripped 65(2)-415 links c3-c5
hlines!(c, [dr]; color = ink2, linewidth = 1.5, linestyle = :dot)
text!(c, 3.65, dr - 0.062; text = @sprintf("TN 2149 rough %.3f (band: B4-F)", dr), color = ink, fontsize = 13)
hlines!(c, [ds]; color = ink2, linewidth = 1.5, linestyle = :dashdot)
text!(c, 3.65, ds + 0.006; text = @sprintf("TN 2149 smooth %.3f", ds), color = ink, fontsize = 13)
scatter!(c, (1:7) .- 0.12, ij; color = cj, markersize = 13, strokecolor = surface, strokewidth = 2, label = "JXfoil")
scatter!(c, (1:7) .+ 0.12, ix; marker = :diamond, color = cx, markersize = 13, strokecolor = surface, strokewidth = 2, label = "XFOIL")
axislegend(c; position = :lt, framevisible = false, labelcolor = ink)
ylims!(c, 0.0, 0.42)
save(joinpath(@__DIR__, "jxfoil_battery_flap.png"), fig; px_per_unit = 1.5)
println("pictures written")
