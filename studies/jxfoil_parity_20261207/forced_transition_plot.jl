# Picture of the forced-transition parity (7 Dec 2026): JXfoil (lines; xtr_top, xtr_bot) against the XFOIL executable (dots; XTR).
# (a), (b) NACA 66(mod)-312, Re 3e6, Ncrit 9: lift and drag with free transition, strips at 0.30 c and strips at 0.05 c.
# (c) NACA 0012, Re 6e6, strips at 0.005 c: the strip close to the stagnation point, where the two codes differ on purpose.
# Data: polar_jx.txt (polar_data.jl) and polar_xf.txt (cav_newton_20261122/xfoil_forced.sh).
#   julia --startup-file=no --project=<repo>/third_party/JXfoil forced_transition_plot.jl
using CairoMakie
ink = "#0b0b0b"; surface = "#fcfcfb"; gridc = "#e4e3df"; cols = Dict("n66_free" => "#2a78d6", "n66_30" => "#eb6834", "n66_05" => "#1baf7b"); c_ref = "#52514e"
names = ["n66_free" => "free transition", "n66_30" => "strips at 0.30 c", "n66_05" => "strips at 0.05 c"]
jx = Dict{String,Vector{NTuple{3,Float64}}}(); xf = Dict{String,Vector{NTuple{3,Float64}}}()
for l in eachline(joinpath(@__DIR__, "polar_jx.txt"))
    w = split(l); w[end] == "true" || continue
    push!(get!(jx, w[1], NTuple{3,Float64}[]), (parse(Float64, w[2]), parse(Float64, w[3]), parse(Float64, w[4])))
end
for l in eachline(joinpath(@__DIR__, "polar_xf.txt"))
    m = match(r"^(\S+)\s+a = (\S+) CL = (\S+) .* CD = (\S+) ", l); m === nothing && continue
    push!(get!(xf, m[1], NTuple{3,Float64}[]), (parse(Float64, m[2]), m[3] == "NaN" ? NaN : parse(Float64, m[3]), m[4] == "NaN" ? NaN : parse(Float64, m[4])))
end
fig = Figure(size=(1500, 560), backgroundcolor=surface, fontsize=17)
axk = (; backgroundcolor=surface, xgridcolor=gridc, ygridcolor=gridc, xlabelcolor=ink, ylabelcolor=ink, xticklabelcolor=ink,
       yticklabelcolor=ink, titlecolor=ink, titlealign=:left)
a1 = Axis(fig[1, 1]; xlabel="incidence (deg)", ylabel="lift coefficient", title="(a) lift, NACA 66(mod)-312, Re 3e6", xticks=-2:2:8, axk...)
a2 = Axis(fig[1, 2]; xlabel="incidence (deg)", ylabel="drag coefficient", title="(b) drag, same section", xticks=-2:2:8, axk...)
for (k, nm) in names
    for (ax, j) in ((a1, 2), (a2, 3))
        lines!(ax, first.(jx[k]), getindex.(jx[k], j); color=cols[k], linewidth=2, label=nm)
        ok = [i for i in eachindex(xf[k]) if isfinite(xf[k][i][j])]
        scatter!(ax, first.(xf[k])[ok], getindex.(xf[k], j)[ok]; color=cols[k], markersize=11, strokecolor=surface, strokewidth=2)
    end
end
xlims!(a1, -2.5, 8.5); xlims!(a2, -2.5, 8.5)
a3 = Axis(fig[1, 3]; xlabel="incidence (deg)", ylabel="drag coefficient", title="(c) NACA 0012, Re 6e6, strips at 0.005 c", axk...)
k = "n12_005"
lines!(a3, first.(jx[k]), getindex.(jx[k], 3); color="#2a78d6", linewidth=2)
ok = [i for i in eachindex(xf[k]) if isfinite(xf[k][i][3])]
scatter!(a3, first.(xf[k])[ok], getindex.(xf[k], 3)[ok]; color=c_ref, markersize=11, strokecolor=surface, strokewidth=2)
for p in xf[k]
    isfinite(p[3]) && continue
    scatter!(a3, [p[1]], [0.0063]; color=c_ref, marker=:xcross, markersize=15)
    text!(a3, p[1], 0.0063; text="XFOIL: no number", color=ink, align=(:left, :center), offset=(14, 0), fontsize=15)
end
text!(a3, 2.1, 0.00892; text="both strips active", color=ink, align=(:left, :bottom), fontsize=15)
text!(a3, 4.45, 0.00762; text="from 4.75 deg the stagnation point
is past the lower strip: lower surface
laminar in both codes", color=ink, align=(:right, :center), fontsize=15)
text!(a3, 3.9, 0.00672; text="XFOIL drops the lower
strip half a degree early", color=ink, align=(:right, :center), offset=(-6, 0), fontsize=15)
xlims!(a3, 1.8, 6.2); ylims!(a3, 0.0060, 0.0093)
Legend(fig[2, 1:2], a1; orientation=:horizontal, framevisible=false, labelcolor=ink, tellwidth=false)
Label(fig[2, 3], "blue line: JXfoil; grey dots: XFOIL"; color=ink, fontsize=15, tellwidth=false)
Label(fig[0, 1:3], "Forced transition in JXfoil (lines) against the XFOIL executable (dots)"; color=ink, fontsize=19, halign=:left)
out = joinpath(@__DIR__, "forced_transition_parity_20261207"); save(out * ".png", fig; px_per_unit=2); println("wrote ", out, ".png")
