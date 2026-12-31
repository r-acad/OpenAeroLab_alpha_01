# Picture of stage 5b (NACA 5-digit sections and repanelling): (a) JXfoil's NACA 23012 and XFOIL's saved points; (b) per case, the
# largest distance of JXfoil's points from XFOIL's, split along the outline and normal to it (battery_pane_jx.txt).
#   julia --startup-file=no --project=<repo>/third_party/JXfoil pane_plot.jl
using CairoMakie, Printf
ink = "#0b0b0b"; surface = "#fcfcfb"; gridc = "#e4e3df"; c1 = "#2a78d6"; c2 = "#e34948"; c3 = "#8a8985"
here = @__DIR__
rd(p) = (v = [parse.(Float64, split(l)) for l in readlines(p)[2:end] if length(split(l)) == 2]; (first.(v), last.(v)))
xj, yj = rd(joinpath(here, "pane", "j_n23012.dat")); xx, yx = rd(joinpath(here, "pane", "x_n23012.dat"))
tags = String[]; al = Float64[]; no = Float64[]
for l in eachline(joinpath(here, "battery_pane_jx.txt"))
    m = match(r"along the outline ([\d.e+-]+), normal to it ([\d.e+-]+) \| (\S+)", l); m === nothing && continue
    push!(tags, m[3]); push!(al, parse(Float64, m[1])); push!(no, parse(Float64, m[2]))
end
fig = Figure(size=(1100, 760), backgroundcolor=surface, fontsize=16)
kw = (backgroundcolor=surface, xgridcolor=gridc, ygridcolor=gridc, xlabelcolor=ink, ylabelcolor=ink, xticklabelcolor=ink, yticklabelcolor=ink, titlecolor=ink, titlealign=:left)
ax = Axis(fig[1, 1]; xlabel="x / c", ylabel="y / c", aspect=DataAspect(), kw..., title="(a) NACA 23012 by XFOIL's route (5-digit camber line, then its panelling): 160 points")
lines!(ax, xj, yj; color=c1, linewidth=2.5, label="JXfoil")
scatter!(ax, xx[1:2:end], yx[1:2:end]; color=c2, markersize=7, strokecolor=surface, strokewidth=1, label="XFOIL (every second point)")
axislegend(ax; position=:rb, framevisible=false, labelcolor=ink, orientation=:horizontal); ylims!(ax, -0.085, 0.09)
n = length(tags)
ax2 = Axis(fig[2, 1]; ylabel="largest distance to XFOIL's point, chord", yscale=log10, xticks=(1:n, tags), xticklabelrotation=pi / 3, kw...,
           title="(b) 21 cases: 5-digit sections, loaded sections repanelled (defaults and changed settings), and three 4-digit controls")
scatter!(ax2, 1:n, al; color=c1, markersize=12, strokecolor=surface, strokewidth=1, label="along the outline (where a point sits)")
scatter!(ax2, 1:n, no; color=c2, marker=:diamond, markersize=12, strokecolor=surface, strokewidth=1, label="normal to the outline (whether it lies on it)")
hlines!(ax2, [1.2e-7]; color=c3, linestyle=:dash, linewidth=1); text!(ax2, 0.6, 1.2e-7; text="single precision, 1.2e-7", color=ink, fontsize=13, align=(:left, :bottom), offset=(0, 2))
axislegend(ax2; position=:ct, framevisible=false, labelcolor=ink, orientation=:horizontal); ylims!(ax2, 5e-9, 2e-4)
rowsize!(fig.layout, 1, Relative(0.36))
out = joinpath(here, "naca5_repanel_parity_20261207.png"); save(out, fig; px_per_unit=2); println("wrote ", out, "; ", n, " cases")
