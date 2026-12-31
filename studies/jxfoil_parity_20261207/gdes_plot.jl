# Picture of stage 5 (geometry tools): (a) a chain of four GDES commands on the N66 section, JXfoil's outline and XFOIL's saved
# points; (b) what XFOIL's stopping tolerance leaves at the leading edge: the displacement of each point from the converged result,
# for JXfoil at XFOIL's tolerance and for XFOIL's own file.
#   julia --startup-file=no --project=<repo>/third_party/JXfoil gdes_plot.jl
using CairoMakie, Printf
ink = "#0b0b0b"; surface = "#fcfcfb"; gridc = "#e4e3df"; c1 = "#2a78d6"; c2 = "#e34948"; c3 = "#8a8985"
rd(p) = (v = [parse.(Float64, split(l)) for l in readlines(p)[2:end] if length(split(l)) == 2]; (first.(v), last.(v)))
here = @__DIR__
x0, y0 = rd(joinpath(here, "sections", "n66.dat"))
xj, yj = rd(joinpath(here, "gdes", "j_n66_chain.dat")); xx, yx = rd(joinpath(here, "gdes", "x_n66_chain.dat"))
fig = Figure(size=(1100, 820), backgroundcolor=surface, fontsize=16)
ax = Axis(fig[1, 1]; xlabel="x / c", ylabel="y / c", aspect=DataAspect(), backgroundcolor=surface, xgridcolor=gridc, ygridcolor=gridc,
          xlabelcolor=ink, ylabelcolor=ink, xticklabelcolor=ink, yticklabelcolor=ink, titlecolor=ink, titlealign=:left,
          title="(a) N66 section: thickness 14 %, camber 2.5 %, highpoints at 0.40 and 0.50, nose radius x 1.5, edge gap 0.006")
lines!(ax, x0, y0; color=c3, linewidth=1.5, linestyle=:dash, label="section as loaded")
lines!(ax, xj, yj; color=c1, linewidth=2.5, label="JXfoil")
scatter!(ax, xx[1:3:end], yx[1:3:end]; color=c2, markersize=7, strokecolor=surface, strokewidth=1, label="XFOIL (every third point)")
axislegend(ax; position=:rb, framevisible=false, labelcolor=ink, orientation=:horizontal)
text!(ax, 0.45, 0.022; text=@sprintf("largest distance between JXfoil (default tolerance) and XFOIL: %.1e chord", maximum(hypot.(xj .- xx, yj .- yx))), color=ink, fontsize=14, align=(:center, :center))
ylims!(ax, -0.075, 0.115)
# (b)
tag = "n66_tset"
xc, yc = rd(joinpath(here, "gdes", "j_$tag.dat")); xt, yt = rd(joinpath(here, "gdes_xfoil_tol", "j_$tag.dat")); xf, yf = rd(joinpath(here, "gdes", "x_$tag.dat"))
n = length(xc); ile = argmin(xc); r = (ile - 22):(ile + 22)
d(xa, ya) = [sign(ya[i] - yc[i] == 0 ? xa[i] - xc[i] : ya[i] - yc[i]) * hypot(xa[i] - xc[i], ya[i] - yc[i]) * 1e5 for i in r]
ax2 = Axis(fig[2, 1]; xlabel="point number from the leading edge (negative: upper surface)", ylabel="displacement, 1e-5 chord", backgroundcolor=surface,
           xgridcolor=gridc, ygridcolor=gridc, xlabelcolor=ink, ylabelcolor=ink, xticklabelcolor=ink, yticklabelcolor=ink, titlecolor=ink, titlealign=:left,
           title="(b) TSET 0.10 0.03 on the N66 section: each point's distance from the converged result, near the leading edge")
hlines!(ax2, [0.0]; color=ink, linewidth=1)
lines!(ax2, collect(r) .- ile, d(xt, yt); color=c1, linewidth=2.5, label="JXfoil with XFOIL's tolerance (tol = 1e-5)")
scatter!(ax2, collect(r) .- ile, d(xf, yf); color=c2, markersize=10, strokecolor=surface, strokewidth=1, label="XFOIL's saved section")
axislegend(ax2; position=:rt, framevisible=false, labelcolor=ink)
text!(ax2, 3.5, minimum(d(xf, yf)); text="zero line: JXfoil's default (tol = 1e-12).\nXFOIL stops its search for each point's opposite point early;\nthe points nearest the nose are left uneven", color=ink, fontsize=14, align=(:left, :bottom))
rowsize!(fig.layout, 1, Relative(0.42))
out = joinpath(here, "geometry_tools_parity_20261207"); save(out * ".png", fig; px_per_unit=2); println("wrote ", out, ".png")
@printf("panel b: largest |displacement| XFOIL %.2f, JXfoil at 1e-5 %.2f (1e-5 chord); largest gap between them %.2f\n", maximum(abs.(d(xf, yf))), maximum(abs.(d(xt, yt))), maximum(abs.(d(xf, yf) .- d(xt, yt))))
