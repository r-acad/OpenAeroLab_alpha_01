# Picture of stage 5c (point commands): (a) the nose of a 41-point NACA 4412 file before and after corner refinement (CADD 5),
# JXfoil's points and XFOIL's saved points; (b) the turning angle of the outline at each point, before and after.
#   julia --startup-file=no --project=<repo>/third_party/JXfoil point_plot.jl
using CairoMakie, Printf
ink = "#0b0b0b"; surface = "#fcfcfb"; gridc = "#e4e3df"; c1 = "#2a78d6"; c2 = "#e34948"; c3 = "#8a8985"
here = @__DIR__
rd(p) = (v = [parse.(Float64, split(l)) for l in readlines(p)[2:end] if length(split(l)) == 2]; (first.(v), last.(v)))
x0, y0 = rd(joinpath(here, "sections", "n4412c.dat")); xj, yj = rd(joinpath(here, "point", "j_cadd_4412_5u.dat")); xx, yx = rd(joinpath(here, "point", "x_cadd_4412_5u.dat"))
function angles(x, y)
    a = zeros(length(x))
    for i in 2:length(x)-1
        d1 = (x[i] - x[i-1], y[i] - y[i-1]); d2 = (x[i+1] - x[i], y[i+1] - y[i])
        a[i] = abs(atand(d1[1] * d2[2] - d1[2] * d2[1], d1[1] * d2[1] + d1[2] * d2[2]))
    end
    a
end
arc(x, y) = (s = vcat(0.0, cumsum(hypot.(diff(x), diff(y)))); s ./ s[end])
isnew = [!any(k -> abs(xj[i] - x0[k]) < 1e-9 && abs(yj[i] - y0[k]) < 1e-9, eachindex(x0)) for i in eachindex(xj)]
fig = Figure(size=(1100, 800), backgroundcolor=surface, fontsize=16)
kw = (backgroundcolor=surface, xgridcolor=gridc, ygridcolor=gridc, xlabelcolor=ink, ylabelcolor=ink, xticklabelcolor=ink, yticklabelcolor=ink, titlecolor=ink, titlealign=:left)
ax = Axis(fig[1, 1]; xlabel="x / c", ylabel="y / c", aspect=DataAspect(), kw..., title="(a) Nose of a 41-point NACA 4412 file: points added where the outline turns by more than 5 degrees")
lines!(ax, x0, y0; color=c3, linewidth=1.5, linestyle=:dash)
scatter!(ax, x0, y0; color=c3, markersize=11, strokecolor=surface, strokewidth=1, label="points of the file (41)")
lines!(ax, xj, yj; color=c1, linewidth=2)
scatter!(ax, xj[isnew], yj[isnew]; color=c1, markersize=11, strokecolor=surface, strokewidth=1, label=@sprintf("points added by JXfoil (%d)", count(isnew)))
scatter!(ax, xx, yx; color=:transparent, marker=:circle, markersize=17, strokecolor=c2, strokewidth=1.5, label=@sprintf("XFOIL after CADD (%d points)", length(xx)))
xlims!(ax, -0.012, 0.30); ylims!(ax, -0.045, 0.105)
axislegend(ax; position=(0.97, 0.52), framevisible=false, labelcolor=ink)
text!(ax, 0.293, -0.006; text=@sprintf("all 63 points within %.0e chord of XFOIL", maximum(hypot.(xj .- xx, yj .- yx))), color=ink, fontsize=14, align=(:right, :center))
ax2 = Axis(fig[2, 1]; xlabel="position along the outline (0: upper trailing edge, 1: lower trailing edge)", ylabel="turning angle at the point, degrees", kw...,
           title="(b) Turning angle of the outline at each point around the nose, before and after")
a0 = angles(x0, y0); aj = angles(xj, yj)
stem!(ax2, arc(x0, y0), a0; color=c3, stemcolor=c3, trunkcolor=gridc, markersize=11, label=@sprintf("file: largest %.1f deg", maximum(a0)))
stem!(ax2, arc(xj, yj), aj; color=c1, stemcolor=c1, trunkcolor=gridc, markersize=8, label=@sprintf("after refinement: largest %.1f deg", maximum(aj)))
hlines!(ax2, [5.0]; color=ink, linestyle=:dash, linewidth=1); text!(ax2, 0.403, 5.0; text="threshold, 5 deg", color=ink, fontsize=13, align=(:left, :bottom), offset=(0, 2))
xlims!(ax2, 0.40, 0.60); axislegend(ax2; position=:rt, framevisible=false, labelcolor=ink)
rowsize!(fig.layout, 1, Relative(0.5))
out = joinpath(here, "point_commands_parity_20261207.png"); save(out, fig; px_per_unit=2); println("wrote ", out, "; added ", count(isnew), "; angles ", maximum(a0), " -> ", maximum(aj))
