# Picture of stage 7 (mixed-inverse design, XFOIL's QDES), case bump_4412_up of cases_qdes.txt: NACA 4412 at 2 degrees, the
# upper surface between nodes 20 and 50 redesigned for a speed 3 % higher (a smooth rise, zero at the two ends).
# (a) the surface speed on the upper surface: start, prescribed, and delivered by the designed section (JXfoil line, XFOIL circles);
# (b) how far the outline moved, normal to itself: JXfoil line, XFOIL circles.
# Data: qdes/q_bump_4412_up.txt, qdes/j_bump_4412_up.dum, qdes/x_bump_4412_up.dum (battery_qdes.jl, battery_qdes_xf.sh), battery_qdes_jx.txt.
#   julia --startup-file=no --project=<repo>/third_party/JXfoil qdes_plot.jl
using JXfoil, CairoMakie, Printf
ink = "#0b0b0b"; surface = "#fcfcfb"; gridc = "#e4e3df"; c1 = "#2a78d6"; c2 = "#e34948"; c3 = "#8a8985"
here = @__DIR__; tag = "bump_4412_up"; i1 = 20; i2 = 50
function readdum(p)
    L = readlines(p); v = [parse.(Float64, split(l)) for l in L[2:end]]
    (; x = [r[2] for r in v], y = [r[3] for r in v], gam = [r[4] for r in v])
end
m = mixed_inverse(naca4_airfoil(4412); alpha = 2.0); x0 = copy(m.x); y0 = copy(m.y); q0 = mixed_speed(m).q; n = length(x0)
qa = parse.(Float64, readlines(joinpath(here, "qdes", "q_$tag.txt")))
j = readdum(joinpath(here, "qdes", "j_$tag.dum")); x = readdum(joinpath(here, "qdes", "x_$tag.dum"))
length(qa) == n == length(j.x) == length(x.x) || error("node counts")
# outward normal of the starting outline at each node (central differences along the node index)
tx = [x0[min(i + 1, n)] - x0[max(i - 1, 1)] for i in 1:n]; ty = [y0[min(i + 1, n)] - y0[max(i - 1, 1)] for i in 1:n]
nx = ty ./ hypot.(tx, ty); ny = -tx ./ hypot.(tx, ty)
dj = (j.x .- x0) .* nx .+ (j.y .- y0) .* ny; dx = (x.x .- x0) .* nx .+ (x.y .- y0) .* ny
gap = maximum(hypot.(j.x .- x.x, j.y .- x.y)); move = maximum(hypot.(j.x .- x0, j.y .- y0))
txt = read(joinpath(here, "battery_qdes_jx.txt"), String)
ms = match(r"(\d+) cases, (\d+) failures", txt); std = match(r"standard cases: largest node difference ([0-9.e+-]+)", txt)
up = 3:72                                                        # the upper surface without the trailing-edge nodes and the nose
fig = Figure(size=(1100, 860), backgroundcolor=surface, fontsize=16)
kw = (backgroundcolor=surface, xgridcolor=gridc, ygridcolor=gridc, xlabelcolor=ink, ylabelcolor=ink, xticklabelcolor=ink, yticklabelcolor=ink, titlecolor=ink, titlealign=:left)
ax = Axis(fig[1, 1]; xlabel="x / c", ylabel="surface speed / free-stream speed", kw..., title="(a) Redesign of a part of the upper surface: speed prescribed and speed delivered (NACA 4412 start, 2 degrees)")
vspan!(ax, x0[i2], x0[i1]; color=(c3, 0.10))
lines!(ax, x0[up], q0[up]; color=c3, linewidth=2, linestyle=:dash, label="starting section")
lines!(ax, x0[up], qa[up]; color=c2, linewidth=2, label="prescribed: +3 % on the shaded part")
lines!(ax, j.x[up], j.gam[up]; color=c1, linewidth=2, label="JXfoil, designed section")
scatter!(ax, x.x[up[1:2:end]], x.gam[up[1:2:end]]; color=:transparent, marker=:circle, markersize=11, strokecolor=ink, strokewidth=1.3, label="XFOIL, designed section (every second node)")
xlims!(ax, -0.02, 1.02); ylims!(ax, 0.95, 1.5)
text!(ax, 0.5 * (x0[i1] + x0[i2]), 0.985; text="part of the outline free to move", color=ink, fontsize=14, align=(:center, :center))
axislegend(ax; position=:rt, framevisible=false, labelcolor=ink)
ax2 = Axis(fig[2, 1]; xlabel="x / c", ylabel="movement, thousandths of chord", kw..., title="(b) Outward movement of the outline, normal to itself")
vspan!(ax2, x0[i2], x0[i1]; color=(c3, 0.10))
lines!(ax2, x0[up], 1000 .* dj[up]; color=c1, linewidth=2, label="JXfoil")
scatter!(ax2, x0[up[1:2:end]], 1000 .* dx[up[1:2:end]]; color=:transparent, marker=:circle, markersize=11, strokecolor=ink, strokewidth=1.3, label="XFOIL (every second node)")
xlims!(ax2, -0.02, 1.02)
axislegend(ax2; position=:rt, framevisible=false, labelcolor=ink)
text!(ax2, 0.0, 1000 * 0.82 * maximum(dj); text=@sprintf("this case: largest movement %.1f thousandths of chord,\nJXfoil and XFOIL nodes within %.4f thousandths", 1000 * move, 1000 * gap), color=ink, fontsize=14, align=(:left, :center))
text!(ax2, 0.0, 1000 * 0.45 * maximum(dj); text=@sprintf("all %s command sequences inside the bounds;\nordinary cases: nodes within %.3f thousandths", ms.captures[1], 1000 * parse(Float64, std.captures[1])), color=ink, fontsize=14, align=(:left, :center))
rowsize!(fig.layout, 1, Relative(0.56))
out = joinpath(here, "mixed_inverse_parity_20261208.png"); save(out, fig; px_per_unit=2)
println("wrote ", out, "; gap ", gap, " move ", move, " failures ", ms.captures[2], "; peak asked ", maximum(qa .- q0), " delivered ", maximum(j.gam[i1:i2] .- q0[i1:i2]))
