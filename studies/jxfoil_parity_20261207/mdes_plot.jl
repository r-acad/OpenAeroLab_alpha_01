# Picture of stage 6 (full-inverse design, XFOIL's MDES): (a) the surface speed of a NACA 4412 at 2 degrees, the speed asked
# for (upper surface raised by 5 % around mid-chord, a quarter of the way along the outline) and the speed that JXfoil's panel solution finds on the
# designed section; (b) the starting outline, the designed one and XFOIL's own designed outline for the same commands.
# Data: mdes/check_4412_bump.txt (mdes_check.jl), mdes/x_read_4412_bump.dat (battery_mdes_xf.sh), battery_mdes_jx.txt.
#   julia --startup-file=no --project=<repo>/third_party/JXfoil mdes_plot.jl
using CairoMakie, Printf
ink = "#0b0b0b"; surface = "#fcfcfb"; gridc = "#e4e3df"; c1 = "#2a78d6"; c2 = "#e34948"; c3 = "#8a8985"
here = @__DIR__
d = [parse.(Float64, split(l)) for l in readlines(joinpath(here, "mdes", "check_4412_bump.txt")) if !startswith(l, "#")]
col(k) = [r[k] for r in d]
q0 = col(2); x0 = col(3); y0 = col(4); qa = col(6); qp = col(9); xn = col(10); yn = col(11); n = length(q0)
rd(p) = (v = [parse.(Float64, split(l)) for l in readlines(p)[2:end] if length(split(l)) == 2]; (first.(v), last.(v)))
xx, yx = rd(joinpath(here, "mdes", "x_read_4412_bump.dat"))
length(xx) == n || error("XFOIL's outline has $(length(xx)) points")
gapx = maximum(hypot.(xn .- xx, yn .- yx))
worst = maximum(parse(Float64, m.captures[1]) for m in eachmatch(r"points within ([0-9.e+-]+)", read(joinpath(here, "battery_mdes_jx.txt"), String)))
ncase = count(l -> startswith(l, "ok") && occursin("points within", l), readlines(joinpath(here, "battery_mdes_jx.txt")))
k = 5:(n - 4)                                                    # the trailing-edge points are left out of the speed curves
fig = Figure(size=(1100, 860), backgroundcolor=surface, fontsize=16)
kw = (backgroundcolor=surface, xgridcolor=gridc, ygridcolor=gridc, xlabelcolor=ink, ylabelcolor=ink, xticklabelcolor=ink, yticklabelcolor=ink, titlecolor=ink, titlealign=:left)
ax = Axis(fig[1, 1]; xlabel="x / c", ylabel="surface speed / free-stream speed", kw..., title="(a) Inverse design: speed asked for, and speed of the designed section (NACA 4412 start, 2 degrees)")
lines!(ax, x0[k], abs.(q0[k]); color=c3, linewidth=2, linestyle=:dash, label="starting section")
lines!(ax, x0[k], abs.(qa[k]); color=c2, linewidth=2, label="asked: upper surface +5 % around mid-chord")
lines!(ax, xn[k], abs.(qp[k]); color=c1, linewidth=2, label="designed section, panel solution")
iu = argmax(abs.(qa)); text!(ax, 0.25, 1.455; text="upper surface", color=ink, fontsize=14, align=(:left, :center))
text!(ax, 0.25, 0.905; text="lower surface", color=ink, fontsize=14, align=(:left, :center))
xlims!(ax, -0.02, 1.02); ylims!(ax, 0.5, 1.5)
axislegend(ax; position=:rb, framevisible=false, labelcolor=ink)
ax2 = Axis(fig[2, 1]; xlabel="x / c", ylabel="y / c", aspect=DataAspect(), kw..., title="(b) Outline: start, JXfoil's design, and XFOIL's design from the same commands (MDES, READ, EXEC)")
lines!(ax2, x0, y0; color=c3, linewidth=2, linestyle=:dash, label="starting section")
lines!(ax2, xn, yn; color=c1, linewidth=2, label="JXfoil, designed section")
scatter!(ax2, xx[1:6:end], yx[1:6:end]; color=:transparent, marker=:circle, markersize=11, strokecolor=c2, strokewidth=1.5, label="XFOIL, designed section (every sixth point)")
xlims!(ax2, -0.02, 1.02); ylims!(ax2, -0.15, 0.17)
axislegend(ax2; position=:rt, framevisible=false, labelcolor=ink, orientation=:horizontal, nbanks=1)
text!(ax2, 0.0, -0.105; text=@sprintf("this case: all %d points within %.1e chord of XFOIL; all %d designed sections of the battery within %.1e", n, gapx, ncase, worst), color=ink, fontsize=14, align=(:left, :center))
rowsize!(fig.layout, 1, Relative(0.56))
out = joinpath(here, "inverse_design_parity_20261208.png"); save(out, fig; px_per_unit=2); println("wrote ", out, "; gap ", gapx, " worst ", worst, " cases ", ncase)
