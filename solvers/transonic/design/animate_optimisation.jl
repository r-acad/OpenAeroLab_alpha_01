# Stage 21: animation of an optimisation run: the section at true scale with the incoming velocity (the section stays where it
# is in the mesh; the direction of the far-field flow is the unknown that holds C_L), the same with the vertical scale stretched,
# and the drag and the incidence against the iteration. Writes opt/<tag>/<tag>_evolution.<format>.
#   julia --startup-file=no --project=<repo>/third_party/JXfoil animate_optimisation.jl <tag> [format=mp4] [ips=5] [fps=30] [stretch=3] [last=<iteration>]
# format: mp4 (default: H.264 at twice the figure's resolution, 2400 pixels wide, near-lossless, plays everywhere), webm, mkv, or
#         gif (256 colours, single resolution; the earlier export).
# ips:    iterations shown per second; fps: frames per second. With fps above ips the shape, the angle and the markers are
#         interpolated between iterations (the surface nodes correspond one to one), so the motion is smooth; a gif is written at
#         one frame per iteration unless fps is given.
using CairoMakie, Serialization, Printf
tag = ARGS[1]; kv = Dict(split(a, '=')[1] => split(a, '=')[2] for a in ARGS[2:end])
format = get(kv, "format", "mp4"); format in ("mp4", "webm", "mkv", "gif") || error("format must be mp4, webm, mkv or gif")
ips = parse(Float64, get(kv, "ips", "5")); fps = parse(Int, get(kv, "fps", format == "gif" ? string(round(Int, ips)) : "30")); stretch = parse(Float64, get(kv, "stretch", "3"))
dir = joinpath(get(ENV, "TRANSONIC_DESIGNS", joinpath(@__DIR__, "runs")), tag); SEED = replace(get(kv, "seed", "NACA 0012"), '_' => ' ')
its = sort([parse(Int, m.captures[1]) for m in filter(!isnothing, match.(r"^iter_(\d+)\.jls$", readdir(dir)))])
haskey(kv, "last") && (its = filter(<=(parse(Int, kv["last"])), its))
R = map(its) do it
    r = deserialize(joinpath(dir, @sprintf("iter_%02d.jls", it)))
    (; it, px=r.px, py=r.py, alpha=r.alpha, cd=r.cd, cl=r.cl, mach=haskey(r, :mach) ? r.mach : NaN, t95=haskey(r, :t95) ? r.t95 : NaN, x95=haskey(r, :x95) ? r.x95 : NaN,
        xa=haskey(r, :xa) ? r.xa : NaN)
end
n = length(R); r0 = R[1]; rl = R[end]
const BLUE, ORANGE, GREY, PALE = "#2a78d6", "#eb6834", "#8a8f98", "#d5d8dd"
"Segments (pairs of points) of the arrows of the incoming velocity at the incidence a (degrees): three shafts ahead of the nose, each with a two-stroke head."
function wind(a; len=0.24, x0=-0.31, ys=(-0.062, -0.012, 0.038), head=0.022)
    c, s = cosd(a), sind(a); P = Point2f[]
    for y0 in ys
        tip = Point2f(x0 + len * c, y0 + len * s); push!(P, Point2f(x0, y0), tip)
        for da in (155.0, -155.0); push!(P, tip, tip + head * Point2f(cosd(a + da), sind(a + da))); end
    end
    P
end
# the animation's clock: tt runs from 1 to n; between two iterations everything shown is interpolated linearly
tt = Observable(1.0)
at(t) = (k = clamp(floor(Int, t), 1, max(n - 1, 1)); (k, n == 1 ? 0.0 : clamp(t - k, 0.0, 1.0)))
mix(f, t) = ((k, w) = at(t); n == 1 ? f(R[1]) : (1 - w) .* f(R[k]) .+ w .* f(R[k+1]))
outline = @lift(Point2f.(mix(r -> r.px, $tt), mix(r -> r.py, $tt))); arrows_now = @lift(wind(mix(r -> r.alpha, $tt)))
title = @lift(@sprintf("Drag minimisation at C_L = %.2f%s, from the %s: iteration %d of %d\nC_D %.6f (%+.2f %% against the start)      incoming velocity at %.2f deg to the chord line (start %.2f deg)",
    rl.cl, isnan(rl.mach) ? "" : @sprintf(", Mach %.2f", rl.mach), SEED, R[round(Int, $tt)].it, rl.it, mix(r -> r.cd, $tt), 100 * (mix(r -> r.cd, $tt) - r0.cd) / r0.cd, mix(r -> r.alpha, $tt), r0.alpha))
fig = Figure(size=(1200, 1180), fontsize=15)
Label(fig[0, 1:2], title; fontsize=17, font=:bold)
ax1 = Axis(fig[1, 1:2]; title="(a) the section at true scale and the incoming velocity (the section is fixed; the far-field flow direction is turned to hold C_L)",
    xlabel="x/c", ylabel="y/c", aspect=DataAspect(), limits=(-0.34, 1.04, -0.105, 0.105), xgridvisible=false, ygridvisible=false)
hlines!(ax1, [0.0]; color=PALE, linewidth=1, linestyle=:dot)
linesegments!(ax1, wind(r0.alpha); color=PALE, linewidth=2, label="incoming velocity at the start")
lines!(ax1, r0.px, r0.py; color=GREY, linewidth=2, label=SEED * " (start)")
linesegments!(ax1, arrows_now; color=ORANGE, linewidth=2.5, label="incoming velocity")
lines!(ax1, outline; color=BLUE, linewidth=2.5, label="current section")
text!(ax1, -0.325, 0.068; text=@lift(@sprintf("incoming velocity: %.2f deg", mix(r -> r.alpha, $tt))), fontsize=13, color=:gray20, align=(:left, :bottom))
axislegend(ax1; position=:rt, framevisible=false, labelsize=12, orientation=:horizontal, nbanks=2)
xr = (-0.02, 1.02); yr = (-0.078, 0.078)
ax2 = Axis(fig[2, 1:2]; title=@sprintf("(b) the same sections, vertical scale stretched %g times", stretch), xlabel="x/c", ylabel="y/c",
    aspect=AxisAspect((xr[2] - xr[1]) / ((yr[2] - yr[1]) * stretch)), limits=(xr..., yr...))
hlines!(ax2, [0.0]; color=PALE, linewidth=1, linestyle=:dot)
lines!(ax2, r0.px, r0.py; color=GREY, linewidth=2, label=SEED * " (start)")
lines!(ax2, outline; color=BLUE, linewidth=2.5, label="current section")
# the local-thickness bound: a range of the chord (runs from run D on), or the single aft station of run C
if !isnan(rl.xa)
    vlines!(ax2, [rl.xa, rl.x95]; color=ORANGE, linewidth=1, linestyle=:dash, label=@sprintf("range of the local thickness bound (at least %.1f %% of chord)", 100 * rl.t95))
elseif !isnan(rl.x95)
    vlines!(ax2, [rl.x95]; color=ORANGE, linewidth=1, linestyle=:dash, label=@sprintf("station of the aft thickness bound (%.1f %% of chord)", 100 * rl.t95))
end
axislegend(ax2; position=:lb, framevisible=false, labelsize=12, orientation=:horizontal)
itv = Float64[r.it for r in R]; cdv = [1e4 * r.cd for r in R]; alv = [r.alpha for r in R]
"The history curve (iteration, value) travelled up to the clock t, its last point interpolated."
trail(v, t) = ((k, w) = at(t); n == 1 ? [Point2f(itv[1], v[1])] : vcat(Point2f.(itv[1:k], v[1:k]), [Point2f((1 - w) * itv[k] + w * itv[k+1], (1 - w) * v[k] + w * v[k+1])]))
ax3 = Axis(fig[3, 1]; title="(c) drag at the target lift", xlabel="iteration", ylabel="C_D (counts, 1e-4)")
lines!(ax3, itv, cdv; color=PALE, linewidth=2); lines!(ax3, @lift(trail(cdv, $tt)); color=BLUE, linewidth=2.5)
scatter!(ax3, @lift([trail(cdv, $tt)[end]]); color=BLUE, markersize=13, strokecolor=:white, strokewidth=2)
ax4 = Axis(fig[3, 2]; title="(d) angle of the incoming velocity that gives the target lift", xlabel="iteration", ylabel="incidence (deg)")
lines!(ax4, itv, alv; color=PALE, linewidth=2); lines!(ax4, @lift(trail(alv, $tt)); color=ORANGE, linewidth=2.5)
scatter!(ax4, @lift([trail(alv, $tt)[end]]); color=ORANGE, markersize=13, strokecolor=:white, strokewidth=2)
# row heights that fit the two aspect-bound axes at the full width (about 1080 units of plot width), then the figure trimmed to them
wplot = 1080.0
rowsize!(fig.layout, 1, Fixed(wplot * 0.21 / 1.38)); rowsize!(fig.layout, 2, Fixed(wplot * (yr[2] - yr[1]) * stretch / (xr[2] - xr[1]))); rowsize!(fig.layout, 3, Fixed(230))
resize_to_layout!(fig)
per = max(1, round(Int, fps / ips))                                 # frames per iteration
clock = vcat(fill(1.0, fps), [1 + j / per for j in 0:per*(n-1)], fill(Float64(n), 3 * fps))   # the start held for a second, the result for three
out = joinpath(dir, tag * "_evolution." * format)
if format == "gif"
    record(fig, out, clock; framerate=fps) do t; tt[] = t; end
else
    # twice the figure's resolution (even pixel counts, as H.264 needs) and a low compression factor (0 lossless, 51 worst)
    record(fig, out, clock; framerate=fps, compression=12, px_per_unit=2) do t; tt[] = t; end
end
tt[] = Float64(n); save(joinpath(dir, tag * "_evolution_last.png"), fig)     # the last frame, for checking
println("wrote ", out, " (", n, " iterations, ", length(clock), " frames at ", fps, " per second, ", round(filesize(out) / 1e6; digits=1), " MB)")
