# Stage 21: the optimisation at a glance. Top: the start and the result at true scale. Middle left: the change of the upper and
# lower surface in y (result minus start at the same x, per cent of chord) and of the mean line. Middle right: drag and incidence
# against the iteration. Bottom: thickness distribution of both. Also writes the result's coordinates (XFOIL order) to
# opt/<tag>/<tag>_final.dat and the start's to opt/<tag>/<tag>_start.dat.
#   julia --startup-file=no --project=<repo>/third_party/JXfoil plot_optimisation.jl <tag> [last=<iteration>]
using CairoMakie, Serialization, Printf
tag = ARGS[1]; kv = Dict(split(a, '=')[1] => split(a, '=')[2] for a in ARGS[2:end])
dir = joinpath(get(ENV, "TRANSONIC_DESIGNS", joinpath(@__DIR__, "runs")), tag); SEED = replace(get(kv, "seed", "NACA 0012"), '_' => ' ')
its = sort([parse(Int, m.captures[1]) for m in filter(!isnothing, match.(r"^iter_(\d+)\.jls$", readdir(dir)))])
last = haskey(kv, "last") ? parse(Int, kv["last"]) : its[end]
r0 = deserialize(joinpath(dir, @sprintf("iter_%02d.jls", its[1]))); r1 = deserialize(joinpath(dir, @sprintf("iter_%02d.jls", last)))
"y of a surface of the outline at abscissa x (linear interpolation)."
function surf(px, py, upper)
    k = argmin(px); xs, ys = upper ? (px[k:end], py[k:end]) : (reverse(px[1:k]), reverse(py[1:k]))
    x -> (j = clamp(searchsortedlast(xs, x), 1, length(xs) - 1); w = (xs[j+1] - x) / (xs[j+1] - xs[j]); w * ys[j] + (1 - w) * ys[j+1])
end
xg = range(0.001, 0.999; length=800)
u0, l0, u1, l1 = surf(r0.px, r0.py, true), surf(r0.px, r0.py, false), surf(r1.px, r1.py, true), surf(r1.px, r1.py, false)
H = [parse.(Float64, split(l, ',')[1:8]) for l in readlines(joinpath(dir, "history.csv"))[2:end] if parse(Int, split(l, ',')[1]) <= last]
for (r, nm) in ((r0, "start"), (r1, "final"))
    open(joinpath(dir, tag * "_" * nm * ".dat"), "w") do io
        println(io, uppercase(tag), "_", uppercase(nm))
        for k in length(r.px):-1:1; @printf(io, "%.12f %.12f\n", r.px[k], r.py[k]); end       # upper trailing edge -> nose -> lower trailing edge
    end
end
const BLUE, ORANGE, GREY = "#2a78d6", "#eb6834", "#8a8f98"
fig = Figure(size=(1500, 1250), fontsize=14)
# the problem of the run: bounds and Mach number are stored with each iteration since run C; earlier runs kept the thickness
bounded = haskey(r1, :t95); x95 = bounded ? r1.x95 : 0.95
extra = String[]                                         # the further bounds of the run (stored with each iteration since run F)
(haskey(r1, :stations) && !isempty(r1.stations)) && push!(extra, string(length(r1.stations), " spar and nose stations"))
(haskey(r1, :amin) && r1.amin > 0) && push!(extra, "area")
(haskey(r1, :cmmin) && isfinite(r1.cmmin)) && push!(extra, @sprintf("C_m >= %.3f", r1.cmmin))
(haskey(r1, :clmax_min) && isfinite(r1.clmax_min)) && push!(extra, @sprintf("low-speed C_L max >= %.3f", r1.clmax_min))
problem = bounded ? (haskey(r1, :xa) ? @sprintf("Mach %.2f, maximum thickness >= %.2f %%, thickness >= %.2f %% from x/c %.2f to %.2f%s", r1.mach, 100 * r1.tmin, 100 * r1.t95, r1.xa, r1.x95, isempty(extra) ? "" : "; " * join(extra, ", ")) :
    @sprintf("Mach %.2f, maximum thickness >= %.2f %%, thickness at x/c %.2f >= %.2f %% of chord", r1.mach, 100 * r1.tmin, r1.x95, 100 * r1.t95)) :
    @sprintf("maximum thickness %.2f %% of chord kept", 100 * r0.thickness)
# bounds that are switched off (zero) are not named; the Mach number is shown to three figures
if bounded && haskey(r1, :xa)
    problem = replace(problem, "maximum thickness >= 0.00 %, " => "", @sprintf("thickness >= 0.00 %% from x/c %.2f to %.2f; ", r1.xa, r1.x95) => "", @sprintf("thickness >= 0.00 %% from x/c %.2f to %.2f", r1.xa, r1.x95) => "",
        @sprintf("Mach %.2f", r1.mach) => @sprintf("Mach %.3g", r1.mach))
end
# the thickness envelope (envelope=<tref>:<frac>, 28 Nov 2026): it replaces the constant floor, and the maximum-thickness bound is a
# non-binding placeholder
ENV_ON = haskey(r1, :envt) && r1.envt > 0
naca_t(t, x) = 10t * (0.2969 * sqrt(x) - 0.1260x - 0.3516x^2 + 0.2843x^3 - 0.1036x^4)
ENV_ON && (problem = @sprintf("Mach %.3g, thickness >= %.0f %% of the NACA 00%02d's (closed edge) from x/c %.2f to %.2f%s", r1.mach, 100 * r1.envf, round(Int, 100 * r1.envt), r1.xa, r1.x95,
    isempty(extra) ? "" : "; " * join(replace(extra, "area" => @sprintf("area >= %.4f (%.0f %% of the NACA 00%02d's)", r1.amin, 100 * r1.amin / (0.68088 * r1.envt), round(Int, 100 * r1.envt))), ", ")))
# the title on two lines: the result, then the problem (the bounds can be many)
Label(fig[0, 1:2], @sprintf("Drag minimisation at C_L = %.3g from the %s, iteration %d: C_D %.6f to %.6f (%+.2f %%); incidence %.3f to %.3f deg\n%s; chord rescaled",
    r1.cl, SEED, last, r0.cd, r1.cd, 100 * (r1.cd - r0.cd) / r0.cd, r0.alpha, r1.alpha, problem); fontsize=15, font=:bold)
ax1 = Axis(fig[1, 1:2]; title="(a) the two sections at true scale", xlabel="x/c", ylabel="y/c", aspect=DataAspect())
lines!(ax1, r0.px, r0.py; color=GREY, linewidth=2, label=SEED * " (start)"); lines!(ax1, r1.px, r1.py; color=BLUE, linewidth=2, label="result")
lines!(ax1, collect(xg), [(u1(x) + l1(x)) / 2 for x in xg]; color=BLUE, linewidth=1, linestyle=:dash, label="mean line of the result")
axislegend(ax1; position=:rt, framevisible=false, labelsize=12, orientation=:horizontal)
ax2 = Axis(fig[2, 1]; title="(b) change of the surfaces at the same x (result minus start)", xlabel="x/c", ylabel="change of y (% of chord)")
lines!(ax2, collect(xg), [100 * (u1(x) - u0(x)) for x in xg]; color=BLUE, linewidth=2, label="upper surface")
lines!(ax2, collect(xg), [100 * (l1(x) - l0(x)) for x in xg]; color=ORANGE, linewidth=2, label="lower surface")
lines!(ax2, collect(xg), [100 * ((u1(x) + l1(x)) - (u0(x) + l0(x))) / 2 for x in xg]; color=GREY, linewidth=2, linestyle=:dash, label="mean line")
hlines!(ax2, [0.0]; color=:gray75, linewidth=1); axislegend(ax2; position=:rb, framevisible=false, labelsize=12)
ax3 = Axis(fig[2, 2]; title=@sprintf("(c) drag coefficient at C_L = %.3g against the iteration", r1.cl), xlabel="iteration", ylabel="C_D")
scatterlines!(ax3, [h[1] for h in H], [h[2] for h in H]; color=BLUE, linewidth=2, markersize=7)
ax4 = Axis(fig[3, 1]; title="(d) thickness distribution (upper minus lower y at the same x)", xlabel="x/c", ylabel="thickness (% of chord)")
lines!(ax4, collect(xg), [100 * (u0(x) - l0(x)) for x in xg]; color=GREY, linewidth=2, label="start"); lines!(ax4, collect(xg), [100 * (u1(x) - l1(x)) for x in xg]; color=BLUE, linewidth=2, label="result")
(bounded && !haskey(r1, :xa)) && scatter!(ax4, [r1.x95], [100 * r1.t95]; color=ORANGE, marker=:utriangle, markersize=13, label="lower bound at the aft station")
(bounded && r1.tmin > 0 && !ENV_ON) && (
    hlines!(ax4, [100 * r1.tmin]; color=ORANGE, linewidth=1, linestyle=:dash, label="lower bound of the maximum thickness"))
(haskey(r1, :xa) && r1.t95 > 0 && !ENV_ON) && lines!(ax4, [r1.xa, r1.x95], [100 * r1.t95, 100 * r1.t95]; color=ORANGE, linewidth=2, label="lower bound over the range")
ENV_ON && lines!(ax4, collect(range(r1.xa, r1.x95; length=300)), [100 * r1.envf * naca_t(r1.envt, x) for x in range(r1.xa, r1.x95; length=300)]; color=ORANGE, linewidth=2,
    label=@sprintf("lower bound: %.0f %% of the NACA 00%02d's thickness", 100 * r1.envf, round(Int, 100 * r1.envt)))
(haskey(r1, :stations) && !isempty(r1.stations)) && scatter!(ax4, [s[1] for s in r1.stations], [100 * s[2] for s in r1.stations]; color=ORANGE, marker=:diamond, markersize=12, label="lower bounds at the spar and nose stations")
axislegend(ax4; position=:rt, framevisible=false, labelsize=12)
ax5 = Axis(fig[3, 2]; title=@sprintf("(e) incidence at C_L = %.3g against the iteration", r1.cl), xlabel="iteration", ylabel="incidence (deg)")
scatterlines!(ax5, [h[1] for h in H], [h[4] for h in H]; color=ORANGE, linewidth=2, markersize=7)
rowsize!(fig.layout, 1, Relative(0.2))
out = joinpath(dir, tag * "_summary.png"); save(out, fig); println("wrote ", out)
tm = argmax([u1(x) - l1(x) for x in xg]); cm = [(u1(x) + l1(x)) / 2 for x in xg]
@printf("result: maximum thickness %.5f at x/c %.3f; largest camber %.4f chord at x/c %.3f; leading edge y %.5f; mean line above the chord line over %.0f %% of the chord\n",
    maximum(u1(x) - l1(x) for x in xg), xg[tm], maximum(abs, cm) * sign(cm[argmax(abs.(cm))]), xg[argmax(abs.(cm))], r1.py[argmin(r1.px)], 100 * count(>(0), cm) / length(cm))
# the neck check: the smallest thickness between x/c 0.05 and the aft station, and the thickness at the aft station
xn = range(0.05, x95; length=901); tn = [u1(x) - l1(x) for x in xn]; kn = argmin(tn)
@printf("result: thickness at x/c %.3f %.5f; smallest thickness over x/c 0.05 to %.3f: %.5f at x/c %.3f (%s)\n", x95, u1(x95) - l1(x95), x95, tn[kn], xn[kn], kn == length(tn) ? "no neck" : "a neck ahead of the aft station")
