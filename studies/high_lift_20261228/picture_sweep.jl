# picture_sweep.jl <out.png> <title> <note> <columns> <request:angle:words> ... : the settled flows of control-power sweeps (sweep_m.jl keeps them in TEMP_DELETEABLE/sweep_fields), turned to the stream, speed with streamlines. Project: ~/.julia/environments/v1.12 (CairoMakie)
using CairoMakie, Printf, TOML, Serialization
let s = replace(read(joinpath(@__DIR__, "..", "steady_solver", "plot_fields.jl"), String), "\r\n" => "\n"); a = first(findfirst("const INK", s)); b = first(findfirst("struct Run", s)); include_string(Main, s[a:b-1]); end
const NC = parse(Int, ARGS[4]); const J = ARGS[5:end]; const NR = cld(length(J), NC); const fig = Figure(size=(640NC + 60, 440NR + 260), backgroundcolor=:white); Label(fig[0, 1:NC], ARGS[2]; fontsize=36, font=:bold, halign=:left, tellwidth=false, color=INK)
for (k, job) in enumerate(J)
    n, al, w = split(job, ':'; limit=3); al = parse(Float64, al); q = deserialize(joinpath(@__DIR__, "..", "..", "TEMP_DELETEABLE", "sweep_fields", @sprintf("%s_%05.2f.jls", n, al))); foil = TOML.parsefile(joinpath(@__DIR__, "requests", "$n.toml"))["foil"]
    ni, nj = maximum(q.ci), maximum(q.cj); g(v) = (A = zeros(ni, nj); for c in eachindex(v); A[q.ci[c], q.cj[c]] = v[c]; end; A); XY = turn.(g(q.x), g(q.y), al); UV = turn.(g(q.u), g(q.v), al); global NI, NJ = ni - 1, nj - 1
    win = (-.2, 1.5, -.5, .52); u = first.(UV); v = last.(UV); xs, ys, A = raster(first.(XY), last.(XY), (hypot.(u, v), u, v), win, 900)
    a = Axis(fig[cld(k, NC), mod1(k, NC)]; aspect=DataAspect(), title=@sprintf("%s: lift %.2f", w, q.cl), titlealign=:left, titlefont=:regular, titlesize=25, titlecolor=INK)
    heatmap!(a, xs, ys, A[1]; colormap=SPEED, colorrange=(0., 2.), nan_color=:white); for y0 in range(win[3], win[4], length=30)[2:end-1]; lines!(a, streamline(xs, ys, A[2], A[3], win[1] + .004, y0); color=(INK, .38), linewidth=1.1); end
    P = [Point2f(turn(parse.(Float64, split(l))..., al)...) for l in readlines(foil) if length(split(l)) == 2 && all(z -> tryparse(Float64, z) !== nothing, split(l))]; poly!(a, P; color="#d9d9d9", strokecolor=INK, strokewidth=1.4); limits!(a, win...); hidedecorations!(a); hidespines!(a)
end
Colorbar(fig[NR+1, 1:NC]; vertical=false, colormap=SPEED, colorrange=(0., 2.), label="speed / speed of the stream", width=Relative(.5), height=20, labelcolor=GREY, ticklabelcolor=GREY, labelsize=24, ticklabelsize=22)
Label(fig[NR+2, 1:NC], ARGS[3]; fontsize=25, color=GREY, halign=:left, justification=:left, tellwidth=false); rowgap!(fig.layout, 12); save(ARGS[1], fig; px_per_unit=1); println("saved ", ARGS[1])
