# picture_control_sharp.jl: picture_control.jl for sections with a sharp trailing edge, and the upper side of the control in place of the lower corner.
#   julia --startup-file=no --project=<repo>/third_party/JXfoil picture_control_sharp.jl <repo> <out.png> <title> <folder 1> <name 1> <folder 2> <name 2> <note>
using CairoMakie, Printf, TOML
include(joinpath(ARGS[1], "apps", "airfoil_web", "src", "protocol.jl")); const IO_ = AirfoilWire
let s = replace(read(joinpath(@__DIR__, "..", "steady_solver", "plot_fields.jl"), String), "\r\n" => "\n"); a = first(findfirst("const INK", s)); b = first(findfirst("struct Run", s)); include_string(Main, s[a:b-1]); end
"The C mesh around a section with a sharp trailing edge (mesh_full, field_full), turned to the stream; the speed is nought on the wall. Beside the wake cut the nodes keep the cells' values."
function load(D)
    b = IO_.decode(read(joinpath(D, "mesh_full.msgpack")), :msgpack); ni, nj = b["ni"], b["nj"]; X, Y = (reshape(Float64.(b[k]), ni, nj) for k in ("x", "y"))
    Q = IO_.decode(read(joinpath(D, "field_full.msgpack")), :msgpack)["samples"]; R = TOML.parsefile(joinpath(D, "result.toml")); al = R["alpha_deg"]; nw = b["wake_cells_per_side"]; W = nw+1:nw+b["foil_surface_cells"]+1
    c(k) = reshape(Float64.(Q[k]), ni - 1, nj - 1); at(A) = [(s = 0.0; n = 0; for q in max(j-1, 1):min(j, nj-1), p in max(i-1, 1):min(i, ni-1); s += A[p, q]; n += 1; end; s/n) for i in 1:ni, j in 1:nj]
    XY = turn.(X, Y, al); UV = turn.(at(c("u")), at(c("v")), al); u = first.(UV); v = last.(UV); u[W, 1] .= 0; v[W, 1] .= 0; x = first.(XY); y = last.(XY)
    (; x, y, u, v, foil=[Point2f(x[i, 1], y[i, 1]) for i in W], cl=R["cl"], cd=R["cd"], outcome=R["outcome"])
end
"The speeds on one picture."
both(d, g, win, n) = (global NI, NJ = size(d.x) .- 1; raster(d.x, d.y, g(d.u, d.v), win, n))
const fig = Figure(size=(2120, 1300), backgroundcolor=:white); Label(fig[0, 1:2], ARGS[3]; fontsize=40, font=:bold, halign=:left, tellwidth=false)
const BK = cgrad(["#b5430c", "#f08a4b", "#ffffff", "#cfe3f8", "#6aa8e6", "#1757ac"], [0., .15, .2, .4, .7, 1.])          # zero at a fifth of -0.3 to 1.2
for c in 1:2
    d = load(ARGS[2c+2]); println(ARGS[2c+3], ": ", d.outcome, " CL ", d.cl, " CD ", d.cd)
    a = Axis(fig[1, c]; aspect=DataAspect(), title=@sprintf("%s: lift %.3f, drag %.4f", ARGS[2c+3], d.cl, d.cd), titlealign=:left, titlefont=:regular, titlesize=30)
    w = (-.25, 1.45, -.45, .36); xs, ys, A = both(d, (u, v) -> (hypot.(u, v), u, v), w, 1000); heatmap!(a, xs, ys, A[1]; colormap=SPEED, colorrange=(0., 2.), nan_color=:white)
    for y0 in range(w[3], w[4], length=28)[2:end-1]; lines!(a, streamline(xs, ys, A[2], A[3], w[1] + .004*(w[2] - w[1]), y0); color=(INK, .38), linewidth=1.3); end
    poly!(a, d.foil; color="#d9d9d9", strokecolor=INK, strokewidth=1.6); limits!(a, w...); hidedecorations!(a); hidespines!(a)
    z = (.66, 1.06, -.09, .068); b = Axis(fig[2, c]; title="Over the control, with the mesh. Orange: the flow runs backwards", titlealign=:left, titlefont=:regular, titlesize=26, aspect=DataAspect())
    xs, ys, A = both(d, (u, v) -> (u,), z, 1400); heatmap!(b, xs, ys, A[1]; colormap=BK, colorrange=(-.3, 1.2), nan_color=:white)
    S = Point2f[]; near(i, j) = z[1] <= d.x[i, j] <= z[2] && z[3] <= d.y[i, j] <= z[4]
    for (di, dj) in ((1, 0), (0, 1)), j in 1:size(d.x, 2)-dj, i in 1:size(d.x, 1)-di; near(i, j) && push!(S, Point2f(d.x[i, j], d.y[i, j]), Point2f(d.x[i+di, j+dj], d.y[i+di, j+dj])); end
    linesegments!(b, S; color=("#30343a", .30), linewidth=.5); poly!(b, d.foil; color="#d9d9d9", strokecolor=INK, strokewidth=1.6); limits!(b, z...); hidedecorations!(b)
end
bar(c, m, r, l; k...) = Colorbar(fig[3, c]; vertical=false, colormap=m, colorrange=r, label=l, width=Relative(.8), height=22, labelcolor=GREY, ticklabelcolor=GREY, labelsize=26, ticklabelsize=24, k...)
bar(1, SPEED, (0., 2.), "Speed over the free-stream speed (top)"); bar(2, BK, (-.3, 1.2), "Speed along the stream over the free-stream speed (bottom)")
Label(fig[4, 1:2], ARGS[8]; fontsize=28, color=GREY, halign=:left, justification=:left, tellwidth=false); rowgap!(fig.layout, 14); save(ARGS[2], fig; px_per_unit=1)
