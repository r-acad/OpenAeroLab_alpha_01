# picture_flow_nose.jl: a section with its control turned, two flows side by side: the whole flow with streamlines, and the control with its round nose, the mesh around it and backward flow in orange. The control is always drawn whole (user, 30 December)
#   julia --startup-file=no --project=<repo>/third_party/JXfoil picture_flow_nose.jl <repo> <out.png> <title> <folder 1> <name 1> <folder 2> <name 2> <note> <section.dat> <hinge> <height> <control angle>   (LUDWIG_PRIVATE_ROOT as for the page)
using CairoMakie, Printf, TOML
include(joinpath(ARGS[1], "apps", "airfoil_web", "src", "server.jl")); const A_ = AirfoilWeb; const C_ = A_.ControlSurface; const IO_ = A_.AirfoilWire
let s = replace(read(joinpath(@__DIR__, "..", "steady_solver", "plot_fields.jl"), String), "\r\n" => "\n"); a = first(findfirst("const INK", s)); b = first(findfirst("struct Run", s)); include_string(Main, s[a:b-1]); end
"The block around the section of a C+H run (mesh_full, field_C_full), turned to the stream; the speed is nought on the wall. Beside the wake cut the nodes keep the cells' values."
function load(D)
    M = IO_.decode(read(joinpath(D, "mesh_full.msgpack")), :msgpack); b = only(q for q in M["blocks"] if q["id"] == "C"); ni, nj = b["ni"], b["nj"]; global NI, NJ = ni - 1, nj - 1; X, Y = (reshape(Float64.(b[k]), ni, nj) for k in ("x", "y"))
    Q = IO_.decode(read(joinpath(D, "field_C_full.msgpack")), :msgpack)["samples"]; R = TOML.parsefile(joinpath(D, "result.toml")); al = R["alpha_deg"]; nw = M["wake_cells_per_side"]; W = nw+1:nw+M["foil_surface_cells"]+1
    c(k) = reshape(Float64.(Q[k]), ni - 1, nj - 1); at(A) = [(s = 0.0; n = 0; for q in max(j-1, 1):min(j, nj-1), p in max(i-1, 1):min(i, ni-1); s += A[p, q]; n += 1; end; s/n) for i in 1:ni, j in 1:nj]
    XY = turn.(X, Y, al); UV = turn.(at(c("u")), at(c("v")), al); u = first.(UV); v = last.(UV); u[W, 1] .= 0; v[W, 1] .= 0; x = first.(XY); y = last.(XY)
    h = only(q for q in M["blocks"] if q["id"] == "H"); mi, mj = h["ni"], h["nj"]; q = IO_.decode(read(joinpath(D, "field_H_full.msgpack")), :msgpack)["samples"]                # the block behind the blunt edge
    e(k) = (A = reshape(Float64.(q[k]), mi - 1, mj - 1); [sum(A[p, r] for r in max(j-1, 1):min(j, mj-1), p in max(i-1, 1):min(i, mi-1))/(length(max(j-1, 1):min(j, mj-1))*length(max(i-1, 1):min(i, mi-1))) for i in 1:mi, j in 1:mj])
    XY = turn.(reshape(Float64.(h["x"]), mi, mj), reshape(Float64.(h["y"]), mi, mj), al); UV = turn.(e("u"), e("v"), al)
    (; x, y, u, v, foil=[Point2f(x[i, 1], y[i, 1]) for i in W], cl=R["cl"], cd=R["cd"], outcome=R["outcome"], al, h=(x=first.(XY), y=last.(XY), u=first.(UV), v=last.(UV)))
end
"Both blocks on one picture."
function both(d, g, win, n)
    global NI, NJ = size(d.x) .- 1; xs, ys, A = raster(d.x, d.y, g(d.u, d.v), win, n); NI, NJ = size(d.h.x) .- 1; _, _, B = raster(d.h.x, d.h.y, g(d.h.u, d.h.v), win, n)
    xs, ys, map((a, b) -> ifelse.(isnan.(a), b, a), A, B)
end
const CTL = "#a9c9ec"; const XH, HT, DC = parse.(Float64, ARGS[10:12])
const FOIL = let r = [parse.(Float64, split(l)) for l in readlines(ARGS[9])[2:end] if !isempty(strip(l))]; C_.section(Dict{String,Any}("kind" => "dat", "id" => basename(ARGS[9]), "coordinates" => Dict("x" => first.(r), "y" => last.(r)))); end
"The control as a body of its own, turned by its angle and with the section to the stream: its outline, its hinge."
function control(al)
    ct = Dict{String,Any}("hinge" => XH, "angle_deg" => DC, "height" => HT); _, q, _ = C_.deflected(FOIL, ct); H = q.hinge; x, y = C_.refined(C_.JX._ensure_counterclockwise(Float64.(FOIL.x), Float64.(FOIL.y))...); le = argmin(x)
    up = [(x[k], y[k]) for k in 1:le if x[k] > q.upper_foot[1]]; lo = [(x[k], y[k]) for k in le:length(x) if x[k] > q.lower_foot[1]]; au = atan(q.upper_foot[2] - H[2], q.upper_foot[1] - H[1]); a = atan(q.lower_foot[2] - H[2], q.lower_foot[1] - H[1]) + 2pi
    nose = [(R = q.upper_radius*(1 - w) + q.lower_radius*w; s = au + w*(a - au); (H[1] + R*cos(s), H[2] + R*sin(s))) for w in range(0, 1, length=181)]; (s, c) = sincosd(-DC)
    [Point2f(turn(H[1] + c*(p[1] - H[1]) - s*(p[2] - H[2]), H[2] + s*(p[1] - H[1]) + c*(p[2] - H[2]), al)...) for p in vcat(up, nose, lo)], Point2f(turn(H..., al)...), max(q.upper_radius, q.lower_radius)
end
const fig = Figure(size=(2120, 1300), backgroundcolor=:white); Label(fig[0, 1:2], ARGS[3]; fontsize=40, font=:bold, halign=:left, tellwidth=false)
const BK = cgrad(["#b5430c", "#f08a4b", "#ffffff", "#cfe3f8", "#6aa8e6", "#1757ac"], [0., .15, .2, .4, .7, 1.])          # zero at a fifth of -0.3 to 1.2
for c in 1:2
    d = load(ARGS[2c+2]); println(ARGS[2c+3], ": ", d.outcome, " CL ", d.cl, " CD ", d.cd)
    a = Axis(fig[1, c]; aspect=DataAspect(), title=@sprintf("%s: lift %.3f, drag %.4f", ARGS[2c+3], d.cl, d.cd), titlealign=:left, titlefont=:regular, titlesize=30)
    w = (-.25, 1.45, -.45, .36); xs, ys, A = both(d, (u, v) -> (hypot.(u, v), u, v), w, 1000); heatmap!(a, xs, ys, A[1]; colormap=SPEED, colorrange=(0., 2.), nan_color=:white)
    for y0 in range(w[3], w[4], length=28)[2:end-1]; lines!(a, streamline(xs, ys, A[2], A[3], w[1] + .004*(w[2] - w[1]), y0); color=(INK, .38), linewidth=1.3); end
    poly!(a, d.foil; color="#d9d9d9", strokecolor=INK, strokewidth=1.6); ctl, hg, rr = control(d.al); poly!(a, ctl; color=CTL, strokecolor=INK, strokewidth=1.2); limits!(a, w...); hidedecorations!(a); hidespines!(a)
    z = (hg[1] - .14, hg[1] + .27, hg[2] - .13, hg[2] + .075); b = Axis(fig[2, c]; title="The control (blue) with its round nose, and the mesh. Orange: the flow runs backwards", titlealign=:left, titlefont=:regular, titlesize=26, aspect=DataAspect())
    xs, ys, A = both(d, (u, v) -> (u,), z, 1400); heatmap!(b, xs, ys, A[1]; colormap=BK, colorrange=(-.3, 1.2), nan_color=:white)
    S = Point2f[]; near(i, j) = z[1] <= d.x[i, j] <= z[2] && z[3] <= d.y[i, j] <= z[4]
    for (di, dj) in ((1, 0), (0, 1)), j in 1:size(d.x, 2)-dj, i in 1:size(d.x, 1)-di; near(i, j) && push!(S, Point2f(d.x[i, j], d.y[i, j]), Point2f(d.x[i+di, j+dj], d.y[i+di, j+dj])); end
    linesegments!(b, S; color=("#30343a", .30), linewidth=.5); poly!(b, d.foil; color="#d9d9d9", strokecolor=INK, strokewidth=1.6); poly!(b, ctl; color=CTL, strokecolor=INK, strokewidth=1.6); scatter!(b, [hg]; color=INK, markersize=13); limits!(b, z...); hidedecorations!(b)
end
bar(c, m, r, l; k...) = Colorbar(fig[3, c]; vertical=false, colormap=m, colorrange=r, label=l, width=Relative(.8), height=22, labelcolor=GREY, ticklabelcolor=GREY, labelsize=26, ticklabelsize=24, k...)
bar(1, SPEED, (0., 2.), "Speed over the free-stream speed (top)"); bar(2, BK, (-.3, 1.2), "Speed along the stream over the free-stream speed (bottom)")
Label(fig[4, 1:2], ARGS[8]; fontsize=28, color=GREY, halign=:left, justification=:left, tellwidth=false); rowgap!(fig.layout, 14); save(ARGS[2], fig; px_per_unit=1)
