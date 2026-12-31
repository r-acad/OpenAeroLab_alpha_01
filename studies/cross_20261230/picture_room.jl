# picture_room.jl : pressure above the vapour pressure around two sections, field and upper-side curve.   julia --startup-file=no --project=<public>/tools/postprocess picture_room.jl <png> <field.jls> <sigma> <title> <tag=name; reading> <tag=name; reading>  (reading: from r2read.jl or r2s_read.jl, parabola through the lowest cell)
using CairoMakie, GeometryBasics, Serialization, Printf
png, fl, sg, title = ARGS[1], ARGS[2], parse(Float64, ARGS[3]), ARGS[4]; D = deserialize(fl); C = [Pair(split(a, "=", limit=2)...) for a in ARGS[5:end]]
const INK = "#0b0b0b"; const GREY = "#52514e"; const COL = ["#2a78d6", "#eb6834"]
fig = Figure(size=(1500, 1240), backgroundcolor="#fcfcfb", fontsize=21); Label(fig[0, 1:2], title; fontsize=28, color=INK, halign=:left, font=:bold)
CM = cgrad(["#0d366b", "#256abf", "#6da7ec", "#cde2fb", "#eef4fb"]); LIM = (0., .33)
for (n, (tag, lab)) in enumerate(C)
    d = D[tag]; ax = Axis(fig[n, 1]; aspect=DataAspect(), title=replace(lab, "; " => ": "), titlealign=:left, titlecolor=INK, titlefont=:regular, backgroundcolor="#fcfcfb")
    hidedecorations!(ax); hidespines!(ax); ni, nj = size(d.cp); pt = Point2f[]; fc = GeometryBasics.TriangleFace{Int}[]; co = Float64[]
    for j in 1:nj, i in 1:ni
        q = ((i, j), (i+1, j), (i+1, j+1), (i, j+1)); xs = [d.X[a...] for a in q]; ys = [d.Y[a...] for a in q]
        (maximum(xs) < -.15 || minimum(xs) > 1.15 || maximum(ys) < -.2 || minimum(ys) > .2) && continue
        k = length(pt); append!(pt, Point2f.(xs, ys)); append!(co, fill(d.cp[i, j] + sg, 4)); push!(fc, GeometryBasics.TriangleFace(k+1, k+2, k+3), GeometryBasics.TriangleFace(k+1, k+3, k+4))
    end
    mesh!(ax, pt, fc; color=co, colormap=CM, colorrange=LIM, lowclip="#d03b3b", highclip="#eef4fb", shading=NoShading)
    poly!(ax, Point2f.(d.x, d.y); color="#e1e0d9", strokecolor=INK, strokewidth=1.5); limits!(ax, -.08, 1.08, -.13, .15)
end
Colorbar(fig[1:2, 2]; colormap=CM, limits=LIM, lowclip="#d03b3b", highclip="#eef4fb", label="pressure above the vapour pressure / dynamic pressure", labelcolor=GREY, ticklabelcolor=GREY, height=Relative(.8))
ax = Axis(fig[3, 1:2]; xlabel="distance from the nose / chord", ylabel="room on the upper side", title="Along the upper side: below zero the water boils", titlealign=:left, titlecolor=INK, titlefont=:regular, backgroundcolor="#fcfcfb", xgridvisible=false, ygridcolor="#e1e0d9", topspinevisible=false, rightspinevisible=false, xlabelcolor=GREY, ylabelcolor=GREY)
hlines!(ax, [0.]; color="#d03b3b", linewidth=2)
for (n, (tag, lab)) in enumerate(C); d = D[tag]; l = argmin(d.x); u = sum(d.y[1:l])/l > sum(d.y[l:end])/(length(d.y)-l+1) ? (1:l) : (l:length(d.x)); lines!(ax, d.x[u], d.wall[u] .+ sg; color=COL[n], linewidth=2.5, label=first(split(lab, "; "))); end
limits!(ax, 0, 1, -.02, .12); axislegend(ax; position=:ct, framevisible=false, orientation=:horizontal, labelcolor=GREY); rowsize!(fig.layout, 3, Relative(.36)); save(png, fig; px_per_unit=1); println("saved ", png)
