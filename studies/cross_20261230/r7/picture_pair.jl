# picture_pair.jl : speed around the section of two transonic-solver runs, one above the other.   julia --startup-file=no --project=<public>/tools/postprocess picture_pair.jl <png> <title> <folder=label> <folder=label>
using CairoMakie, GeometryBasics, Serialization, Printf
const INK = "#0b0b0b"; const GREY = "#52514e"; png, title = ARGS[1:2]; TOP = 2.2
fig = Figure(size=(1500, 1180), backgroundcolor="#fcfcfb", fontsize=22); Label(fig[0, 1:2], title; fontsize=28, color=INK, halign=:left, font=:bold)
for (n, a) in enumerate(ARGS[3:end])
    fo, lab = split(a, "="; limit=2); d = deserialize(joinpath(fo, "final_state.jls")); g = deserialize(joinpath(fo, "mesh_nodes.jls")); c = d.conditions; al = c.alpha_flow; u, v = (d.fields[s][4:end-3, 4:end-3] for s in ("ux", "uy"))
    inf = sqrt(u[g.NI÷2, end]^2 + v[g.NI÷2, end]^2); sp = sqrt.(u.^2 .+ v.^2) ./ inf; R(x, y) = (x*cosd(al) + y*sind(al), -x*sind(al) + y*cosd(al))      # turned so that the stream comes from the left and the section stands at its angle
    ax = Axis(fig[n, 1]; aspect=DataAspect(), title=lab, titlealign=:left, titlecolor=INK, titlefont=:regular, backgroundcolor="#fcfcfb"); hidedecorations!(ax); hidespines!(ax)
    pt = Point2f[]; fc = TriangleFace{Int}[]; co = Float64[]
    for j in 1:g.NJ, i in 1:g.NI
        q = ((i, j), (i+1, j), (i+1, j+1), (i, j+1)); xy = [R(g.X[b...], g.Y[b...]) for b in q]; xs = first.(xy); ys = last.(xy); (maximum(xs) < -.4 || minimum(xs) > 2.1 || maximum(ys) < -.9 || minimum(ys) > .5) && continue
        k = length(pt); append!(pt, Point2f.(xs, ys)); append!(co, fill(sp[i, j], 4)); push!(fc, TriangleFace(k+1, k+2, k+3), TriangleFace(k+1, k+3, k+4))
    end
    mesh!(ax, pt, fc; color=co, colormap=:viridis, colorrange=(0, TOP), shading=NoShading)
    w = g.NIW+1:g.NIW+g.NIF+1; poly!(ax, [Point2f(R(g.X[i, 1], g.Y[i, 1])) for i in w]; color="#e1e0d9", strokecolor=INK, strokewidth=1.5); limits!(ax, -.3, 1.9, -.62, .33)
    println(lab, ": far speed ", inf, ", largest ", maximum(sp), ", angle ", al)
end
Colorbar(fig[1:length(ARGS)-2, 2]; colormap=:viridis, limits=(0, TOP), label="speed / speed of the stream", labelcolor=GREY, ticklabelcolor=GREY, height=Relative(.7)); save(png, fig; px_per_unit=1); println("saved ", png)
