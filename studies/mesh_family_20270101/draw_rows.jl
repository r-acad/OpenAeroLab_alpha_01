# draw_rows.jl <out.png> <folder of dump_rows.jl> : Fine's mesh today and with the new rows, two distances
using CairoMakie, Printf
load(f) = open(f) do io; a, b, niw, nif = ntuple(_ -> read(io, Int64), 4); X = Array{Float64}(undef, a, b); Y = similar(X); read!(io, X); read!(io, Y); (; X, Y, niw, nif); end
const M = [load(joinpath(ARGS[2], n * ".bin")) for n in ("today", "b7w")]; const NAMES = ("Fine today", "with the new rows")
const VIEWS = (("4 chords wide", (-1.5, 2.5, -1.25, 1.25)), ("front half", (-0.25, 0.55, -0.22, 0.28)))
fig = Figure(backgroundcolor=:white, fontsize=24)
for (r, (what, w)) in enumerate(VIEWS), (c, m) in enumerate(M)
    n = (size(m.X, 1) - 1)*(size(m.X, 2) - 1)
    ax = Axis(fig[r, c]; limits=(w...,), aspect=DataAspect(), width=900, height=900*(w[4] - w[3])/(w[2] - w[1]), titlefont=:regular, titlealign=:left,
        title=r == 1 ? @sprintf("%s: %d,%03d cells (%s)", NAMES[c], n ÷ 1000, n % 1000, what) : what); hidedecorations!(ax)
    dx, dy = w[2] - w[1], w[4] - w[3]; near(x, y) = w[1] - .1dx < x < w[2] + .1dx && w[3] - .1dy < y < w[4] + .1dy; P = Point2f[]
    seg(i, j, k, l) = (near(m.X[i, j], m.Y[i, j]) || near(m.X[k, l], m.Y[k, l])) && push!(P, Point2f(m.X[i, j], m.Y[i, j]), Point2f(m.X[k, l], m.Y[k, l]))
    for j in 1:size(m.X, 2), i in 1:size(m.X, 1)-1; seg(i, j, i+1, j); end
    for i in 1:4:size(m.X, 1), j in 1:size(m.X, 2)-1; seg(i, j, i, j+1); end
    linesegments!(ax, P; color=("#1d3a5f", .75), linewidth=.9); a, b = m.niw + 1, m.niw + m.nif + 1
    poly!(ax, Point2f.(m.X[a:b, 1], m.Y[a:b, 1]); color="#f3e3d3", strokecolor="#d9580d", strokewidth=2)
end
resize_to_layout!(fig); save(ARGS[1], fig; px_per_unit=1)
