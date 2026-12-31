# picture_finer.jl <out.png> : the steep drop behind the hump, one instant, with cells of 1/300, 1/600 and 1/1200 chord at the edge, all with 2 % damping (k300s, p300c, p300d); where the mean flow returns to the wall (7.5 to 20 chords)
using CairoMakie; include("read_hump.jl")
const INK = "#1f2328"; const GREY = "#5b6470"; const WALL = "#b9bec5"; const TOP = 1.4; const MAP = cgrad(["#0b3c7a", "#4f8fd0", "#e9e9e6", "#d9705f", "#8e1b12"], [0, .5/TOP, 1/TOP, (1 + TOP)/2TOP, 1])
const BOX = ((.35, 1.25, .2), (.55, .9, .16)); X = (.25, 1.45); Y = (0., .26); fig = Figure(size=(1700, 1480), backgroundcolor=:white, fontsize=24)
for (row, (n, p, t)) in enumerate((("k300s", 0, "300 cells a chord everywhere"), ("p300c", 1, "600 inside the frame"), ("p300d", 2, "600 and 1200 inside the frames")))
    r = load(n); S, _ = means(r, 7.5, 20.); W = [S[i, findfirst(>(0), r.vol[i, :]), 1] for i in 1:r.nx]; xs = [r.x0 + (i - .5)/r.M for i in 1:r.nx]; j = last(i for i in 1:r.nx-1 if .8 < xs[i] < 1.45 && W[i] < 0 <= W[i+1]); back = xs[j]
    ax = Axis(fig[row, 1]; aspect=DataAspect(), limits=(X..., Y...), title=@sprintf("%s: the stream returns to the wall at %.2f", t, back), titlealign=:left, titlefont=:regular, titlesize=28, titlecolor=INK, xticks=.3:.1:1.4, yticks=0:.1:.2, xticklabelcolor=GREY, yticklabelcolor=GREY)
    for l in 0:p; s = l == 0 ? r : load("$(n)_$(l + 1)"); top = l == 0 ? 9. : BOX[l][3]; x = [s.x0 + (i - .5)/s.M for i in 1:s.nx]; z = [(k - .5 - s.base)/s.M for k in 1:s.nz]; F = [s.vol[i, k] > 0 ? hypot(s.mid[i, k, 1], s.mid[i, k, 2], s.mid[i, k, 3])/s.U : NaN for i in 1:s.nx, k in 1:s.nz]
        I = l == 0 ? (1:s.nx) : (3:s.nx-2); K = l == 0 ? (1:s.nz) : (1:findlast(<(top), z)); heatmap!(ax, x[I], z[K], F[I, K]; colormap=MAP, colorrange=(0, TOP), nan_color=l == 0 ? WALL : :transparent); end
    hx = [r.x0 + i/r.M for i in 0:r.nx]; hz = (r.zl .- r.base) ./ r.M; band!(ax, hx, fill(-1., length(hx)), hz; color=WALL); lines!(ax, hx, hz; color=INK, linewidth=1.5)
    for l in 1:p; a, b, c = BOX[l]; lines!(ax, [a, a, b, b], [lin(hx, hz, a), c, c, lin(hx, hz, b)]; color=INK, linestyle=:dash, linewidth=2); end
    y = lin(hx, hz, back); lines!(ax, [back, back], [y, y + .05]; color=INK, linewidth=6); println(n, " ", back)
end
Colorbar(fig[1:3, 2]; colormap=MAP, limits=(0, TOP), label="speed / speed of the stream", height=Relative(.5), labelcolor=GREY, ticklabelcolor=GREY); save(ARGS[1], fig; px_per_unit=1)
