# picture_patch.jl <out.png> : the steep drop behind the hump, one instant and where the mean flow returns to the wall: patch of finer cells with the false pressure jump, without it, and fine cells everywhere (7.5 to 20 chords)
using CairoMakie; include("read_hump.jl")
const INK = "#1f2328"; const GREY = "#5b6470"; const WALL = "#b9bec5"; const TOP = 1.4; const MAP = cgrad(["#0b3c7a", "#4f8fd0", "#e9e9e6", "#d9705f", "#8e1b12"], [0, .5/TOP, 1/TOP, (1 + TOP)/2TOP, 1])
X = (.25, 1.45); Y = (0., .26); fig = Figure(size=(1700, 1480), backgroundcolor=:white, fontsize=24)
for (row, (n, box, t)) in enumerate((("p300a", true, "Finer cells in the frame, with the fault"), ("p300c", true, "Finer cells in the frame, fault removed"), ("k600s", false, "Fine cells everywhere (3.5 times the computing time)")))
    r = load(n); S, _ = means(r, 7.5, 20.); W = [(c = S[i, findfirst(>(0), r.vol[i, :]), 1]; c) for i in 1:r.nx]; xs = [r.x0 + (i - .5)/r.M for i in 1:r.nx]; J = [i for i in 1:r.nx-1 if .8 < xs[i] < 1.45 && W[i] < 0 <= W[i+1]]; back = isempty(J) ? NaN : xs[J[end]]
    ax = Axis(fig[row, 1]; aspect=DataAspect(), limits=(X..., Y...), title=@sprintf("%s: the stream returns to the wall at %.2f", t, back), titlealign=:left, titlefont=:regular, titlesize=28, titlecolor=INK, xticks=.3:.1:1.4, yticks=0:.1:.2, xticklabelcolor=GREY, yticklabelcolor=GREY)
    for q in (box ? (n, n * "_2") : (n,)); s = q == n ? r : load(q); x = [s.x0 + (i - .5)/s.M for i in 1:s.nx]; z = [(k - .5 - s.base)/s.M for k in 1:s.nz]; F = [s.vol[i, k] > 0 ? hypot(s.mid[i, k, 1], s.mid[i, k, 2], s.mid[i, k, 3])/s.U : NaN for i in 1:s.nx, k in 1:s.nz]
        I = q == n ? (1:s.nx) : (3:s.nx-2); K = q == n ? (1:s.nz) : (1:findlast(<(.2), z)); heatmap!(ax, x[I], z[K], F[I, K]; colormap=MAP, colorrange=(0, TOP), nan_color=q == n ? WALL : :transparent); end
    hx = [r.x0 + i/r.M for i in 0:r.nx]; hz = (r.zl .- r.base) ./ r.M; band!(ax, hx, fill(-1., length(hx)), hz; color=WALL); lines!(ax, hx, hz; color=INK, linewidth=1.5); box && lines!(ax, [.35, .35, 1.25, 1.25], [lin(hx, hz, .35), .2, .2, 0.]; color=INK, linestyle=:dash, linewidth=2)
    y = lin(hx, hz, back); lines!(ax, [back, back], [y, y + .05]; color=INK, linewidth=6); println(n, " ", back)
end
Colorbar(fig[1:3, 2]; colormap=MAP, limits=(0, TOP), label="speed / speed of the stream", height=Relative(.5), labelcolor=GREY, ticklabelcolor=GREY); save(ARGS[1], fig; px_per_unit=1)
