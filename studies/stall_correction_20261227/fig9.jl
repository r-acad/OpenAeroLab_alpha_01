# fig9.jl <page 15 of arXiv 2610.33268 as svg>: the points of its figure 9 (NLF(1)-0416, Re 4e6), lift against angle, tripped and smooth, taken from the vector drawing; writes paper_fig9.csv.
using Printf
nums(s) = parse.(Float64, [m.match for m in eachmatch(r"-?\d+\.?\d*(?:e-?\d+)?", s)])
P = NamedTuple[]
for m in eachmatch(r"<path ([^>]*?)/>"s, read(ARGS[1], String))
    a = m[1]; d = match(r"\bd=\"([^\"]*)\"", a); d === nothing && continue; q = nums(d[1]); length(q) < 4 && continue
    X = q[1:2:end]; Y = q[2:2:end]; t = match(r"transform=\"matrix\(([^)]*)\)", a); T = t === nothing ? [1., 0, 0, 1, 0, 0] : nums(t[1])
    x = T[1] .* X .+ T[3] .* Y .+ T[5]; y = T[2] .* X .+ T[4] .* Y .+ T[6]; c = match(r"stroke=\"rgb\(([^)]*)\)", a); w = match(r"stroke-width=\"([^\"]*)", a)
    push!(P, (x=(minimum(x) + maximum(x))/2, y=(minimum(y) + maximum(y))/2, dx=maximum(x) - minimum(x), dy=maximum(y) - minimum(y), color=c === nothing ? "" : c[1], fill=occursin("fill=\"none\"", a), n=length(X)))
end
kind(p) = p.color == "100%, 0%, 0%" ? "corrected" : p.color == "0%, 0%, 100%" ? "plain" : p.n > 10 && abs(p.dx - p.dy) < .05 ? "measured" : ""
F = sort([p for p in P if p.dx > 60 && p.dy > 60 && p.dx < 300], by=p -> (round(p.y), p.x)); boxes = unique(p -> (round(p.x), round(p.y)), F); foreach(b -> println("frame ", b), boxes)
ticks = [p for p in P if p.color == "0%, 0%, 0%" && p.dx > .5 && p.dx < 3 && p.dy < .01]
open("paper_fig9.csv", "w") do io
    println(io, "case,series,alpha,CL")
    axes = sort([b for b in boxes if b.x > 200 && b.x < 210], by=b -> b.y)      # the two frames at the left
    for (b, case) in ((axes[1], "tripped"), (axes[2], "smooth"))
        x0, x1 = b.x - b.dx/2, b.x + b.dx/2; ty = sort(unique(round.([p.y for p in ticks if x0 - 5 < p.x < x0 + 1 && b.y - b.dy/2 - .1 <= p.y <= b.y + b.dy/2 + .1], digits=3)), rev=true)
        println(case, ": ", length(ty), " ticks ", ty); sc = 2.0/(ty[1] - ty[end])
        for p in P; k = kind(p); isempty(k) && continue; p.dx < 6 || continue; (x0 - .5 <= p.x <= x1 + .5 && b.y - b.dy/2 <= p.y <= b.y + b.dy/2 + .5) || continue; al = 20*(p.x - x0)/(x1 - x0); cl = sc*(ty[1] - p.y); abs(al - 9.98) < .02 && cl < .5 && continue      # the last: the legend
            println(io, case, ',', k, ',', @sprintf("%.3f,%.4f", al, cl)); end
    end
end
