# picture_adjoint.jl <repo> <run folder with mesh_full.msgpack, field_*_full.msgpack> <adj_*.jls> <out.png> <section's name> : where a small push on the flow changes the lift and the drag most, from one exact solve each.
#   julia --startup-file=no --project=<repo>/third_party/JXfoil picture_adjoint.jl ...
include(joinpath(ARGS[1], "apps", "airfoil_web", "src", "server.jl")); using CairoMakie, Printf, Serialization; const IO_ = AirfoilWeb.AirfoilWire
const M = IO_.decode(read(joinpath(ARGS[2], "mesh_full.msgpack")), :msgpack); const R = deserialize(ARGS[3]); const INK = colorant"#1a1a19"
println(join(sort(collect(keys(M))), " "))
blocks = [(id=get(z, "id", "C"), ni=Int(z["ni"]), nj=Int(z["nj"]), x=reshape(Float64.(z["x"]), Int(z["ni"]), Int(z["nj"])), y=reshape(Float64.(z["y"]), Int(z["ni"]), Int(z["nj"]))) for z in get(M, "blocks", [M])]
sort!(blocks; by=b -> b.id == "C" ? 0 : 1); nc = sum((b.ni - 1)*(b.nj - 1) for b in blocks); println([(b.id, b.ni, b.nj) for b in blocks], " cells ", nc, "  unknowns ", length(R.yl))
quads(sel) = begin
    pts = Point2f[]; val = Int[]; c = 0
    for b in blocks, i in 1:b.ni-1, j in 1:b.nj-1                                           # the solver's order: outwards from the surface first
        c += 1; p = (Point2f(b.x[i,j], b.y[i,j]), Point2f(b.x[i+1,j], b.y[i+1,j]), Point2f(b.x[i+1,j+1], b.y[i+1,j+1]), Point2f(b.x[i,j+1], b.y[i,j+1])); any(sel, p) || continue; append!(pts, p); push!(val, c)
    end; pts, val
end
const X0, X1, Y0, Y1 = -0.75, 1.75, -0.72, 0.78; pts, cells = quads(p -> X0 - .1 < p[1] < X1 + .1 && Y0 - .1 < p[2] < Y1 + .1); F = [CairoMakie.GeometryBasics.QuadFace(4k - 3, 4k - 2, 4k - 1, 4k) for k in 1:length(cells)]; msh = CairoMakie.GeometryBasics.Mesh(pts, F)
push_(y) = [hypot(y[5c-4], y[5c-3]) for c in 1:nc]; A = R.a
C = blocks[1]; nw = Int(M["wake_cells_per_side"]); W = nw+1:C.ni-nw; foil = [Point2f(C.x[i,1], C.y[i,1]) for i in W]; speed = [hypot(R.q[5c-4], R.q[5c-3]) for c in 1:nc]
fig = Figure(size=(1500, 2620), backgroundcolor=:white, fontsize=26); Label(fig[0, 1:2], "Where a small push on the flow matters"; fontsize=42, font=:bold, halign=:left, tellwidth=false)
draw(row, v, map_, range_, ttl, lab; kw...) = begin
    a = Axis(fig[row, 1]; aspect=DataAspect(), title=ttl, titlealign=:left, titlefont=:regular, titlesize=30); col = repeat(v[cells]; inner=4); h = mesh!(a, msh; color=col, colormap=map_, colorrange=range_, shading=NoShading, kw...)
    poly!(a, foil; color=:white, strokecolor=INK, strokewidth=2.5); limits!(a, X0, X1, Y0, Y1); hidedecorations!(a); hidespines!(a); Colorbar(fig[row, 2], h; label=lab, width=26); a
end
draw(1, speed, :Blues, (0, 1.9), @sprintf("The settled flow: speed, %s at %g degrees", ARGS[5], A), "speed / free stream")
sc(y) = (v = push_(y); s = sort(v[cells]); v ./ s[round(Int, .995length(s))])
draw(2, log10.(max.(sc(R.yl), 1e-6)), :Oranges, (-2.5, 0), "Effect of a push on the lift", "share of the largest effect", )
draw(3, log10.(max.(sc(R.yd), 1e-6)), :Oranges, (-2.5, 0), "Effect of a push on the drag", "share of the largest effect")
for r in 2:3; c = contents(fig[r, 2])[1]; c.ticks = (-2:0, ["1 %", "10 %", "100 %"]); end
Label(fig[4, 1:2], "One solve for the lift and one for the drag, through the solver's own equations: no pairs of runs.\nDark: where the flow is most sensitive.\nThe dark line ahead of the nose is the air that will flow along the surface."; fontsize=26, color=colorant"#5a5a58", halign=:left, justification=:left, tellwidth=false)
save(ARGS[4], fig)
