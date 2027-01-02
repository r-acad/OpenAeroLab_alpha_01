# Rule S3a (checks o7 and o8 of review O): meshes only. (7) Which cell size is left under a body near the ground. (8) The test that decides
# on which side of the surface the body lies, for a body that spans a periodic axis.
using OctreeQ19, Printf
const G = OctreeQ19
function boxtris(lo, hi; order=(1, 2, 3, 4, 5, 6))
    v = [(x, y, z) for z in (lo[3], hi[3]) for y in (lo[2], hi[2]) for x in (lo[1], hi[1])]; tri = G.Tri[]
    f6 = ((1, 3, 7, 5), (2, 6, 8, 4), (1, 5, 6, 2), (3, 4, 8, 7), (1, 2, 4, 3), (5, 7, 8, 6))
    for q in order; f = f6[q]; push!(tri, (v[f[1]], v[f[2]], v[f[3]])); push!(tri, (v[f[1]], v[f[3]], v[f[4]])); end
    tri
end
println("(7) box 1.6 x 0.4 high x 0.8 m, gap to the y = 0 face 0.1 m, finest cell 0.025 m asked, 1 to 5 levels")
for cond in (:ground, :symmetry), L in (1, 3, 4, 5)
    dx1 = 0.025 * 2.0^(L - 1); n(x) = (c = ceil(Int, x / dx1); (c + c % 2) * dx1)
    spec = G.MeshSpec(domain=(n(6.4), n(3.2), n(3.2)), levels=L, dx_finest=0.025, band_fine=4, band=3, faces=(:inlet, :outlet, cond, :freestream, :freestream, :freestream))
    mesh = G.generate(boxtris((2.0, 0.1, 1.2), (3.6, 0.5, 2.0)), spec)
    # cell size found on a grid of points in the gap under the body
    dxs = Dict{Float64,Int}(); none = 0
    for x in 2.05:0.1:3.55, z in 1.25:0.1:1.95, y in (0.0125, 0.0375, 0.0625, 0.0875)
        l, s = G.locate_leaf(mesh, (x, y, z)); l == 0 && (none += 1; continue)
        k = mesh.levels[l].kind[G.slot_k(s), G.slot_oct(s)]
        key = k == G.K_FLUID ? mesh.levels[l].dx : -mesh.levels[l].dx; dxs[key] = get(dxs, key, 0) + 1
    end
    println("  face $cond, $L levels: gap cells by size (negative: solid, the gap is closed there) ", join(["$(round(k; digits=4)) m: $(v)" for (k, v) in sort(collect(dxs); by=first)], ", "), none > 0 ? ", no cell $none" : "",
            "; wall cells per level ", [length(Lv.cut_slot) for Lv in mesh.levels], "; leak cells ", mesh.counts["reports"]["leak_cells"], ", cells of the band left coarse at open faces ", mesh.counts["reports"]["body_cells_coarsened_at_open_faces"])
end
println("(8) a box through a periodic y axis, sticking out at both ends; the same surface with the faces listed in two orders")
for (lab, order) in (("end caps last", (1, 2, 5, 6, 3, 4)), ("end caps first", (3, 4, 1, 2, 5, 6)))
    spec = G.MeshSpec(domain=(6.4, 1.6, 3.2), periodic=(false, true, false), levels=3, dx_finest=0.05, band_fine=4, band=3, faces=(:inlet, :outlet, :periodic, :periodic, :slip, :slip))
    mesh = G.generate(boxtris((2.0, -1.0, 1.0), (3.6, 2.6, 2.2); order), spec)
    println("  $lab: cells per level ", [(p["fluid"], p["solid"]) for p in mesh.counts["per_level"]], " (fluid, solid); wall cells per level ", [length(Lv.cut_slot) for Lv in mesh.levels])
end
println("rule S3b: the same box 0.1 m behind the inlet face")
for L in (3, 5)
    dx1 = 0.025 * 2.0^(L - 1); n(x) = (c = ceil(Int, x / dx1); (c + c % 2) * dx1)
    spec = G.MeshSpec(domain=(n(6.4), n(3.2), n(3.2)), levels=L, dx_finest=0.025, band_fine=4, band=3, faces=(:inlet, :outlet, :freestream, :freestream, :freestream, :freestream))
    mesh = try G.generate(boxtris((0.1, 1.2, 1.2), (1.7, 1.6, 2.0)), spec) catch e; println("  $L levels: refused: ", sprint(showerror, e)); continue end
    println("  $L levels: cells of the band left coarse at open faces ", mesh.counts["reports"]["body_cells_coarsened_at_open_faces"])
end
