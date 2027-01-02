# Rule S1e: the velocity slope in every cell of a box, for fields linear in space that fit the faces.
using OctreeQ19, Printf
const G = OctreeQ19
function worst(faces, periodic, field)
    spec = G.MeshSpec(domain=(8.0, 6.0, 6.0), periodic=periodic, levels=1, dx_finest=1.0, faces=faces)
    mesh = G.generate(G.Tri[], spec); cfg = G.test_case_config(spec; nu_lattice=0.02, u_lattice=0.05, precision=Float64)
    st = G.State(mesh, cfg, Float64); G.initialise!(st, p -> (1.0, field(p)...)); Lv = mesh.levels[1]; S = st.levels[1]
    e = 0.0; n = 0; o0 = (0.0, 0.0, 0.0); u0 = field(o0)
    G0 = ntuple(i -> (a = (i - 1) ÷ 3 + 1; b = (i - 1) % 3 + 1; field(ntuple(c -> c == a ? 1.0 : 0.0, 3))[b] - u0[b]), 9)
    for o in S.real_octs, k in 1:8
        Lv.kind[k, o] == G.K_FLUID || continue
        g = G.velocity_gradient(Lv, G.mirror_faces(faces), G.wall_faces(faces), S.u, k, Int(o)); n += 1
        e = max(e, maximum(abs, g .- G0))
    end
    e, n
end
g = [0.011 0.002 -0.003; 0.004 -0.006 0.005; -0.007 0.001 -0.005]
open6 = (:inlet, :outlet, :freestream, :freestream, :freestream, :freestream)
for (name, faces, per, f) in (("inlet, outlet, free stream: any linear field", open6, (false, false, false), p -> ntuple(b -> 0.01b + sum(g[a, b] * p[a] for a in 1:3), 3)),
        ("symmetry at y = 0: normal speed zero there", (:inlet, :outlet, :symmetry, :freestream, :freestream, :freestream), (false, false, false), p -> (0.01 + g[1, 1] * p[1] + g[3, 1] * p[3], g[2, 2] * p[2], 0.02 + g[1, 3] * p[1] + g[3, 3] * p[3])),
        ("slip at z = 6: normal speed zero there", (:inlet, :outlet, :freestream, :freestream, :freestream, :slip), (false, false, false), p -> (0.01 + g[1, 1] * p[1] + g[2, 1] * p[2], g[2, 2] * p[2], g[3, 3] * (p[3] - 6))),
        ("no slip at z = 0", (:inlet, :outlet, :freestream, :freestream, :noslip, :freestream), (false, false, false), p -> (0.01 * p[3], 0.004 * p[3], 0.002 * p[3])),
        ("ground at y = 0", (:inlet, :outlet, :ground, :freestream, :freestream, :freestream), (false, false, false), p -> (0.01 * p[2], 0.004 * p[2], 0.002 * p[2])))
    e, n = worst(faces, per, f); @printf("%-48s %4d cells, largest error of a slope %.2e\n", name, n, e)
end
