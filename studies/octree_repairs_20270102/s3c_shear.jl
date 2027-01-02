# Rule S3c: plane shear flow along a wall with a patch of finer cells standing on it, so that the seam crosses the wall. The far face
# is a free stream at speed U that acts half a coarse cell outside it (finding 14 of review O), so the exact flow is u_x = U z / (H + dx1/2).
# The exact flow is the start; whatever the seams do wrong shows as a drift from it (after o3_couette_seam.jl of review O).
using OctreeQ19, Printf
const G = OctreeQ19
function couette(nu_f, axis, levels; U=0.02, n=32.0, steps=3000, sigma=0.98)
    other = axis == 3 ? 2 : 3; dxc = 2.0^(levels - 1)
    dom = ntuple(a -> a == axis ? n : a == 1 ? 32.0 : 16.0, 3); per = ntuple(a -> a != axis, 3)
    lo = (8.0, 0.0, 0.0); hi = ntuple(a -> a == 1 ? 20.0 : a == axis ? 8.0 : 16.0, 3)
    faces = axis == 3 ? (:periodic, :periodic, :periodic, :periodic, :noslip, :freestream) : (:periodic, :periodic, :ground, :freestream, :periodic, :periodic)
    spec = G.MeshSpec(domain=dom, periodic=per, levels=levels, dx_finest=1.0, band_fine=4, band=3, faces=faces, regions=[G.Region(:box, levels; lo=lo, hi=hi)])
    mesh = G.generate(G.Tri[], spec); cfg = G.test_case_config(spec; nu_lattice=nu_f, u_lattice=U, precision=Float64, hrr_sigma=sigma)
    st = G.State(mesh, cfg, Float64); st.u_inlet = U; exact(z) = U * z / (n + dxc / 2)
    G.initialise!(st, p -> (1.0, exact(p[axis]), 0.0, 0.0))
    for _ in 1:steps; G.advance!(st); end
    err = 0.0; cross = 0.0; onwall = 0
    for (l, Lv) in enumerate(mesh.levels), o in st.levels[l].real_octs, c in 1:8
        Lv.kind[c, o] == G.K_FLUID || continue
        S = st.levels[l]; z = G.slot_centre(Lv, G.slot_id(c, o))[axis]
        l == levels && G.slot_cell(Lv, G.slot_id(c, o))[axis] == 0 && (onwall += 1)
        err = max(err, abs(S.u[c, 1, o] - exact(z))); cross = max(cross, abs(S.u[c, 2, o]), abs(S.u[c, 3, o]))
    end
    100err / U, 100cross / U, onwall, st.scaling.tau
end
for axis in (3, 2), levels in (2, 3), nu_f in (0.02, 0.05, 0.12)
    e, c, w, tau = couette(nu_f, axis, levels)
    @printf("%s, %d levels, relaxation time of the finest cells %.3f: largest error %.2e %% of the far speed, cross flow %.1e %%, finest cells on the wall %d\n", axis == 3 ? "no-slip face" : "ground", levels, tau[end], e, c, w); flush(stdout)
end
