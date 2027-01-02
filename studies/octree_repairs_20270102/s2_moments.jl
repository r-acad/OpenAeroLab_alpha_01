# Rule S2a (calculation o2 of review O): the moment of a body must not depend on how its flat faces are cut into triangles.
# A slender box (chord 1, span 1.2, thickness 0.2) at 12 degrees in a stream, one mesh of fluid cells, two lists of
# triangles for the same surface: 12 triangles, and each face cut into n x n x 2 triangles.
using OctreeQ19, Printf
const G = OctreeQ19
function box(c, L, alpha, n)
    a = deg2rad(alpha); tri = G.Tri[]
    R(p) = (c[1] + cos(a) * p[1] + sin(a) * p[3], c[2] + p[2], c[3] - sin(a) * p[1] + cos(a) * p[3])
    function face(o, e1, e2)
        q(i, j) = R(o .+ e1 .* (i / n) .+ e2 .* (j / n))
        for i in 0:n-1, j in 0:n-1
            push!(tri, (q(i, j), q(i + 1, j), q(i + 1, j + 1))); push!(tri, (q(i, j), q(i + 1, j + 1), q(i, j + 1)))
        end
    end
    h = L ./ 2; X = (L[1], 0.0, 0.0); Y = (0.0, L[2], 0.0); Z = (0.0, 0.0, L[3]); lo = (-h[1], -h[2], -h[3])
    face(lo, Y, X); face(lo .+ Z, X, Y); face(lo, X, Z); face(lo .+ Y, Z, X); face(lo, Z, Y); face(lo .+ X, Y, Z)
    tri
end
results = []
for n in (1, 2, 4, 16)
    dx = 1 / 16
    spec = G.MeshSpec(domain=(4.0, 3.0, 2.5), levels=1, dx_finest=dx, faces=(:inlet, :outlet, :freestream, :freestream, :freestream, :freestream))
    tri = box((1.513, 1.507, 1.261), (1.0, 1.2, 0.2), 12.0, n)
    mesh = G.generate(tri, spec)
    cfg = G.test_case_config(spec; nu_lattice=0.02, u_lattice=0.05, precision=Float64)
    st = G.State(mesh, cfg, Float64); G.initialise_uniform!(st, 1.0, 0.05, 0.0, 0.0)
    for s in 1:400; G.advance!(st; collect=(s == 400)); end
    F = G.forces_newton(st); M = G.moments_newton(st); C = G.coefficients(st, F, M)
    push!(results, (n, F, M, mesh.counts["fluid_total"]))
    zero_tri = length(mesh.levels[end].cut_tri) == 0 ? 0 : count(==(0), mesh.levels[end].cut_tri)
    @printf("%5d triangles: fluid cells %d, cut links without a triangle %d, force (%.5e %.5e %.5e) N, moments about the box centre line (%.5e %.5e %.5e) N m; Cd %.4f Cl %.4f\n",
        length(tri), mesh.counts["fluid_total"], zero_tri, F..., M..., C[1], C[2])
end
ref = results[end]
for r in results[1:end-1]
    @printf("faces cut %d x %d: lift %+.4f %%, drag %+.4f %% of the finest list's; pitching moment %+.2f %% (centre of pressure moved by %+.4f chords)\n",
        r[1], r[1], 100 * (r[2][3] / ref[2][3] - 1), 100 * (r[2][1] / ref[2][1] - 1), 100 * (r[3][2] / ref[3][2] - 1), (r[3][2] - ref[3][2]) / hypot(ref[2][1], ref[2][3]))
end
scale = hypot(ref[2]...) * 1.0        # force times chord
@printf("rule S2a: largest difference of a moment from the finest list's, in parts of force times chord: %.2e (allowed 1e-5)\n", maximum(maximum(abs, r[3] .- ref[3]) for r in results) / scale)
