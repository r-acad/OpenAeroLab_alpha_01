# The shear flow of test G2.8 started from the uniform stream: where does it settle? (reviewer R's finding on slopes that read never-written cells)
using OctreeQ19, Printf
const G = OctreeQ19
U = 0.05; n = 32; top = n + 1.0
spec = G.MeshSpec(domain=(16.0, 16.0, Float64(n)), periodic=(true, true, false), levels=2, dx_finest=1.0, band_fine=4, band=3,
                  faces=(:periodic, :periodic, :periodic, :periodic, :noslip, :freestream), regions=[G.Region(:box, 2; lo=(0.0, 0.0, 8.0), hi=(16.0, 16.0, 24.0))])
mesh = G.generate(G.Tri[], spec)
worst(st) = maximum(abs(st.levels[l].u[c, 1, o] - U * G.slot_centre(mesh.levels[l], G.slot_id(c, o))[3] / top) for l in 1:2 for o in st.levels[l].real_octs for c in 1:8 if mesh.levels[l].kind[c, o] == G.K_FLUID) / U
for (nu, which) in ((1 / 3, "coarse cells"), (1 / 6, "fine cells"), (0.05, "no cells"))
    st = G.State(mesh, G.test_case_config(spec; nu_lattice=nu, u_lattice=U, precision=Float64), Float64); st.u_inlet = U
    G.initialise!(st, p -> (1.0, U, 0.0, 0.0))
    marks = nu < 0.1 ? (5000, 20000) : (1500, 5000); s = 0
    for m in marks; while s < m; G.advance!(st); s += 1; end; @printf("relaxation time 1 in the %-12s  started from the uniform stream, after %5d steps off by at most %.3e of the stream\n", which, s, worst(st)); flush(stdout); end
end
