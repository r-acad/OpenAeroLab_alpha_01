# Rule S0b: cases that no repair should touch. Prints a fingerprint of the whole state and of the force; run on main and on the
# repaired tree and compare the lines. Sphere, 10 cells in the diameter, two cell sizes, 64 and 32 bit.
using OctreeQ19, Printf, SHA
const G = OctreeQ19
include(joinpath(pkgdir(OctreeQ19), "..", "..", "tools", "tests", "q19_octree_geometry_helpers.jl"))
function go(label, faces, periodic, sigma, sgs, T; D=10, U=0.06, steps=30)
    c = (20.0, 20.0, 20.0); tri = sphere_tris(12, 24; r=D / 2, c)
    spec = G.MeshSpec(domain=(48.0, 40.0, 40.0), periodic=periodic, levels=2, dx_finest=1.0, faces=faces, band_fine=4, band=4)
    mesh = G.generate(tri, spec)
    cfg = G.test_case_config(spec; nu_lattice=0.01, u_lattice=U, precision=T, hrr_sigma=sigma, sgs=sgs)
    st = G.State(mesh, cfg, T); G.initialise_uniform!(st, 1.0, U, 0.0, 0.0)
    for s in 1:steps; G.advance!(st; collect=s == steps); end
    h = SHA.SHA256_CTX(); for S in st.levels, a in (S.u, S.rho); SHA.update!(h, collect(reinterpret(UInt8, vec(a)))); end
    F = G.forces_newton(st)
    @printf("%-58s %s cells %d, state %s, force %s\n", label, T, mesh.counts["fluid_total"], bytes2hex(SHA.digest!(h))[1:16], join(string.(reinterpret(UInt64, F); base=16), " ")); flush(stdout)
end
p6 = ntuple(_ -> :periodic, 6); open6 = (:inlet, :outlet, :freestream, :freestream, :freestream, :freestream)
for T in (Float64, Float32)
    go("periodic, settings of the app", p6, (true, true, true), 0.98, :wale, T)
    go("periodic, plain collision", p6, (true, true, true), 1.0, :none, T)
    go("inlet, outlet, freestream, plain collision", open6, (false, false, false), 1.0, :none, T)
    go("inlet, outlet, freestream, settings of the app (may differ)", open6, (false, false, false), 0.98, :wale, T)
end
