# patch_vortex.jl <output folder> : a vortex carried through a patch of finer cells in the turbulence box, beside the same flow on coarse cells and on fine cells everywhere; the flow of checks/test_patch.jl (part vortex) with the fields stored
#   from the repository's folder:  julia --project=solvers/pbcav_s1030/src/pbcav --threads=4 Validation/lattice_boltzmann/box_patch_consistency/setup/patch_vortex.jl my_results
using Printf; const REPO = get(ENV, "LBM_REPOSITORY", normpath(joinpath(@__DIR__, "..", "..", "..", ".."))); const BOX = joinpath(REPO, "solvers", "turbulence_box"); include(joinpath(BOX, "hbox.jl")); using .HBox; include(joinpath(BOX, "patch.jl")); using .Patches
const PT = Patches; const OUT = ARGS[1]; mkpath(OUT); const nx, ny, nz, U, R, G, x0, z0, nu = 96, 4, 52, .08, 6., .024, 20., 26., 1e-3
f(x, z) = (u = U; w = 0.; for m in -1:1; dx = x - x0 - m*nx; dz = z - z0; e = G/R*exp((1 - (dx^2 + dz^2)/R^2)/2); u += e*dz; w -= e*dx; end; (u, 0., w, 0.))      # no net turning, greatest swirling speed G
box(q, nu, u2) = HBox.setup(; nx=q*nx, ny, nz=q*nz, zl=fill(2. * q, q*nx + 1), zu=fill(q*(nz - 2.), q*nx + 1), nu, friction=(false, false), sgs=:none, mix=0., u2, T=Float64)
vel(s, d) = reshape(Array(s.ua), Int(s.p.nx), Int(s.p.ny), Int(s.p.nz), 4)[:, 2, :, d]
coarse = box(1, nu, f); fine = box(2, 2nu, (x, z) -> f(x/2, z/2)); L = PT.first_level(box(1, nu, f)); PT.add!(L, 33, 64, 36, x -> 2.; u2=f, friction=(false, false), sgs=:none, mix=0.); PT.start!(L)
fields() = (("coarse", coarse, 1, 0., 0.), ("fine", fine, 2, 0., 0.), ("patch", L[1].s, 1, 0., 0.), ("patch", L[2].s, 2, Float64(L[2].i0), Float64(L[2].k0)))
open(joinpath(OUT, "vortex.csv"), "w") do o; println(o, "box,time,x,z,size,swirl,w")
    for q in 0:2
        if q > 0; n = round(Int, 28/U); HBox.step!(coarse, n); HBox.step!(fine, 2n); PT.steps!(L, n); end
        for (name, s, m, i0, k0) in fields(); u = vel(s, 1); w = vel(s, 3); for i in axes(u, 1), k in axes(u, 2); s.vol[i, k] > 0 || continue; x = i0 + (i - .5)/m; z = k0 + (k - .5)/m
            @printf(o, "%s,%d,%.2f,%.2f,%.1f,%.5f,%.5f\n", name, q, x, z, 1/m, hypot(u[i, k] - U, w[i, k])/G, w[i, k]/G); end; end
        println("time ", q); flush(stdout); end; end
println("done")
