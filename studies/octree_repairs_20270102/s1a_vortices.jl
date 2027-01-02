# Rule S1a (the calculation o1 of review O with the difference printed in full): is the symmetry plane a true mirror?
# Taylor-Green vortex in the x-y plane. In the full box (periodic, 2N cells in y) the planes y = 0 and y = N are
# exact planes of symmetry of the flow, so a half box (N cells) with a symmetry face on each must give the same numbers
# as the full box, to rounding. Both are also compared with the exact decay exp(-2 nu k^2 t) of the velocity.
using OctreeQ19, Printf
const G = OctreeQ19
function run(N, half; nu, sigma, sgs, steps, U0=0.02, cond=:symmetry)
    ny = half ? N : 2N; nx = 2N; nz = 4
    spec = G.MeshSpec(domain=(Float64(nx), Float64(ny), Float64(nz)), periodic=(true, !half, true), levels=1, dx_finest=1.0,
        faces=half ? (:periodic, :periodic, cond, cond, :periodic, :periodic) : ntuple(_ -> :periodic, 6))
    mesh = G.generate(G.Tri[], spec)
    cfg = G.test_case_config(spec; nu_lattice=nu, precision=Float64, hrr_sigma=sigma, sgs=sgs)
    st = G.State(mesh, cfg, Float64); k = pi / N
    G.initialise!(st, p -> (1 + 3 * (U0^2 / 4) * (cos(2k * p[1]) + cos(2k * p[2])), U0 * sin(k * p[1]) * cos(k * p[2]), -U0 * cos(k * p[1]) * sin(k * p[2]), 0.0))
    for _ in 1:steps; G.advance!(st); end
    u = zeros(nx, ny, 3); S = st.levels[1]; Lv = mesh.levels[1]
    for o in S.real_octs, c in 1:8
        Lv.kind[c, o] == G.K_FLUID || continue
        p = G.slot_centre(Lv, G.slot_id(c, o)); i = floor(Int, p[1]) + 1; j = floor(Int, p[2]) + 1
        floor(Int, p[3]) == 0 || continue
        for a in 1:3; u[i, j, a] = S.u[c, a, o]; end
    end
    dec = U0 * exp(-2nu * k^2 * steps)
    exact = [(x = i - 0.5; y = j - 0.5; a == 1 ? dec * sin(k * x) * cos(k * y) : a == 2 ? -dec * cos(k * x) * sin(k * y) : 0.0) for i in 1:nx, j in 1:ny, a in 1:3]
    u, exact, dec, G.total_mass(st) / st.mass0 - 1
end
println("half box with symmetry faces against the full box; numbers in per cent of the present velocity amplitude")
for (label, sigma, sgs) in (("plain collision (sigma 1, no subgrid model)", 1.0, :none), ("the app's settings (sigma 0.98, WALE)", 0.98, :wale))
    println(label)
    for (N, nu) in ((8, 0.05), (16, 0.05), (32, 0.05))
        steps = round(Int, 0.25 / (2nu * (pi / N)^2))
        h, ex, dec, dm = run(N, true; nu, sigma, sgs, steps); f, exf, = run(N, false; nu, sigma, sgs, steps)
        d = h .- f[:, 1:N, :]
        @printf("  N %2d (%4d steps): largest difference half - full %.2e, in the first cell row %.2e, mid row %.2e | error against the exact solution: half %.4f, full %.4f | full box's own asymmetry %.1e | mass %.1e\n",
            N, steps, 100maximum(abs, d) / dec, 100maximum(abs, d[:, 1, :]) / dec, 100maximum(abs, d[:, N÷2, :]) / dec, 100maximum(abs, h .- ex) / dec, 100maximum(abs, f .- exf) / dec,
            maximum(abs, f[:, 1:N, 1] .- f[:, 2N:-1:N+1, 1]) / dec, dm)
    end
end
