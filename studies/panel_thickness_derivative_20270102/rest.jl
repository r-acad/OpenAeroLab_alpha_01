# rest.jl <label> : the five points without a derivative and the reviewer's other six (E1 to E3). Prints lift, moment and their derivatives by thickness, a bump on top and incidence.   julia --project=<JXfoil> rest.jl <label>
include(joinpath(@__DIR__, "..", "..", "memory", "project_docs", "_records", "2027-01-01_reviews", "L", "cases.jl")); const DOUBLE = length(ARGS) > 1; const TOL = DOUBLE ? (; viscal_tol=1e-10, viscal_max_iter=300) : (;)
const MORE = [("NACA 0015 Re 3e6 lift 0.400 free", () -> naca4_airfoil(15), 4.0477, nothing, (; reynolds=3e6)), ("NACA 0015 Re 3e6 lift 0.402 free", () -> naca4_airfoil(15), 4.0680, nothing, (; reynolds=3e6))]
for (name, make, a, fl, kw) in vcat(CASES, MORE)
    f = make(); n = length(f.x); dT, dB = directions(f); S(v) = flap(Airfoil(f.name, f.x, f.y .+ v[1].*dT .+ v[2].*dB), fl); t = time(); r = solve_coupled_case_viscal(S((0., 0.)), a; check=:never, kw..., TOL...)
    g = viscal_derivatives(flap(dual_airfoil(f, zeros(n, 2), hcat(dT, dB); extra=1), fl), dual_scalar(a, 3, 3), r; kw..., TOL..., deriv_tol=DOUBLE ? 1e-9 : 1e-5, deriv_max_iter=120)
    @printf("%-42s %-8s conv %-5s %-22s C_L %.8f %s %s  %.0f s\n", name, ARGS[1], r.provenance.converged, g.status, r.cl, g.state === nothing ? "-" : join([@sprintf("%+.9f", v) for v in jx_gradient(g.cl)], " "), g.state === nothing ? "-" : join([@sprintf("%+.9f", v) for v in jx_gradient(g.cm)], " "), time() - t); flush(stdout)
end
