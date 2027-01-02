# rest_quot.jl : central differences of plain solves of the double-precision copy for the points where the copy gives no derivative itself (rule E2, second half): lift and moment by thickness, bump on top, incidence, at several steps.
# Beside each quotient: whether the transition stations are the same on both sides (a jump of a station makes a kink).      julia --project=<double copy> rest_quot.jl
include(joinpath(@__DIR__, "..", "..", "memory", "project_docs", "_records", "2027-01-01_reviews", "L", "cases.jl"))
const MORE = [("NACA 0015 Re 3e6 lift 0.402 free", () -> naca4_airfoil(15), 4.0680, nothing, (; reynolds=3e6))]
for (name, make, a, fl, kw) in vcat(filter(c -> occursin("4418", c[1]) || occursin("flap", c[1]), CASES), MORE)
    f = make(); dT, dB = directions(f); solve(v) = solve_coupled_case_viscal(flap(Airfoil(f.name, f.x, f.y .+ v[1].*dT .+ v[2].*dB), fl), a + v[3]; check=:never, kw..., viscal_tol=1e-10, viscal_max_iter=300)
    for k in 1:3, h in (k == 3 ? (4e-2, 2e-2, 1e-2, 5e-3, 2e-3) : (8e-3, 4e-3, 2e-3, 1e-3, 5e-4))
        e = zeros(3); e[k] = h; p = solve(e); m = solve(-e); ok = p.provenance.converged && m.provenance.converged
        @printf("%-38s %-12s step %.0e  lift %+.7f  moment %+.7f  %s %s\n", name, DIRS[k], h, (p.cl - m.cl)/2h, (p.cm_c4 - m.cm_c4)/2h, ok ? "" : "NOT CONVERGED", stations(p) == stations(m) ? "same stations" : "stations differ"); flush(stdout)
    end
end
