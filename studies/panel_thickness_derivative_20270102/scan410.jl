# scan410.jl : lift of the closed-edge NACA 0015 at the angle of lift 0.410 against the thickness parameter, in fine steps, double-precision copy: is there a piece with slope +0.33?   julia --project=<double copy> scan410.jl
include(joinpath(@__DIR__, "..", "..", "TEMP_DELETEABLE", "ld1", "solvers", "low_speed_design", "section.jl"))
include(joinpath(@__DIR__, "..", "..", "memory", "project_docs", "_records", "2027-01-01_reviews", "L", "cases.jl"))
const f0 = section(zeros(NV)); const dT, dB = directions(f0); last_ = Ref((NaN, NaN))
for t in -2e-3:1e-4:2e-3
    r = solve_coupled_case_viscal(Airfoil("s", f0.x, f0.y .+ t.*dT), 4.15437896; check=:never, reynolds=RE, ncrit=NCRIT, model=JX_MODEL, viscal_tol=1e-10, viscal_max_iter=300)
    @printf("%+.4f  lift %.8f  slope to the one before %+.4f  stations %s  transition %.6f %.6f  %s\n", t, r.cl, (r.cl - last_[][2])/(t - last_[][1]), stations(r), r.top_xtr, r.bot_xtr, r.provenance.converged ? "" : "NOT CONVERGED"); last_[] = (t, r.cl); flush(stdout)
end
