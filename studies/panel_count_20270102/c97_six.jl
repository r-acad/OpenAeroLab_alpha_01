# c97_six.jl : hydrofoil C97 at its six conditions with the panel method, as on the page hydrofoil_three_solvers (strips at 0.01 chord): XFOIL's row against the wake sources counted. Angle and lowest pressure at the required lift.
#   julia --project=<JXfoil of branch closed-edge> c97_six.jl
using JXfoil, Printf
include(joinpath(@__DIR__, "points_fn.jl"))      # points(file): outline turned to the nose-to-tail line, chord 1 (from count.jl)
const D = joinpath(@__DIR__, "..", "..", "TEMP_DELETEABLE", "val1", "Validation", "hydrofoil_and_cavitation", "hydrofoil_three_solvers")
tab(f) = [parse.(Float64, split(l, ',')) for l in eachline(joinpath(D, "reference", f)) if !startswith(l, '#') && !startswith(l, 'c')]
const LOW, OLD = tab("at_the_lift.csv"), tab("at_the_lift_panel_method.csv")
low(r) = 1 - maximum(maximum(s.ue)^2 for s in (r.upper, r.lower))      # from the speed at the edge of the layer, unit free stream
for c in 1:6, (name, m) in (("XFOIL's equations", BLModelParams(equations=:xfoil)), ("edge_wake off", BLModelParams(edge_wake=false)), ("edge_wake on", BLModelParams())), np in (160, 320)
    p = repanel_airfoil(points(joinpath(D, "setup", "condition_$c.dat")); npan=np); _, cl, re, ang, cp = LOW[c]; t = time()
    r = solve_coupled_case_viscal_cl(p, cl; reynolds=1e6re, ncrit=9., model=m, xtr_top=.01, xtr_bot=.01, repanel=false, cl_tol=5e-4, max_outer=8)
    @printf("condition %d lift %.2f  %-18s %d panels: angle %.4f (to the outline's own chord)  lift %.5f  lowest pressure %.4f  %s  | tables: low-speed %.4f %.4f, panel method %.4f %.4f  %.0f s\n", c, cl, name, np, r.alpha_deg, r.cl, low(r), r.provenance.converged ? "" : "NOT SETTLED", ang, cp, OLD[c][4], OLD[c][5], time() - t); flush(stdout)
end
