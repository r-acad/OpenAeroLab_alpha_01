# meas_trans.jl: the panel method with transition put where the Langley tunnel measured it on the NLF(1)-0416 (TP-1861 fig. 9(d), Re 4e6), at the measured lift: drag for the last laminar orifice, the middle and the first turbulent orifice, against N = 9 and against the measured drag at that lift
using JXfoil, Printf
include("cases.jl")
const D = sort([(parse(Float64, r[5]), parse(Float64, r[6])) for r in (split(l, ',') for l in eachline(joinpath(@__DIR__, "../stall_test_set_20261227/measured_drag.csv")) if startswith(l, "nlf0416"))  if r[2] == "free"])
md(cl) = (i = findfirst(j -> D[j][1] <= cl <= D[j+1][1], 1:length(D)-1); i === nothing ? NaN : D[i][2] + (D[i+1][2] - D[i][2])*(cl - D[i][1])/(D[i+1][1] - D[i][1]))
file, re, _ = CASES["nlf0416"]; const f = JXfoil.Airfoil("nlf", pts(joinpath(@__DIR__, file))...)
function drag(cl, n, xu, xl)
    S = nothing; run(a) = (r = JXfoil.solve_coupled_case_viscal(f, a; reynolds=re, ncrit=n, xtr_top=xu, xtr_bot=xl, (S === nothing ? (;) : (; continuation_seed=S))...); S = r; r); a0 = (cl - .47)/.115; a1 = a0 + .4; r0 = run(a0); r1 = run(a1)
    for _ in 1:8; abs(r1.cl - cl) < 3e-4 && break; a = a1 + (cl - r1.cl)*(a1 - a0)/(r1.cl - r0.cl); a0, r0 = a1, r1; a1 = a; r1 = run(a1); end; r1; end
for (cl, u, l) in ((.56, (.35, .40), (.55, .60)), (.675, (.30, .35), (.60, .65)))
    r9 = drag(cl, 9., 1., 1.); r = [drag(cl, 14., x...) for x in ((u[1], l[1]), (sum(u)/2, sum(l)/2), (u[2], l[2]))]; m = md(cl)
    @printf("lift %.3f measured drag %.5f | N 9: %.5f (%+.1f %%), transition %.3f %.3f | at the measured points: laminar orifices %.5f (%+.1f %%), middle %.5f (%+.1f %%), turbulent orifices %.5f (%+.1f %%); got %.3f %.3f\n", cl, m, r9.cd, 100*(r9.cd/m - 1), r9.top_xtr, r9.bot_xtr, r[1].cd, 100*(r[1].cd/m - 1), r[2].cd, 100*(r[2].cd/m - 1), r[3].cd, 100*(r[3].cd/m - 1), r[2].top_xtr, r[2].bot_xtr)
end
