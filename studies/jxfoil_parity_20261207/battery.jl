# Forced transition: JXfoil's values for the cases of cases.txt (section, Re, x_tr upper, x_tr lower, incidences).
using JXfoil, Printf
dir = ARGS[1]
for line in eachline(ARGS[2])
    w = split(line); isempty(w) && continue
    af = load_airfoil(joinpath(dir, w[1] * ".dat")); re = parse(Float64, w[2]); xu = parse(Float64, w[3]); xl = parse(Float64, w[4]); as = parse.(Float64, w[5:end])
    res = try solve_coupled_polar_viscal(af, as; reynolds=re, ncrit=9.0, sweep_anchor=0.0, xtr_top=xu, xtr_bot=xl) catch e; println(line, " ERROR ", first(sprint(showerror, e), 120)); continue end
    for q in res
        @printf("%s %s %s %s %6.2f  %.4f %.5f %.4f  xtr %.4f %.4f %s\n", w[1], w[2], w[3], w[4], q.alpha_deg, q.cl, q.cd, q.cm_c4, q.top_xtr, q.bot_xtr, q.provenance.converged ? "" : "NOT CONVERGED")
    end
end
