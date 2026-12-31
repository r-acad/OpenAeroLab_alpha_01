# Mach number (stage 2): JXfoil's values for the cases of cases_mach.txt (section, Re, Mach, x_tr upper, x_tr lower, incidences),
# one line per incidence in the format of xfoil_case.sh.
#   julia --startup-file=no --project=<JXfoil> battery_mach.jl <sections dir> cases_mach.txt
using JXfoil, Printf
dir = ARGS[1]
for line in eachline(ARGS[2])
    w = split(line); isempty(w) && continue
    af = load_airfoil(joinpath(dir, w[1] * ".dat")); re = parse(Float64, w[2]); m = parse(Float64, w[3]); xu = parse(Float64, w[4]); xl = parse(Float64, w[5]); as = parse.(Float64, w[6:end])
    println("# ", line)
    res = try solve_coupled_polar_viscal(af, as; reynolds=re, ncrit=9.0, sweep_anchor=0.0, xtr_top=xu, xtr_bot=xl, mach=m) catch e; println("ERROR ", first(sprint(showerror, e), 160)); continue end
    for q in res
        @printf("a %7.3f  CL %7.4f  Cm %7.4f  CD %8.5f  xtr %6.4f %6.4f  %s\n", q.alpha_deg, q.cl, q.cm_c4, q.cd, q.top_xtr, q.bot_xtr, q.provenance.converged ? "" : "NOT CONVERGED " * string(q.provenance.status))
    end
    flush(stdout)
end
