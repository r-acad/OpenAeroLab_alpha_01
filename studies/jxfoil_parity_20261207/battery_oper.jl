# Operating modes (stage 3): JXfoil's values for the cases of cases_oper.txt (section, Re, Mach, x_tr upper, x_tr lower, type,
# A or C, values), one line per point in the format of xfoil_oper.sh. Re = 0: inviscid.
#   julia --startup-file=no --project=<JXfoil> battery_oper.jl <sections dir> cases_oper.txt
using JXfoil, Printf
dir = ARGS[1]
show1(q) = @printf("a %7.3f  CL %7.4f  Cm %7.4f  CD %8.5f  xtr %6.4f %6.4f  Re %.4e %s\n", q.alpha_deg, q.cl, q.cm_c4, q.cd, q.top_xtr, q.bot_xtr, q.reynolds, q.provenance.converged ? "" : "NOT CONVERGED " * string(q.provenance.status))
for line in eachline(ARGS[2])
    w = split(line); isempty(w) && continue
    af = load_airfoil(joinpath(dir, w[1] * ".dat")); re = parse(Float64, w[2]); m = parse(Float64, w[3]); xu = parse(Float64, w[4]); xl = parse(Float64, w[5])
    ty = parse(Int, w[6]); byc = w[7] == "C"; vs = parse.(Float64, w[8:end])
    println("# ", line)
    try
        if re == 0
            for v in vs
                r = byc ? solve_inviscid_case_cl(af, v; mach = m, type = ty) : solve_inviscid_case(af, v; mach = m, type = ty)
                @printf("a %7.3f  CL %7.4f  Cm %7.4f  inviscid\n", r.alpha_deg, r.cl, r.cm_c4)
            end
        elseif byc
            foreach(show1, solve_coupled_polar_viscal_cl(af, vs; reynolds = re, ncrit = 9.0, mach = m, type = ty, xtr_top = xu, xtr_bot = xl))
        else
            foreach(show1, solve_coupled_polar_viscal(af, vs; reynolds = re, ncrit = 9.0, mach = m, type = ty, xtr_top = xu, xtr_bot = xl, sweep_anchor = vs[1]))
        end
    catch e
        println("ERROR ", first(sprint(showerror, e), 300))
    end
    flush(stdout)
end
