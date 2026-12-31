# Hinge moment (stage 4): JXfoil's values for the cases of cases_hinge.txt (section, Re, Mach, x_tr upper, x_tr lower, incidence,
# hinge x, hinge y or T<y/t>), one line per case in the format of xfoil_hinge.sh, then the same with rule = :surface.
#   julia --startup-file=no --project=<JXfoil> battery_hinge.jl <sections dir> cases_hinge.txt [make]
# make: first write the two flapped sections (n12jx with a plain flap at 0.75 c, +10 and -10 deg, deflect_flap arc = :xfoil).
using JXfoil, Printf
dir = ARGS[1]
if length(ARGS) > 2 && ARGS[3] == "make"
    base = load_airfoil(joinpath(dir, "n12jx.dat"))
    for (name, d) in (("n12f10", 10.0), ("n12fm10", -10.0))
        f = deflect_flap(base, 0.75, d)
        open(joinpath(dir, name * ".dat"), "w") do io
            println(io, name); for (x, y) in zip(f.x, f.y); @printf(io, "%12.8f %12.8f\n", x, y); end
        end
    end
end
for line in eachline(ARGS[2])
    w = split(line); isempty(w) && continue
    af = load_airfoil(joinpath(dir, w[1] * ".dat")); re = parse(Float64, w[2]); m = parse(Float64, w[3]); xu = parse(Float64, w[4]); xl = parse(Float64, w[5])
    a = parse(Float64, w[6]); xh = parse(Float64, w[7])
    kw = startswith(w[8], "T") ? (; yt = parse(Float64, w[8][2:end])) : (; y = parse(Float64, w[8]))
    println("# ", line)
    try
        r = re == 0 ? solve_inviscid_case(af, a; mach = m) : solve_coupled_case_viscal(af, a; reynolds = re, ncrit = 9.0, mach = m, xtr_top = xu, xtr_bot = xl)
        ok = re == 0 || r.provenance.converged
        for rule in (:xfoil, :surface)
            h = hinge_moment(r, xh; mach = m, rule = rule, kw...)
            @printf("%s %7.3f  hinge %7.4f %7.4f  HMOM %9.6f  HFX %9.6f  HFY %9.6f %s\n", rule === :xfoil ? "a" : "s", a, h.x, h.y, h.moment, h.fx, h.fy, ok ? "" : "NOT CONVERGED")
        end
    catch e
        println("ERROR ", first(sprint(showerror, e), 300))
    end
    flush(stdout)
end
