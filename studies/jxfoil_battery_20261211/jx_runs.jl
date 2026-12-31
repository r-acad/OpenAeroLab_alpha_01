# W1.10 battery, group B, JXfoil side: every case of cases.jl that JXfoil runs, one file per case in <out>/jx/<id>.txt, in the line
# format of xfoil_case.sh with more digits. Polars by solve_coupled_polar_viscal (sweep from the incidence nearest 0 outwards,
# REGISTRATION section 0); B6 cases repanelled by repanel_airfoil(npan) and solved with repanel = false. Also the inviscid
# increments of the B5 chain (<out>/jx/inviscid.txt).
#   julia --startup-file=no --project=<public>/third_party/JXfoil jx_runs.jl <sections dir> <out dir> [part=1|2|all]
#   part 1: the NACA 0012 cases (B1-B3, B6 NACA 0012); part 2: the rest (B4-B6 flap sections, B5 chain).
using JXfoil, Printf
include(joinpath(@__DIR__, "cases.jl"))
sdir = ARGS[1]; odir = joinpath(ARGS[2], "jx"); mkpath(odir)
part = length(ARGS) >= 3 ? split(ARGS[3], '=')[end] : "all"
inpart(c) = part == "all" || (part == "1") == (c.file == "n0012.dat")
for c in cases()
    ("jx" in c.codes && inpart(c)) || continue
    af = load_airfoil(joinpath(sdir, c.file))
    rep = c.npan == 0
    c.npan > 0 && (af = repanel_airfoil(af; npan = c.npan))
    t0 = time()
    res = try
        solve_coupled_polar_viscal(af, c.alphas; reynolds = c.re, ncrit = c.ncrit, sweep_anchor = 0.0, xtr_top = c.xu, xtr_bot = c.xl,
                                   mach = c.mach, repanel = rep)
    catch e
        open(joinpath(odir, c.id * ".txt"), "w") do io; println(io, "# ", c.id, " ERROR ", first(sprint(showerror, e), 300)); end
        println(c.id, ": ERROR"); continue
    end
    open(joinpath(odir, c.id * ".txt"), "w") do io
        @printf(io, "# %s %s Re %.4g Mach %.3f xtr %.4f %.4f Ncrit %.1f panels %s  (JXfoil, %.1f s)\n", c.id, c.file, c.re, c.mach, c.xu, c.xl,
                c.ncrit, c.npan == 0 ? "160 (repanel)" : string(c.npan), time() - t0)
        for q in res
            @printf(io, "a %8.3f  CL %9.5f  Cm %9.5f  CD %9.6f  xtr %6.4f %6.4f  %s\n", q.alpha_deg, q.cl, q.cm_c4, q.cd, q.top_xtr, q.bot_xtr,
                    q.provenance.converged ? "" : "NOT CONVERGED " * string(q.provenance.status))
        end
    end
    @printf("%s: %d points, %d not converged, %.1f s\n", c.id, length(res), count(q -> !q.provenance.converged, res), time() - t0)
    flush(stdout)
end
if part in ("2", "all")
    open(joinpath(odir, "inviscid.txt"), "w") do io
        println(io, "# inviscid C_L at alpha 0, Mach 0.15 (JXfoil, repanelled to 160): file C_L")
        for f in ("n66.dat", "n66_f5.dat", "n652415.dat", "n652415_f5.dat", "n652415_f5_xf.dat", "n652415_f5_y03.dat", "n652415_f5_y07.dat")
            @printf(io, "%s %.6f\n", f, solve_inviscid_case(load_airfoil(joinpath(sdir, f)), 0.0; mach = 0.15).cl)
        end
    end
    println("inviscid increments written")
end
