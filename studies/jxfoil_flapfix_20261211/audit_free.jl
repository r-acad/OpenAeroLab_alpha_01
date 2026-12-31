# D-1 impact audit, part 2 (11 Dec 2026): the free-transition flap results, where the closing side's notch can move transition.
#   julia --startup-file=no --threads=1 --project=<worktree JXfoil> audit_free.jl
# (a) B5 link c2 (n66, flap 5 deg at 0.75, Re 3e6, Mach 0.15, free transition, Ncrit 9, alpha 0) on three outlines: the default
#     (stored sections/n66_f5.dat), close = :intersect (written with 8 decimals), XFOIL's GDES FLAP (sections/n66_f5_xf.dat).
# (b) B4 smooth, flap 5 deg (NACA 65(2)-415, Re 2.2e6, Mach 0.15, free, Ncrit 9): a polar -4..10 deg (step 1, sweep anchor 0, as
#     the battery's) on the same three outlines; the default one compared with the battery's stored T5s polar.
# Writes out/audit_free.txt.
using JXfoil, Printf
include(joinpath(@__DIR__, "common.jl"))
const TMPD = joinpath(PRIV_FF, "TEMP_DELETEABLE", "jxfoil_flapfix_20261211", "audit_tmp"); mkpath(TMPD)
io = open(joinpath(HERE_FF, "out", "audit_free.txt"), "w"); pr(s) = (println(s); println(io, s); flush(io))
function outlines(sec)
    af = load_airfoil(joinpath(BATT_SEC, sec * ".dat")); g = deflect_flap(af, 0.75, 5.0; close = :intersect)
    gf = joinpath(TMPD, "$(sec)_f5_intersect.dat"); write_dat(gf, "$(sec) flap 0.75 5 deg close=:intersect", g.x, g.y)
    (("default", joinpath(BATT_SEC, "$(sec)_f5.dat")), ("intersect", gf), ("XFOIL", joinpath(BATT_SEC, "$(sec)_f5_xf.dat")))
end
row(r) = r.provenance.converged ? @sprintf("C_L %.5f C_D %.6f C_m %.5f xtr top %.4f bot %.4f", r.cl, r.cd, r.cm_c4, r.top_xtr, r.bot_xtr) : "not converged"

pr("(a) B5 c2: n66 flap 5 deg, Re 3e6, Mach 0.15, free transition (Ncrit 9), alpha 0 (flap-0: C_L 0.25592, battery c2_N0)")
for (lab, f) in outlines("n66")
    r = solve_coupled_polar_viscal(load_airfoil(f), [0.0]; reynolds = 3e6, ncrit = 9.0, sweep_anchor = 0.0, xtr_top = 1.0, xtr_bot = 1.0, mach = 0.15)[1]
    pr(@sprintf("  %-9s %s; increment %.5f", lab, row(r), r.cl - 0.25592))
end
stored = Dict{Float64,Tuple{Float64,Float64}}()
for l in readlines(joinpath(BATT_SEC, "..", "out", "jx", "T5s.txt"))
    startswith(l, "a ") || continue; t = split(l); stored[round(parse(Float64, t[2]); digits = 2)] = (parse(Float64, t[4]), parse(Float64, t[8]))
end
pr("\n(b) B4 smooth flap 5 deg: 65(2)-415, Re 2.2e6, Mach 0.15, free (Ncrit 9); polar -4..10 deg, sweep anchor 0")
alphas = collect(-4.0:1.0:10.0); res = Dict{String,Any}()
for (lab, f) in outlines("n652415")
    t0 = time(); res[lab] = solve_coupled_polar_viscal(load_airfoil(f), alphas; reynolds = 2.2e6, ncrit = 9.0, sweep_anchor = 0.0, xtr_top = 1.0, xtr_bot = 1.0, mach = 0.15)
    pr(@sprintf("  %s outline: %.0f s", lab, time() - t0))
end
pr("  alpha | stored T5s C_L | default C_L (C_D, xtr top/bot) | intersect C_L (C_D, xtr) | XFOIL-outline C_L (C_D, xtr) | intersect - default: dC_L, dC_D/C_D")
mx = 0.0; mxd = 0.0
for (k, a) in enumerate(alphas)
    d = res["default"][k]; i = res["intersect"][k]; x = res["XFOIL"][k]; s = get(stored, round(a; digits = 2), (NaN, NaN))
    f(r) = r.provenance.converged ? @sprintf("%.5f (%.6f, %.3f/%.3f)", r.cl, r.cd, r.top_xtr, r.bot_xtr) : "not converged"
    ok = d.provenance.converged && i.provenance.converged
    ok && (global mx = max(mx, abs(i.cl - d.cl)); global mxd = max(mxd, abs(i.cd - d.cd) / d.cd))
    pr(@sprintf("  %5.1f | %.5f | %s | %s | %s | %s", a, s[1], f(d), f(i), f(x), ok ? @sprintf("%+.5f, %+.2f %%", i.cl - d.cl, 100 * (i.cd - d.cd) / d.cd) : "-"))
end
pr(@sprintf("  largest |dC_L| (intersect - default) %.5f, largest |dC_D|/C_D %.2f %%", mx, 100mxd))
close(io)
