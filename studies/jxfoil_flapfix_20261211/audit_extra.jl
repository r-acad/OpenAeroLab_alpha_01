# D-1 impact audit, part 3 (11 Dec 2026). (1) The KS flap-RANS foils (flap_rans/foils, make_flapped.jl: arc = :inscribed, 40 arc
# points, a fillet at the closing corner): fold tests, including the duplicate node of N-1. (2) B4 smooth flap 5 deg at the two
# lowest incidences of the B4-L range (-6, -5 deg; audit_free.jl covered -4..10): a polar 0..-6 (sweep anchor 0, as the battery's)
# on the default (stored) and close = :intersect outlines, against the stored T5s.
#   julia --startup-file=no --threads=1 --project=<worktree JXfoil> audit_extra.jl
using JXfoil, Printf
include(joinpath(@__DIR__, "common.jl"))
const TMPD = joinpath(PRIV_FF, "TEMP_DELETEABLE", "jxfoil_flapfix_20261211", "audit_tmp"); mkpath(TMPD)
io = open(joinpath(HERE_FF, "out", "audit_extra.txt"), "w"); pr(s) = (println(s); println(io, s); flush(io))

pr("(1) KS flap-RANS foils (make_flapped.jl, arc = :inscribed, narc 40, closing corner filleted), hinge 0.70")
let FR = joinpath(PRIV_FF, "validation", "ks_paper_20261114", "flap_rans", "foils")
    for f in sort(filter(f -> occursin(r"[+-]30\.dat$", f), readdir(FR)))
        q = readxy(joinpath(FR, f)); r = fold_report(Airfoil(f, q[1], q[2]), 0.70)
        pr(@sprintf("  %-14s %4d nodes: x reversals %d, self-intersections %d, duplicate nodes %d, smallest x step near the hinge %.2e", f, length(q[1]),
                    length(r.rev), length(r.selfx), length(r.dup), r.minstep))
    end
end

pr("\n(2) B4 smooth flap 5 deg (65(2)-415, Re 2.2e6, Mach 0.15, free, Ncrit 9): alpha 0..-6, sweep anchor 0")
stored = Dict{Float64,Float64}()
for l in readlines(joinpath(BATT_SEC, "..", "out", "jx", "T5s.txt"))
    startswith(l, "a ") || continue; t = split(l); stored[round(parse(Float64, t[2]); digits = 2)] = parse(Float64, t[4])
end
af = load_airfoil(joinpath(BATT_SEC, "n652415.dat")); g = deflect_flap(af, 0.75, 5.0; close = :intersect)
gf = joinpath(TMPD, "n652415_f5_intersect.dat"); write_dat(gf, "n652415 flap 0.75 5 deg close=:intersect", g.x, g.y)
alphas = collect(0.0:-1.0:-6.0)
run(f) = solve_coupled_polar_viscal(load_airfoil(f), alphas; reynolds = 2.2e6, ncrit = 9.0, sweep_anchor = 0.0, xtr_top = 1.0, xtr_bot = 1.0, mach = 0.15)
rd = run(joinpath(BATT_SEC, "n652415_f5.dat")); ri = run(gf)
pr("  alpha | stored T5s | default (C_D) | intersect (C_D) | dC_L, dC_D/C_D")
for a in alphas
    d = rd[findfirst(r -> r.alpha_deg == a, rd)]; i = ri[findfirst(r -> r.alpha_deg == a, ri)]; ok = d.provenance.converged && i.provenance.converged   # results come back sorted by incidence
    pr(@sprintf("  %5.1f | %.5f | %s | %s | %s", a, get(stored, round(a; digits = 2), NaN),
                d.provenance.converged ? @sprintf("%.5f (%.6f)", d.cl, d.cd) : "not converged", i.provenance.converged ? @sprintf("%.5f (%.6f)", i.cl, i.cd) : "not converged",
                ok ? @sprintf("%+.5f, %+.2f %%", i.cl - d.cl, 100 * (i.cd - d.cd) / d.cd) : "-"))
end
close(io)
