# D-1 impact audit (11 Dec 2026): every recorded result made with deflect_flap, its outlines recomputed with the default construction
# (as the result used them) and with close = :intersect, and tested for a fold. No design run; a few single-point recomputations.
#   julia --startup-file=no --threads=1 --project=<worktree JXfoil> audit.jl
# Per outline: fold (x reversal within 0.15 chord of the hinge line, self-intersection, duplicate node), "uncut" (default with
# arc = :xfoil: the closing side kept its hinge-line point, no crossing found), and the closing side's polyline distance (within 0.06 chord of the hinge line) to the close = :intersect
# outline, with the node-for-node difference when the node counts agree. Writes out/audit.txt.
using JXfoil, Printf, Serialization, SparseArrays, LinearAlgebra
include(joinpath(@__DIR__, "common.jl"))
const SD = joinpath(PRIV_FF, "validation", "ks_paper_20261114", "stage21_design")
include(joinpath(SD, "spline_core.jl")); include(joinpath(SD, "clmax_robust.jl")); include(joinpath(SD, "jx_separation.jl"))
const TMPD = joinpath(PRIV_FF, "TEMP_DELETEABLE", "jxfoil_flapfix_20261211", "audit_tmp"); mkpath(TMPD)
io = open(joinpath(HERE_FF, "out", "audit.txt"), "w"); pr(s) = (println(s); println(io, s); flush(io))

"t78_eval.jl's outline: the curve at the start's fixed parameters, written reversed with 12 decimals and loaded."
function mkaf(x, y, name)
    t = joinpath(TMPD, name * ".dat")
    open(t, "w") do o; println(o, "X"); for k in length(x):-1:1; @printf(o, "%.12f %.12f\n", x[k], y[k]); end; end
    load_airfoil(t)
end
spl(f) = (sp = deserialize(f).spline; S = SplineDesign(sp.p, copy(sp.U), copy(sp.P)); S.E = design_directions(S); S)

"Default against close = :intersect for one outline: (fold, uncut, difference, duplicate nodes, nodes)."
function compare(af, xh, d; arc = :xfoil)
    f = deflect_flap(af, xh, d; arc = arc); g = deflect_flap(af, xh, d; arc = arc, close = :intersect)
    r = fold_report(f, xh)
    x = af.x; ile = argmin(x); xs = d < 0 ? x[ile:-1:1] : x[ile:end]; ys = d < 0 ? af.y[ile:-1:1] : af.y[ile:end]
    uncut = arc === :xfoil && (yhs = JXfoil._surface_y_at(xs, ys, xh); any(f.x[k] == xh && f.y[k] == yhs for k in eachindex(f.x)))
    nodediff = length(f.x) == length(g.x) ? max(maximum(abs.(f.x .- g.x)), maximum(abs.(f.y .- g.y))) : NaN
    jh = flap_hinge(af, xh; arc = arc)                       # the closing surface within 0.06 chord of the hinge line: polyline distance
    sel = d < 0 ? ((px, py) -> py > jh[2] && abs(px - xh) < 0.06) : ((px, py) -> py < jh[2] && abs(px - xh) < 0.06)
    pdist = max(directed(collect(f.x), collect(f.y), collect(g.x), collect(g.y); sel = sel)[1], directed(collect(g.x), collect(g.y), collect(f.x), collect(f.y); sel = sel)[1])
    (fold = !(isempty(r.rev) && isempty(r.selfx)), uncut = uncut, diff = pdist, nodediff = nodediff, dup = length(r.dup), n = length(f.x), ng = length(g.x), f = f, g = g, rep = r)
end
fmt(c) = @sprintf("fold %s, uncut %s, nodes %d/%d, closing side's polyline distance to close=:intersect %.1e (node for node: %s)%s", c.fold ? "YES" : "no",
                  c.uncut ? "yes" : "no", c.n, c.ng, c.diff, isnan(c.nodediff) ? "node counts differ" : @sprintf("%.1e", c.nodediff), c.dup > 0 ? @sprintf(", %d duplicate node(s)", c.dup) : "")

# ---- 1. KS stage 21: the tail section's control power (ctrl=0.70:30,-30), runs with the default arc (JXFLAP_ARC unset = xfoil) and,
#         for contrast, the runs with JXFLAP_ARC=inscribed (tm, rcl); every stored iterate's outline at +-30 deg, hinge 0.70
pr("== 1. KS stage-21 tail runs: every stored iterate, the JXfoil outline of the control-power readings (161 nodes), flap +-30 deg at 0.70")
function audit_run(run, arc)
    d0 = joinpath(SD, "opt", run); isdir(d0) || return pr("  $run: no folder")
    fs = sort(filter(f -> occursin(r"^iter_\d+\.jls$", f), readdir(d0))); isempty(fs) && return pr("  $run: no iterates")
    S0 = spl(joinpath(d0, fs[1])); JXU = jx_params(S0; n = 80)
    nf = 0; nu = 0; nd = 0; dmax = 0.0; ncount = 0
    for f in fs
        S = spl(joinpath(d0, f)); S.U == S0.U || (pr("  $run $f: knots differ, skipped"); continue)
        Q = basis_matrix(S.U, S.p, ncp(S), JXU) * rescale_P(S, copy(S.P))[1]; af = mkaf(Q[:, 1], Q[:, 2], run * "_" * f)
        for d in (30.0, -30.0)
            c = compare(af, 0.70, d; arc = arc); ncount += 1
            nf += c.fold; nu += c.uncut; nd += c.dup > 0; dmax = max(dmax, c.diff)
            c.fold && pr(@sprintf("  %s %s %+g: FOLD %s", run, f, d, fmt(c)))
        end
    end
    pr(@sprintf("  %-15s arc %-9s %3d iterates (%s..%s), %3d outlines: folds %d, uncut %d, with duplicate nodes %d, largest closing-side polyline distance to close=:intersect %.1e",
                run, arc, length(fs), fs[1], fs[end], ncount, nf, nu, nd, dmax))
end
for run in ("t78base", "t78ctrl", "t83base", "t83ctrl", "t83cbase", "t83cctrl", "t83rbase_m050", "t83rbase_m065", "t83rbase_m073", "t83rbase_m078",
            "t83rbase_m081", "t83rbase_m083", "t83rctrl_m050", "t83rctrl_m065", "t83rctrl_m073", "t83pctrl_m050", "t83pctrl_m065", "t83pctrl_m073",
            "t83pctrl_m078", "t83pctrl_m081", "t83pctrl_m083")
    audit_run(run, :xfoil)
end
pr("  (inscribed runs, D-1 not applicable; checked for the cut and for duplicate nodes)")
for run in ("tmbase_m050", "tmbase_m065", "tmbase_m073", "tmbase_m078", "tmbase_mp", "tmctrl_m050", "tmctrl_m065", "tmctrl_m073", "tmctrl_m078",
            "tmctrl_mp", "tmctrl_mpr", "rcl_1", "rcl_jt", "rcl_2")
    audit_run(run, :inscribed)
end
pr("  final readings (t78_eval.jl outlines as stored):")
for (dir, labs) in (("t78_read", ("seed", "base", "ctrl")), ("t83_read", ("base",)))
    for lab in labs
        q = readxy(joinpath(SD, "opt", dir, "t78_outline_$(lab).dat")); af = mkaf(q[1], q[2], dir * lab)
        for d in (30.0, -30.0); pr(@sprintf("    %s %s %+g: %s", dir, lab, d, fmt(compare(af, 0.70, d)))); end
    end
end

# ---- 2. the seed's control power (jxfoil_dual/flap_polars.jl): naca4_airfoil 0012 and 0018, hinge 0.70, +-30 deg
pr("\n== 2. seed control power (flap_polars.jl, fp_*.txt): naca4_airfoil, hinge 0.70")
for code in (12, 18), d in (30.0, -30.0); pr(@sprintf("  NACA 00%02d %+g: %s", code, d, fmt(compare(naca4_airfoil(code), 0.70, d)))); end

# ---- 3. diag_fl*.jl (t78's build): the 577-node mesh outline of t78start at +-30 deg
pr("\n== 3. diag_fl.jl / diag_fl2.jl / diag_fl3.jl: the t78start mesh outline (point parameters) at +-30 deg, hinge 0.70")
let
    nd = deserialize(joinpath(SD, "..", "results", "t78start_m078_cm020_L2", "mesh_nodes.jls"))
    ox = [nd.X[i, 1] for i in nd.NIW+1:nd.NIW+nd.NIF+1][1:2:end]; oy = [nd.Y[i, 1] for i in nd.NIW+1:nd.NIW+nd.NIF+1][1:2:end]
    xd, yd = dense_resample(ox, oy)
    S, _ = spline_fit(xd, yd; p = 4, ends = ((ox[1], oy[1]), (ox[end], oy[end])), hnose = 0.0025, wnose = 0.02, ratio = 3.0, hmax = 0.06, ncp = 15, dropup = 1)
    set_params!(S, point_params(S, ox, oy)); Q = S.B * rescale_P(S, copy(S.P))[1]; af = mkaf(Q[:, 1], Q[:, 2], "diag_fl")
    for d in (30.0, -30.0); pr(@sprintf("  mesh outline (%d nodes) %+g: %s", length(af.x), d, fmt(compare(af, 0.70, d)))); end
end

# ---- 4. the hinge-moment parity battery (jxfoil_parity_20261207, 7 Dec) and the package test: n12jx at 0.75, +-10 deg
pr("\n== 4. hinge-moment parity (battery_hinge.jl: sections/n12f10.dat, n12fm10.dat; both codes on these files) and runtests' hinge test")
let PS = joinpath(PRIV_FF, "validation", "jxfoil_parity_20261207", "sections"); base = load_airfoil(joinpath(PS, "n12jx.dat"))
    for (nm, d) in (("n12f10", 10.0), ("n12fm10", -10.0))
        st = readxy(joinpath(PS, nm * ".dat")); r = fold_report(Airfoil(nm, st[1], st[2]), 0.75)
        pr(@sprintf("  stored %s: fold %s; recomputed: %s", nm, isempty(r.rev) && isempty(r.selfx) ? "no" : "YES", fmt(compare(base, 0.75, d))))
    end
    c = compare(naca4_airfoil(12), 0.75, 10.0); pr("  runtests (naca4_airfoil(12), 0.75, +10): " * fmt(c))
end

# ---- 5. the W1.10 battery's JXfoil outlines (sections/*_f*.dat)
pr("\n== 5. W1.10 battery outlines (A4, B4, B5), stored files and recomputed")
for s in ("n0012", "n652415", "n66"), (d, t) in ((5.0, "5"), (-5.0, "m5"), (10.0, "10"))
    st = readxy(joinpath(BATT_SEC, "$(s)_f$(t).dat")); r = fold_report(Airfoil(s, st[1], st[2]), 0.75)
    pr(@sprintf("  %s_f%s.dat: stored fold %s; recomputed: %s", s, t, isempty(r.rev) && isempty(r.selfx) ? "no" : "YES", fmt(compare(load_airfoil(joinpath(BATT_SEC, s * ".dat")), 0.75, d))))
end
for yt in (0.3, 0.7)
    af = load_airfoil(joinpath(BATT_SEC, "n652415.dat")); f = deflect_flap(af, 0.75, 5.0; yhinge = yt); g = deflect_flap(af, 0.75, 5.0; yhinge = yt, close = :intersect)
    pr(@sprintf("  n652415_f5_y0%d: fold %s, nodes %d/%d", round(Int, 10yt), fold_report(f, 0.75).ok ? "no" : "YES", length(f.x), length(g.x)))
end

# ---- 6. B4 and B5 recomputed at alpha 0 on the close = :intersect outline (JXfoil single points as the battery's cross-runs;
#         the outline written with 8 decimals as sections.jl writes it). Flap-0 lifts from the battery's stored outputs.
pr("\n== 6. B4 / B5 flap increments at alpha 0, JXfoil, default outline (stored file, recomputed) against the close = :intersect outline")
alpha0(file) = (l = filter(l -> startswith(l, "a ") && abs(parse(Float64, split(l)[2])) < 1e-9, readlines(joinpath(BATT_SEC, "..", "out", "jx", file))); parse(Float64, split(l[1])[4]))
for (lab, sec, re, xt, f0, f5) in (("B4 rough (T5r)", "n652415", 2.2e6, 0.05, "T0r.txt", "T5r.txt"), ("B4 smooth (T5s)", "n652415", 2.2e6, 1.0, "T0s.txt", "T5s.txt"),
                                   ("B5 c0 (A2)", "n66", 3.0e6, 0.01, "c0_N0.txt", "c0_N5.txt"), ("B5 c1", "n66", 3.0e6, 0.05, "c1_N0.txt", "c1_N5.txt"),
                                   ("B5 c2", "n66", 3.0e6, 1.0, "c2_N0.txt", "c2_N5.txt"), ("B5 c3", "n652415", 2.2e6, 0.01, "c3_T0.txt", "c3_T5.txt"),
                                   ("B5 c5", "n652415", 2.2e6, 0.08, "c5_T0.txt", "c5_T5.txt"))
    cl0 = alpha0(f0); cl5s = alpha0(f5)
    af = load_airfoil(joinpath(BATT_SEC, sec * ".dat")); g = deflect_flap(af, 0.75, 5.0; close = :intersect)
    gf = joinpath(TMPD, "$(sec)_f5_intersect.dat"); write_dat(gf, "$(sec) flap 0.75 5 deg close=:intersect", g.x, g.y)
    solve0(file) = (r = solve_coupled_polar_viscal(load_airfoil(file), [0.0]; reynolds = re, ncrit = 9.0, sweep_anchor = 0.0, xtr_top = xt, xtr_bot = xt, mach = 0.15)[1];
                 r.provenance.converged ? r.cl : NaN)
    cld = solve0(joinpath(BATT_SEC, "$(sec)_f5.dat")); cli = solve0(gf)
    pr(@sprintf("  %-16s flap-0 %.5f | default: stored %.5f, recomputed %.5f, increment %.5f | intersect %.5f, increment %.5f | change %+.5f",
                lab, cl0, cl5s, cld, cld - cl0, cli, cli - cl0, cli - cld))
end
pr("  (B4's XFOIL-outline increments, READING.md: rough 0.2906 (JXfoil on XFOIL's outline), smooth 0.3489; review: n66 on XFOIL's outline 0.1470)")
for (sec, lab) in (("n652415", "65(2)-415"), ("n66", "n66"))
    af = load_airfoil(joinpath(BATT_SEC, sec * ".dat")); cl0 = solve_inviscid_case(af, 0.0; mach = 0.15).cl
    g = deflect_flap(af, 0.75, 5.0; close = :intersect); xf = readxy(joinpath(BATT_SEC, "$(sec)_f5_xf.dat")); st = readxy(joinpath(BATT_SEC, "$(sec)_f5.dat"))
    incr(a) = solve_inviscid_case(a, 0.0; mach = 0.15).cl - cl0
    pr(@sprintf("  inviscid increment at 0 deg (Mach 0.15), %s +5: default %.5f, intersect %.5f, XFOIL outline %.5f", lab, incr(Airfoil("d", st[1], st[2])), incr(g), incr(Airfoil("x", xf[1], xf[2]))))
end

# ---- 7. A2 flap third opinion (flap3_20261210): n66 at 0.75, +5 deg; the KS runs used the cleaned copy n66_flap5c.dat
pr("\n== 7. flap3_20261210 (A2 third opinion): n66 +5 deg at 0.75: raw, cleaned copy (used by the KS runs) and close = :intersect")
let F3 = joinpath(PRIV_FF, "validation", "flap3_20261210", "foils")
    r0 = readxy(joinpath(F3, "n66_flap0.dat")); rr = readxy(joinpath(F3, "n66_flap5.dat")); rc = readxy(joinpath(F3, "n66_flap5c.dat"))
    af = Airfoil("n66", r0[1], r0[2]); g = deflect_flap(af, 0.75, 5.0; close = :intersect); f = deflect_flap(af, 0.75, 5.0)
    pr(@sprintf("  raw file equals today's default: %s (max diff %.1e)", length(f.x) == length(rr[1]) ? "same nodes" : "node count differs",
                length(f.x) == length(rr[1]) ? max(maximum(abs.(f.x .- rr[1])), maximum(abs.(f.y .- rr[2]))) : NaN))
    sel = (px, py) -> py < 0.0164 && abs(px - 0.75) < 0.06
    for (nm, q) in (("raw", rr), ("cleaned", rc))
        dd = max(directed(q[1], q[2], collect(g.x), collect(g.y); sel = sel)[1], directed(collect(g.x), collect(g.y), q[1], q[2]; sel = sel)[1])
        pr(@sprintf("  %-7s: fold %s; distance to the close = :intersect outline near the hinge (lower side) %.2e chord", nm, fold_report(Airfoil(nm, q[1], q[2]), 0.75).ok ? "no" : "YES", dd))
    end
    cl0 = solve_inviscid_case(af, 0.0).cl
    pr(@sprintf("  inviscid flap increment at 0 deg: raw %.5f, cleaned %.5f, intersect %.5f", solve_inviscid_case(Airfoil("r", rr[1], rr[2]), 0.0).cl - cl0,
                solve_inviscid_case(Airfoil("c", rc[1], rc[2]), 0.0).cl - cl0, solve_inviscid_case(g, 0.0).cl - cl0))
end

# ---- 8. the cavitation port's own flap (cav_opt_cav.jl, A2): a blended rotation of the wall nodes, no cut. Its map from the
#         formula (flapfield) on the port's wall nodes and on a dense resample of the section, at the bound (+-10 deg), blend 0.05
pr("\n== 8. cavitation port flap (cav_opt_cav.jl flapfield, separate implementation): monotone x along each surface?")
let F3 = joinpath(PRIV_FF, "validation", "flap3_20261210", "foils"); w = readxy(joinpath(F3, "n66T0f_wall.dat"))
    function blend(xw, yw, xh, fb, d)
        il = argmin(xw)
        yat(rng) = (k = findfirst(i -> (xw[rng[i]] - xh) * (xw[rng[i+1]] - xh) <= 0, 1:length(rng)-1); a = rng[k]; b = rng[k+1]; yw[a] + (yw[b] - yw[a]) * (xh - xw[a]) / (xw[b] - xw[a]))
        yh = (yat(il:length(xw)) + yat(il:-1:1)) / 2; c = cos(d); s = sin(d); nx = copy(xw); ny = copy(yw)
        for m in eachindex(xw)
            t = fb > 0 ? clamp((xw[m] - (xh - fb)) / (2fb), 0.0, 1.0) : (xw[m] > xh ? 1.0 : 0.0); wt = t^3 * (10 - 15t + 6t^2)
            rx = xh + (xw[m] - xh) * c + (yw[m] - yh) * s; ry = yh - (xw[m] - xh) * s + (yw[m] - yh) * c
            nx[m] += wt * (rx - xw[m]); ny[m] += wt * (ry - yw[m])
        end
        nx, ny
    end
    # dense resample of the wall polyline (20 points per segment)
    xd = Float64[]; yd = Float64[]
    for k in 1:length(w[1])-1, j in 0:19; push!(xd, w[1][k] + (w[1][k+1] - w[1][k]) * j / 20); push!(yd, w[2][k] + (w[2][k+1] - w[2][k]) * j / 20); end
    push!(xd, w[1][end]); push!(yd, w[2][end])
    for (nm, xw, yw) in (("port wall (257 nodes)", w[1], w[2]), ("dense resample", xd, yd)), fb in (0.05, 0.0), dg in (10.0, -10.0, 5.0, -5.0)
        nx, ny = blend(xw, yw, 0.75, fb, deg2rad(dg)); r = fold_report(Airfoil("b", nx, ny), 0.75)
        pr(@sprintf("  %-22s blend %.2f %+5.1f deg: fold %s (smallest x step %.2e)%s", nm, fb, dg, r.ok ? "no" : "YES", r.minstep, fb == 0 ? "  [blend 0 not used by any recorded run]" : ""))
    end
end

# ---- 9. the W1.10 battery scan (READING.md section 11): the review's scan reproduced by fold_sweep.jl (out/fold_sweep.txt)
pr("\n== 9. see out/fold_sweep.txt for the deflection scan; out/xfoil_compare.txt for native XFOIL")
close(io)
