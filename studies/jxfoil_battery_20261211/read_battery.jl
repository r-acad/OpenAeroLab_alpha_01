# W1.10 battery: the reading. Applies the rules of REGISTRATION.md to the raw outputs in out/ and prints every reading; writes
# out/readings.txt (one line per reading: id, subject, outcome, registered flag, value) and out/reading_tables.txt (the tables).
# Exit code 0 only if every registered HIT/MISS reading is HIT (B5-1: YES counts as HIT).
#   julia --startup-file=no read_battery.jl [out dir]
using Printf
include(joinpath(@__DIR__, "cases.jl"))
const OUT = length(ARGS) >= 1 ? ARGS[1] : joinpath(HERE, "out")
const PAR = normpath(joinpath(HERE, "..", "jxfoil_parity_20261207"))
mean(v) = sum(v) / length(v)
rmsv(v) = isempty(v) ? NaN : sqrt(sum(abs2, v) / length(v))
maxa(v) = isempty(v) ? NaN : maximum(abs, v)
function lsq(x, y)                                          # slope, intercept
    n = length(x); mx = mean(x); my = mean(y)
    m = sum((x .- mx) .* (y .- my)) / sum((x .- mx) .^ 2); (m, my - m * mx)
end

# ---- the reading register -----------------------------------------------------------------------------------------------------
struct Reading; id::String; subject::String; outcome::String; registered::Bool; value::String; end
const R = Reading[]
const TXT = IOBuffer()
say(s...) = (println(s...); println(TXT, s...))
function reg!(id, subject, ok, value; registered = true, yesno = false)
    o = yesno ? (ok ? "YES" : "NO") : (ok ? "HIT" : "MISS")
    push!(R, Reading(id, subject, o, registered, value))
    say(@sprintf("  %-28s %-7s %-5s %s%s", id, subject, o, value, registered ? "" : "   (reported, not a reading of JXfoil)"))
end
info!(id, subject, value) = (push!(R, Reading(id, subject, "info", false, value)); say(@sprintf("  %-28s %-7s %-5s %s", id, subject, "info", value)))

# ---- raw outputs ----------------------------------------------------------------------------------------------------------------
struct Pt; cl::Float64; cm::Float64; cd::Float64; xu::Float64; xl::Float64; conv::Bool; end
const BAD = Pt(NaN, NaN, NaN, NaN, NaN, false)
"Points of a case file in the xfoil_case.sh line format (JXfoil's jx/<id>.txt or XFOIL's xf/<id>.txt), keyed by alpha (2 decimals)."
function readpts(file)
    d = Dict{Float64,Pt}()
    isfile(file) || return d
    for l in eachline(file)
        startswith(l, "a ") || continue
        w = split(l); a = round(parse(Float64, w[2]); digits = 2)
        v = try parse.(Float64, [w[4], w[6], w[8], w[10], w[11]]) catch; fill(NaN, 5) end
        conv = !occursin("NOT CONVERGED", l) && !occursin("NaN", l) && !occursin("MISSING", l) && all(isfinite, v)
        d[a] = Pt(v..., conv)
    end
    d
end
const MODEL = Dict{Tuple{String,String},Dict{Float64,Pt}}()
model(code, id) = get!(() -> readpts(joinpath(OUT, code, id * ".txt")), MODEL, (code, id))
pick(M, a) = (p = get(M, round(a; digits = 2), BAD); p.conv ? p : nothing)
const NAME = Dict("jx" => "JXfoil", "xf" => "XFOIL")
robust(nf, ntot) = ntot == 0 || nf / ntot <= 0.2
nc(nf, ntot) = nf == 0 ? "" : @sprintf(", %d of %d points not converged", nf, ntot)

# ---- group A ----------------------------------------------------------------------------------------------------------------------
say("== Group A: verification")
let f = joinpath(OUT, "A1_runtests.txt")
    t = isfile(f) ? readlines(f) : String[]
    npass = 0; nset = 0; bad = false
    for (k, l) in enumerate(t)
        startswith(l, "Test Summary:") || continue
        hdr = split(split(l, '|')[2]); k < length(t) || continue
        vals = split(split(t[k+1], '|')[end]); nset += 1
        ip = findfirst(==("Pass"), hdr); ip === nothing || (npass += parse(Int, vals[ip]))
        any(h -> h in ("Fail", "Error", "Broken"), hdr) && (bad = true)
    end
    ok = !bad && any(==("exit 0"), t) && npass > 0
    reg!("A1", "JXfoil", ok, @sprintf("%d tests pass in %d testsets, no failure or error: %s; exit line %s (427 expected)", npass, nset, !bad, any(==("exit 0"), t) ? "exit 0" : "missing"))
end
# A2
function a2_jx_ft(f)            # battery.jl format
    d = Dict{Tuple{String,Float64},Tuple{Float64,Float64,Float64,Bool}}()
    isfile(f) || return d
    for l in eachline(f)
        w = split(l); length(w) >= 8 || continue
        tryparse(Float64, w[5]) === nothing && continue
        d[(join(w[1:4], " "), round(parse(Float64, w[5]); digits = 2))] = (parse(Float64, w[6]), parse(Float64, w[7]), parse(Float64, w[8]), !occursin("NOT CONVERGED", l))
    end
    d
end
function a2_hdr(f, nkey)        # "# line" headers, 'a' lines (xfoil_case.sh and battery_mach.jl formats)
    d = Dict{Tuple{String,Float64},Tuple{Float64,Float64,Float64,Bool}}()
    isfile(f) || return d
    key = ""
    for l in eachline(f)
        if startswith(l, "#"); key = join(split(l[2:end])[1:nkey], " "); continue; end
        startswith(l, "a ") || continue
        w = split(l); a = round(parse(Float64, w[2]); digits = 2)
        v = try (parse(Float64, w[4]), parse(Float64, w[8]), parse(Float64, w[6])) catch; (NaN, NaN, NaN) end   # (C_L, C_D, C_m)
        d[(key, a)] = (v..., !occursin("NOT CONVERGED", l) && !occursin("NaN", l) && !occursin("MISSING", l) && all(isfinite, v))
    end
    d
end
function a2_stored_ft(f)        # the 7 Dec xfoil_forced.sh format
    d = Dict{Tuple{String,Float64},Tuple{Float64,Float64,Float64,Bool}}()
    for l in eachline(f)
        m = match(r"^(\S+ \S+ \S+ \S+) \| a = ([-\d.]+) CL = ([-\d.]+) \| Cm = ([-\d.]+) CD = ([-\d.]+)", l); m === nothing && continue
        d[(m.captures[1], round(parse(Float64, m.captures[2]); digits = 2))] = (parse(Float64, m.captures[3]), parse(Float64, m.captures[5]), parse(Float64, m.captures[4]), true)
    end
    d
end
function a2_compare(name, X, J, tl, td, tm, excluded)
    n = 0; nx = 0; nfail = 0; g = zeros(3); worst = ""
    for (k, x) in X
        k in excluded && continue
        x[4] || (nx += 1; continue)
        j = get(J, k, (NaN, NaN, NaN, false))
        if !j[4]; nfail += 1; worst *= @sprintf(" [%s %.2f: JXfoil not converged]", k...); continue; end
        d = abs.((j[1] - x[1], j[2] - x[2], j[3] - x[3])); n += 1; g .= max.(g, collect(d))
        (d[1] <= tl && d[2] <= td && d[3] <= tm) || (nfail += 1; worst *= @sprintf(" [%s %.2f: dC_L %.4f dC_D %.5f dC_m %.4f]", k..., d...))
    end
    reg!(name, "JXfoil", nfail == 0 && n > 0, @sprintf("%d points compared (%d left out: XFOIL not converged; %d declared out); largest |dC_L| %.4f, |dC_D| %.5f, |dC_m| %.4f; %d outside%s",
         n, nx, length(excluded), g..., nfail, worst))
end
function a2_ref(name, Xn, Xs)
    n = 0; neq = 0; diff = ""
    for (k, s) in Xs
        x = get(Xn, k, nothing); (x === nothing || !x[4] || !s[4]) && continue
        n += 1
        if all(abs.((x[1] - s[1], x[2] - s[2], x[3] - s[3])) .< 1e-7); neq += 1; else; diff *= @sprintf(" [%s %.2f: now %.4f %.5f %.4f, 7 Dec %.4f %.5f %.4f]", k..., x[1], x[2], x[3], s[1], s[2], s[3]); end
    end
    reg!(name, "XFOIL", n > 0 && neq == n, @sprintf("fresh XFOIL equal to the stored 7 Dec numbers on %d of %d points converged both times%s", neq, n, diff))
end
let
    Jf = a2_jx_ft(joinpath(OUT, "A2_ft_jx.txt")); Xf = a2_hdr(joinpath(OUT, "A2_ft_xf.txt"), 4)
    a2_compare("A2-FT", Xf, Jf, 3e-4, 2e-5, 2e-4, Set{Tuple{String,Float64}}())
    a2_ref("A2-FT-ref", Xf, a2_stored_ft(joinpath(PAR, "battery_xf.txt")))
    Jm = a2_hdr(joinpath(OUT, "A2_mach_jx.txt"), 5); Xm = a2_hdr(joinpath(OUT, "A2_mach_xf.txt"), 5)
    a2_compare("A2-Mach", Xm, Jm, 3e-4, 1e-5, 1e-4, Set([("c9 3e6 0.5 1 1", 2.0)]))
    a2_ref("A2-Mach-ref", Xm, a2_hdr(joinpath(PAR, "battery_mach_xf.txt"), 5))
end
# A3
let f = joinpath(OUT, "A3_inviscid.txt")
    t = isfile(f) ? read(f, String) : ""
    same = occursin("values identical to the plain solve: true", t)
    rel = [parse(Float64, m.captures[1]) for m in eachmatch(r"relative difference ([-\d.eE+]+)", t)]
    reg!("A3a", "JXfoil", same && length(rel) == 3 && all(<=(1e-4), rel), @sprintf("values bit-identical: %s; relative differences %s", same, join([@sprintf("%.1e", r) for r in rel], ", ")))
end
for a in (4, 10)
    f = joinpath(OUT, "A3_viscous_a$(a).txt"); t = isfile(f) ? read(f, String) : ""
    mm = match(r"C_L mismatch ([-\d.eE+]+)", t); mis = mm === nothing ? NaN : parse(Float64, mm.captures[1])
    ok = mis < 1e-3; parts = String[]; nread = 0
    for m in eachmatch(r"(\w+)\s+dC_L: dual ([-+\d.eE]+)\s+central differences h [\d.eE+-]+ ([-+\d.eE]+), h [\d.eE+-]+ ([-+\d.eE]+)", t)
        gd, f1, f2 = parse.(Float64, m.captures[2:4])
        fdgap = abs(f1 - f2) / abs(f2); e = abs(gd - f2) / abs(f2)
        if fdgap > 0.02
            push!(parts, @sprintf("%s FD-unresolved (h vs h/2 %.1f %%; dual vs h/2 %.2f %%)", m.captures[1], 100fdgap, 100e))
        else
            nread += 1; e <= 0.02 || (ok = false)
            push!(parts, @sprintf("%s dual vs FD(h/2) %.2f %% (h vs h/2 %.2f %%)", m.captures[1], 100e, 100fdgap))
        end
    end
    reg!("A3b-$(a)deg", "JXfoil", ok && nread > 0, @sprintf("restart C_L mismatch %.1e; %s", mis, join(parts, "; ")))
end
# A4
let f = joinpath(OUT, "A4_flap_geometry.txt")
    for l in (isfile(f) ? eachline(f) : String[])
        m = match(r"^(\S+ [+-]\d+) \|.*\| (HIT|MISS)$", l); m === nothing && continue
        w = split(l, '|')
        reg!("A4 " * m.captures[1], "JXfoil", m.captures[2] == "HIT", @sprintf("dhinge%s, dTE%s, outline distances%s /%s, inviscid C_L JX, XF, d:%s", w[4], w[7], split(w[8], '(')[1], split(w[9], '(')[1], w[10]))
    end
end

# ---- group B ----------------------------------------------------------------------------------------------------------------------
say("== Group B: validation (V = JXfoil vs data; R = JXfoil no worse than XFOIL + margin; XFOIL's own V reported)")
const T = ladson_tmr(); const P = ladson_polars(); const TN = tn2149()
tmr_rows = vcat(T["80"], T["120"], T["180"])
"Tabulated-data checks of one polar (B1, B2): returns a Dict of statistics per code."
function tabulated(id, rows; amaxL = 10.0, amaxD = 8.0)
    out = Dict{String,Any}()
    for code in ("jx", "xf")
        M = model(code, id)
        eL = Float64[]; nfL = 0; nL = 0; eD = Float64[]; nfD = 0; nD = 0; A = Float64[]; Yd = Float64[]; Ym = Float64[]; nfS = 0; nS = 0
        for r in rows
            p = pick(M, r[1])
            abs(r[1]) <= amaxL && (nL += 1; p === nothing ? (nfL += 1) : push!(eL, p.cl - r[2]))
            abs(r[1]) <= amaxD && (nD += 1; p === nothing ? (nfD += 1) : push!(eD, (p.cd - r[3]) / r[3]))
            -4 <= r[1] <= 8 && (nS += 1; p === nothing ? (nfS += 1) : (push!(A, r[1]); push!(Yd, r[2]); push!(Ym, p.cl)))
        end
        sd = length(A) >= 2 ? lsq(A, Yd)[1] : NaN; sm = length(A) >= 2 ? lsq(A, Ym)[1] : NaN
        conv = [p for p in values(M) if p.conv]
        clmax = isempty(conv) ? NaN : maximum(p -> p.cl, conv)
        amax = isempty(conv) ? NaN : first(a for (a, p) in M if p.conv && p.cl == clmax)
        out[code] = (L = (rmsv(eL), maxa(eL), nfL, nL), D = (rmsv(eD), maxa(eD), nfD, nD), S = (sm / sd - 1, sd, sm, nfS, nS), X = (clmax, amax, count(p -> !p.conv, values(M)), length(M)), M = M,
                     nfall = count(p -> !p.conv, values(M)), nall = length(M))
    end
    out
end
function vr!(id, st, getv, tolok, fmtv, margin_ok)
    vj = getv(st["jx"]); vx = getv(st["xf"])
    reg!(id * " V", "JXfoil", tolok(vj), fmtv(vj))
    reg!(id * " R", "JXfoil", margin_ok(vj, vx), "JXfoil " * fmtv(vj) * "  vs XFOIL " * fmtv(vx))
    reg!(id * " V", "XFOIL", tolok(vx), fmtv(vx); registered = false)
end
function parity!(id, pairs)
    n = 0; bad = String[]; g = zeros(3)
    for (ij, ix) in pairs
        Mj = model("jx", ij); Mx = model("xf", ix)
        for (a, pj) in Mj
            a <= 12 || continue
            px = get(Mx, a, BAD); (pj.conv && px.conv) || continue
            n += 1; d = (abs(pj.cl - px.cl), abs(pj.cd - px.cd), abs(pj.cm - px.cm)); g .= max.(g, [d[1], d[2] / px.cd, d[3]])
            (d[1] <= 0.002 && d[2] <= max(1e-5, 0.01 * px.cd) && d[3] <= 0.001) || push!(bad, @sprintf("%s %.2f: dC_L %.4f dC_D %.5f dC_m %.4f", ij, a, d...))
        end
    end
    reg!(id, "JXfoil", n > 0 && isempty(bad), @sprintf("%d points both converged (alpha <= 12); largest |dC_L| %.4f, |dC_D|/C_D %.2f %%, |dC_m| %.4f; %d outside%s", n, g[1], 100g[2], g[3], length(bad), isempty(bad) ? "" : ": " * join(first(bad, 6), "; ") * (length(bad) > 6 ? "; ..." : "")))
end
fL(v) = @sprintf("lift RMS %.4f max %.4f%s", v[1], v[2], nc(v[3], v[4]))
fD(v) = @sprintf("drag RMS %.1f %% max %.1f %%%s", 100v[1], 100v[2], nc(v[3], v[4]))
fS(v) = @sprintf("slope %.5f vs data %.5f /deg (%+.1f %%)%s", v[3], v[2], 100v[1], nc(v[4], v[5]))
function polar_checks!(tag, id, rows; dtol = (0.08, 0.15))
    st = tabulated(id, rows)
    say("-- ", tag, " (case ", id, "; JXfoil ", st["jx"].nall - st["jx"].nfall, " of ", st["jx"].nall, " points converged, XFOIL ", st["xf"].nall - st["xf"].nfall, " of ", st["xf"].nall, ")")
    vr!(tag * "-L", st, s -> s.L, v -> v[1] <= 0.03 && v[2] <= 0.05 && robust(v[3], v[4]), fL, (j, x) -> j[1] <= x[1] + 0.002 && j[2] <= x[2] + 0.002 && robust(j[3], j[4]))
    vr!(tag * "-S", st, s -> s.S, v -> abs(v[1]) <= 0.05 && robust(v[4], v[5]), fS, (j, x) -> abs(j[1]) <= abs(x[1]) + 0.01 && robust(j[4], j[5]))
    vr!(tag * "-D", st, s -> s.D, v -> v[1] <= dtol[1] && v[2] <= dtol[2] && robust(v[3], v[4]), fD, (j, x) -> j[1] <= x[1] + 0.01 && j[2] <= x[2] + 0.01 && robust(j[3], j[4]))
    st
end
# B1
st = polar_checks!("B1", "L6t", tmr_rows)
gmax = [maximum(r[2] for r in T[g]) for g in ("80", "120", "180")]; clx = mean(gmax)
fX(v) = @sprintf("C_Lmax %.4f at %.2f deg vs data %.4f (grit maxima %s): %+.1f %%%s", v[1], v[2], clx, join([@sprintf("%.4f", g) for g in gmax], ", "), 100 * (v[1] / clx - 1), nc(v[3], v[4]))
vr!("B1-X", st, s -> s.X, v -> abs(v[1] / clx - 1) <= 0.10 && robust(v[3], v[4]), fX, (j, x) -> abs(j[1] - clx) <= abs(x[1] - clx) + 0.002 && robust(j[3], j[4]))
parity!("B1-P", [("L6t", "L6t")])
# B2
polar_checks!("B2 IX 2.00e6", "L2t", P["IX 2.00e6"])
polar_checks!("B2 IX 3.99e6", "L4t", P["IX 3.99e6"])
polar_checks!("B2 I 2.00e6 free", "L2f", P["I 2.00e6"]; dtol = (0.12, 0.20))
for (id, nm) in (("L2f_n7", "Ncrit 7"), ("L2f_n11", "Ncrit 11"))
    M = model("jx", id); e = [(pick(M, r[1]).cd - r[3]) / r[3] for r in P["I 2.00e6"] if abs(r[1]) <= 8 && pick(M, r[1]) !== nothing]
    eL = [pick(M, r[1]).cl - r[2] for r in P["I 2.00e6"] if abs(r[1]) <= 10 && pick(M, r[1]) !== nothing]
    info!("B2 free " * nm, "JXfoil", @sprintf("drag RMS %.1f %% max %.1f %% (%d points); lift RMS %.4f max %.4f", 100rmsv(e), 100maxa(e), length(e), rmsv(eL), maxa(eL)))
end
say("-- B2-F (Table I free rows)")
for (id, a, cl, cd) in B2F_ROWS
    e = Dict(code => (p = pick(model(code, id), a); p === nothing ? NaN : (abs(a) > 5 ? p.cl - cl : (p.cd - cd) / cd)) for code in ("jx", "xf"))
    lift = abs(a) > 5; tol = lift ? 0.05 : 0.20; mg = lift ? 0.002 : 0.01
    f(v) = lift ? @sprintf("C_L error %+.4f (data %.4f)", v, cl) : @sprintf("C_D error %+.1f %% (data %.5f)", 100v, cd)
    nm = @sprintf("B2-F %s %.2f", id, a)
    reg!(nm * " V", "JXfoil", abs(e["jx"]) <= tol, f(e["jx"]))
    reg!(nm * " R", "JXfoil", abs(e["jx"]) <= abs(e["xf"]) + mg, "JXfoil " * f(e["jx"]) * " vs XFOIL " * f(e["xf"]))
    reg!(nm * " V", "XFOIL", abs(e["xf"]) <= tol, f(e["xf"]); registered = false)
end
parity!("B2-P", [(i, i) for i in ("L2t", "L4t", "L2f", "L4f", "L6f", "L9f")])
# B3
say("-- B3 (pitching moment near 10 deg)")
let errs = Dict("jx" => Float64[], "xf" => Float64[]), txt = Dict("jx" => String[], "xf" => String[])
    for (lab, id, a, cm) in B3_ROWS, code in ("jx", "xf")
        p = pick(model(code, id), a); e = p === nothing ? NaN : p.cm - cm
        push!(errs[code], e); push!(txt[code], @sprintf("%s %.2f: %+.4f", lab, a, e))
    end
    ok(v) = all(x -> isfinite(x) && abs(x) <= 0.006, v)
    reg!("B3 V", "JXfoil", ok(errs["jx"]), @sprintf("largest |dC_m| %.4f; ", maxa(errs["jx"])) * join(txt["jx"], "; "))
    reg!("B3 R", "JXfoil", maxa(errs["jx"]) <= maxa(errs["xf"]) + 0.001, @sprintf("largest |dC_m| JXfoil %.4f vs XFOIL %.4f", maxa(errs["jx"]), maxa(errs["xf"])))
    reg!("B3 V", "XFOIL", ok(errs["xf"]), @sprintf("largest |dC_m| %.4f; ", maxa(errs["xf"])) * join(txt["xf"], "; "); registered = false)
end
# B4
say("-- B4 (NACA 65(2)-415, TN 2149, Re 2.2e6)")
const B4MAP = Dict("rough0" => ("T0r", "T0r"), "rough5" => ("T5r", "T5r_xg"), "smooth0" => ("T0s", "T0s"), "smooth5" => ("T5s", "T5s_xg"))
function interp_grid(M, a, f)
    a0 = floor(a); p0 = pick(M, a0); p0 === nothing && return NaN
    a == a0 && return f(p0)
    p1 = pick(M, a0 + 1); p1 === nothing && return NaN
    f(p0) + (a - a0) * (f(p1) - f(p0))
end
function data_at(rows, a)                                    # linear interpolation of a digitised lift curve
    k = findfirst(r -> r[1] >= a, rows); k === nothing && return NaN
    rows[k][1] == a && return rows[k][2]; k == 1 && return NaN
    r0, r1 = rows[k-1], rows[k]; r0[2] + (a - r0[1]) * (r1[2] - r0[2]) / (r1[1] - r0[1])
end
function fitgrid(M, lo, hi)
    A = [a for (a, p) in M if p.conv && lo <= a <= hi && isinteger(a)]; sort!(A)
    lsq(A, [M[a].cl for a in A])
end
function cd_at_cl(M, cl)                                     # along the attached part of the polar (-8..10 deg), C_L increasing
    A = sort([a for (a, p) in M if p.conv && -8 <= a <= 10])
    for k in 1:length(A)-1
        c0, c1 = M[A[k]].cl, M[A[k+1]].cl
        (c0 <= cl <= c1) && c1 > c0 && return M[A[k]].cd + (cl - c0) * (M[A[k+1]].cd - M[A[k]].cd) / (c1 - c0)
    end
    NaN
end
for curve in ("rough0", "rough5", "smooth0", "smooth5")
    rows = TN[("LIFT", curve)]; drows = TN[("DRAG", curve)]; rough = startswith(curve, "rough")
    local st = Dict{String,Any}()
    for (k, code) in enumerate(("jx", "xf"))
        M = model(code, B4MAP[curve][k])
        eL = Float64[]; nf = 0; n = 0
        for r in rows
            -6 <= r[1] <= 8 || continue
            n += 1; v = interp_grid(M, r[1], p -> p.cl); isfinite(v) ? push!(eL, v - r[2]) : (nf += 1)
        end
        dz = [r for r in rows if -6 <= r[1] <= 4]; md, bd = lsq([r[1] for r in dz], [r[2] for r in dz]); mm, bm = fitgrid(M, -6, 4)
        ds = [r for r in rows if -4 <= r[1] <= 6]; sd = lsq([r[1] for r in ds], [r[2] for r in ds])[1]; sm = fitgrid(M, -4, 6)[1]
        eD = Float64[]; nfd = 0; nd = 0
        for r in drows
            0 <= r[1] <= 0.8 || continue
            nd += 1; v = cd_at_cl(M, r[1]); isfinite(v) ? push!(eD, (v - r[2]) / r[2]) : (nfd += 1)
        end
        st[code] = (L = (rmsv(eL), maxa(eL), nf, n), Z = (-bm / mm, -bd / md), S = (sm / sd - 1, sd, sm, 0, 1), D = (rmsv(eD), maxa(eD), nfd, nd),
                    nfall = count(p -> !p.conv, values(M)), nall = length(M))
    end
    say("-- B4 ", curve, " (JXfoil ", B4MAP[curve][1], ": ", st["jx"].nall - st["jx"].nfall, " of ", st["jx"].nall, " converged; XFOIL ", B4MAP[curve][2], ": ", st["xf"].nall - st["xf"].nfall, " of ", st["xf"].nall, ")")
    vr!("B4-L " * curve, st, s -> s.L, v -> v[1] <= 0.04 && v[2] <= 0.07 && robust(v[3], v[4]), fL, (j, x) -> j[1] <= x[1] + 0.002 && j[2] <= x[2] + 0.002 && robust(j[3], j[4]))
    vr!("B4-Z " * curve, st, s -> s.Z, v -> abs(v[1] - v[2]) <= 0.5, v -> @sprintf("zero-lift angle %.2f vs data %.2f deg (%+.2f)", v[1], v[2], v[1] - v[2]), (j, x) -> abs(j[1] - j[2]) <= abs(x[1] - x[2]) + 0.05)
    vr!("B4-S " * curve, st, s -> s.S, v -> abs(v[1]) <= 0.07, fS, (j, x) -> abs(j[1]) <= abs(x[1]) + 0.01)
    dt = rough ? (0.10, 0.20) : (0.15, 0.25)
    vr!("B4-D " * curve, st, s -> s.D, v -> v[1] <= dt[1] && v[2] <= dt[2] && robust(v[3], v[4]), fD, (j, x) -> j[1] <= x[1] + 0.01 && j[2] <= x[2] + 0.01 && robust(j[3], j[4]))
end
inc(code, id0, id5) = (p0 = pick(model(code, id0), 0.0); p5 = pick(model(code, id5), 0.0); (p0 === nothing || p5 === nothing) ? NaN : p5.cl - p0.cl)
dinc = Dict(s => data_at(TN[("LIFT", s * "5")], 0.0) - data_at(TN[("LIFT", s * "0")], 0.0) for s in ("rough", "smooth"))
for (s, tol) in (("rough", 0.04), ("smooth", 0.045))
    j = inc("jx", "T0" * s[1:1], "T5" * s[1:1]); x = inc("xf", "T0" * s[1:1], "T5" * s[1:1] * "_xg")
    f(v) = @sprintf("increment %.4f vs data %.4f (%+.4f)", v, dinc[s], v - dinc[s])
    reg!("B4-F " * s * " V", "JXfoil", abs(j - dinc[s]) <= tol, f(j))
    reg!("B4-F " * s * " R", "JXfoil", abs(j - dinc[s]) <= abs(x - dinc[s]) + 0.002, "JXfoil " * f(j) * " vs XFOIL " * f(x))
    reg!("B4-F " * s * " V", "XFOIL", abs(x - dinc[s]) <= tol, f(x); registered = false)
end
parity!("B4-P (flap 0, same file)", [("T0r", "T0r"), ("T0s", "T0s")])
for (s, r0, xid, jid) in (("rough", "T0r", "T5r_cross_jxgeo", "T5r_cross_xfgeo"), ("smooth", "T0s", "T5s_cross_jxgeo", "T5s_cross_xfgeo"))
    info!("B4 cross " * s, "both", @sprintf("increment at 0: XFOIL on JXfoil's outline %.4f, JXfoil on XFOIL's outline %.4f (mains: JXfoil %.4f, XFOIL %.4f)",
          inc("xf", r0, xid), inc("jx", r0, jid), inc("jx", r0, "T5" * s[1:1]), inc("xf", r0, "T5" * s[1:1] * "_xg")))
end
info!("B4 hinge y/t", "JXfoil", @sprintf("rough increment at 0: y/t 0.3 %.4f, 0.5 %.4f, 0.7 %.4f", inc("jx", "T0r", "h03_T5"), inc("jx", "T0r", "T5r"), inc("jx", "T0r", "h07_T5")))
# B5
say("-- B5 (the flap increment chain, alpha 0)")
invd = Dict{String,Float64}()
let f = joinpath(OUT, "jx", "inviscid.txt"); isfile(f) && for l in eachline(f); startswith(l, "#") && continue; w = split(l); invd[w[1]] = parse(Float64, w[2]); end; end
ginv(a, b) = get(invd, b, NaN) - get(invd, a, NaN)
chain = [("c0", "n66 Re 3e6 XTR 0.01 (A2)", ("c0_N0", "c0_N5"), ("c0_N0", "c0_N5"), ("n66.dat", "n66_f5.dat")),
         ("c1", "n66 XTR 0.05", ("c1_N0", "c1_N5"), ("c1_N0", "c1_N5"), ("n66.dat", "n66_f5.dat")),
         ("c2", "n66 free", ("c2_N0", "c2_N5"), ("c2_N0", "c2_N5"), ("n66.dat", "n66_f5.dat")),
         ("c3", "65(2)-415 Re 2.2e6 XTR 0.01", ("c3_T0", "c3_T5"), ("c3_T0", "c3_T5"), ("n652415.dat", "n652415_f5.dat")),
         ("c4", "65(2)-415 XTR 0.05 (B4 rough)", ("T0r", "T5r"), ("T0r", "c4_T5"), ("n652415.dat", "n652415_f5.dat")),
         ("c5", "65(2)-415 XTR 0.08", ("c5_T0", "c5_T5"), ("c5_T0", "c5_T5"), ("n652415.dat", "n652415_f5.dat")),
         ("c6", "65(2)-415 free (B4 smooth)", ("T0s", "T5s"), ("T0s", "c6_T5"), ("n652415.dat", "n652415_f5.dat"))]
C = Dict{String,Tuple{Float64,Float64}}()
for (c, lab, jj, xx, ff) in chain
    C[c] = (inc("jx", jj...), inc("xf", xx...))
    info!("B5-2 " * c, "both", @sprintf("%-30s JXfoil %.4f  XFOIL %.4f  (d %+.4f)  inviscid %.4f  (both codes on JXfoil's outline)", lab, C[c]..., C[c][1] - C[c][2], ginv(ff...)))
end
reg!("B5-1", "JXfoil", abs(C["c0"][2] - C["c0"][1]) <= 0.005, @sprintf("A2's configuration: XFOIL %.4f, JXfoil %.4f, difference %+.4f (rule 0.005): it is XFOIL's behaviour if YES", C["c0"][2], C["c0"][1], C["c0"][2] - C["c0"][1]); yesno = true)
reg!("B5-1 reproduces A2", "JXfoil", abs(C["c0"][1] - 0.14458) <= 0.0005, @sprintf("JXfoil %.5f vs A2's 0.14458", C["c0"][1]))
let c = Dict(k => v[1] for (k, v) in C), d = dinc["rough"]
    info!("B5-2 rule section", "JXfoil", @sprintf("c4 within 0.04 of the rough data (%.4f): %s (%+.4f); c0 0.09 or more below it: %s (%+.4f) -> section mismatch explains the 39 %%: %s",
          d, abs(c["c4"] - d) <= 0.04, c["c4"] - d, c["c0"] <= d - 0.09, c["c0"] - d, abs(c["c4"] - d) <= 0.04 && c["c0"] <= d - 0.09))
    info!("B5-2 factors", "JXfoil", @sprintf("section and Reynolds at XTR 0.01 (c3-c0) %+.4f; n66 trip 0.01->0.05 (c1-c0) %+.4f; n66 tripped->free (c2-c1) %+.4f; 65(2)-415 trip 0.01->0.05 (c4-c3) %+.4f, 0.05->0.08 (c5-c4) %+.4f, tripped->free (c6-c4) %+.4f; viscous share of the inviscid increment: n66 c0 %.2f, c2 %.2f; 65(2)-415 c4 %.2f, c6 %.2f",
          c["c3"] - c["c0"], c["c1"] - c["c0"], c["c2"] - c["c1"], c["c4"] - c["c3"], c["c5"] - c["c4"], c["c6"] - c["c4"],
          c["c0"] / ginv("n66.dat", "n66_f5.dat"), c["c2"] / ginv("n66.dat", "n66_f5.dat"), c["c4"] / ginv("n652415.dat", "n652415_f5.dat"), c["c6"] / ginv("n652415.dat", "n652415_f5.dat")))
    info!("B5-2 rule trip 0.01", "JXfoil", @sprintf("|c1-c0| %.4f, |c4-c3| %.4f -> the 0.01 c trip is a material part: %s", abs(c["c1"] - c["c0"]), abs(c["c4"] - c["c3"]), abs(c["c1"] - c["c0"]) > 0.04 || abs(c["c4"] - c["c3"]) > 0.04))
    info!("B5-2 rule trip position", "JXfoil", @sprintf("|c5-c4| %.4f -> trip-position sensitive inside the grit band: %s", abs(c["c5"] - c["c4"]), abs(c["c5"] - c["c4"]) > 0.04))
    info!("B5-2 rule physics", "JXfoil", @sprintf("c4 misses B4-F: %s (c4 - data %+.4f, %s) -> by the registered wording the 39 %% is not (only) the section: %s; its clause \"under-predicts this flap when tripped\" holds only for a miss below the data: %s",
          abs(c["c4"] - d) > 0.04, c["c4"] - d, c["c4"] > d ? "an over-prediction" : "an under-prediction", abs(c["c4"] - d) > 0.04, c["c4"] < d - 0.04))
end
# B6
say("-- B6 (panel count, JXfoil, descriptive; spread against 320 panels, flagged above a quarter of the point tolerance)")
let ref = model("jx", "P320_L6t")
    for a in (4.0, 10.0), np in (120, 160, 240)
        p = pick(model("jx", "P$(np)_L6t"), a); r = pick(ref, a)
        (p === nothing || r === nothing) && (info!("B6 L6t $(np) $(a)", "JXfoil", "not converged"); continue)
        dl = p.cl - r.cl; dd = (p.cd - r.cd) / r.cd; dm = p.cm - r.cm
        flag = abs(dl) > 0.05 / 4 || abs(dd) > 0.15 / 4 || abs(dm) > 0.006 / 4
        info!(@sprintf("B6 NACA 0012 %d deg %d", a, np), "JXfoil", @sprintf("dC_L %+.4f  dC_D %+.2f %%  dC_m %+.4f vs 320 panels (C_L %.4f C_D %.5f C_m %.4f)%s", dl, 100dd, dm, r.cl, r.cd, r.cm, flag ? "  FLAG" : ""))
    end
    i320 = inc("jx", "P320_T0r", "P320_T5r")
    for np in (120, 160, 240)
        i = inc("jx", "P$(np)_T0r", "P$(np)_T5r")
        info!("B6 flap increment $(np)", "JXfoil", @sprintf("rough increment %.4f vs %.4f at 320 panels (%+.4f)%s", i, i320, i - i320, abs(i - i320) > 0.04 / 4 ? "  FLAG" : ""))
    end
end

# ---- group C ----------------------------------------------------------------------------------------------------------------------
say("== Group C: CAD export round trip (deviation limit 1e-6 mm at chord 1000 mm)")
let f = joinpath(OUT, "C_roundtrip.txt")
    for l in (isfile(f) ? eachline(f) : String[])
        (startswith(l, "RESULT") || startswith(l, "AMENDED")) || continue
        w = split(l)
        if w[3] == "ERROR"; reg!("C " * w[2], "export", false, join(w[3:end], " ")); continue; end
        fwd = parse(Float64, w[4]); rev = parse(Float64, w[6]); ns = parse(Int, w[8]); ncur = parse(Int, w[10])
        ok = fwd <= 1e-6 && rev <= 1e-6 && ns == 0 && ncur >= 1
        txt = @sprintf("deviation forward %.2e mm, reverse %.2e mm on %d curve(s); %d structural check(s) failed", fwd, rev, ncur, ns)
        if w[1] == "RESULT"
            reg!("C " * w[2], "export", ok, txt)
        else   # descriptive (deviation D8): curves found by sampled length, face areas by a surface mesh
            info!("C " * w[2] * " amended", "export", (ok ? "would read HIT: " : "would read MISS: ") * txt)
        end
    end
end

# ---- summary ----------------------------------------------------------------------------------------------------------------------
regd = [r for r in R if r.registered]
nh = count(r -> r.outcome in ("HIT", "YES"), regd)
say(@sprintf("== %d registered readings: %d HIT (or YES), %d MISS (or NO)", length(regd), nh, length(regd) - nh))
open(joinpath(OUT, "readings.txt"), "w") do io
    for r in R; println(io, r.id, " | ", r.subject, " | ", r.outcome, " | ", r.registered ? "registered" : "reported", " | ", r.value); end
end
write(joinpath(OUT, "reading_tables.txt"), take!(TXT))
exit(nh == length(regd) ? 0 : 1)
