# check.jl: the reviewer's own reading of results/runs_m (nothing taken from score.jl). julia --startup-file=no check.jl
# Part 1 audits every stored run; part 2 applies L1 to L3; part 3 varies what the verdict rests on; part 4 looks at what the rules do not.
using TOML, Printf, Statistics
const V = normpath(joinpath(@__DIR__, "..")); const S = normpath(joinpath(V, "..", "stall_correction_20261227")); const R = joinpath(V, "results", "runs_m")
const MODELS = ["plain" => [0.0], "griffin" => [0.275, -5e-4, 0.0], "m2900" => [0.29, -5e-4, 0.0]]
# case => file key, measured file, its key and layer, Reynolds number, section file, critical N (0: stations given)
const CASES = [1 => ("nlf0416", S, "nlf0416", "free", 4.0e6, joinpath(S, "sections", "nlf0416.dat"), 9), 3 => ("naca4412", S, "naca4412", "free", 3.0e6, joinpath(S, "sections", "naca4412.dat"), 9),
               4 => ("0012", V, "naca0012", "trip", 6.0e6, joinpath(V, "sections", "naca0012.dat"), 0), 5 => ("s814", V, "s814", "free", 1.5e6, joinpath(V, "sections", "s814.dat"), 9),
               6 => ("s805", V, "s805", "free", 1.0e6, joinpath(V, "sections", "s805.dat"), 9), 7 => ("618", V, "naca633618", "free", 1.5e6, joinpath(V, "sections", "naca633618.dat"), 9)]
csv(f) = (L = readlines(f); h = split(L[1], ','); [Dict(zip(h, parse.(Float64, split(l, ',')))) for l in L[2:end]])

# ---- the measured side: polars (the NACA 0012 has three, one after another: a new one begins where the angle falls) ----
function polars(dir, sec, layer)
    P = [Tuple{Float64,Float64}[]]
    for l in eachline(joinpath(dir, "measured.csv")); q = split(l, ','); (startswith(l, "#") || length(q) != 4 || q[1] != sec || q[2] != layer || l == "nlf0416,free,9.852,0.4194") && continue      # that row is the legend's mark in the figure it was read from
        a, c = parse(Float64, q[3]), parse(Float64, q[4]); !isempty(P[end]) && a < P[end][end][1] && push!(P, Tuple{Float64,Float64}[]); push!(P[end], (a, c)); end
    P
end
function between(p, a)                                                      # straight line between the two neighbouring points; nothing outside or across a gap of more than 6 degrees
    k = findlast(q -> q[1] <= a, p); k === nothing && p[1][1] - a <= 0.15 && (k = 1); (k === nothing || k == length(p)) && return NaN; (x, y), (X, Y) = p[k], p[k+1]; X - x > 6 ? NaN : y + (Y - y)*(a - x)/(X - x)
end
measured(P, a) = (v = filter(!isnan, [between(p, a) for p in P]); isempty(v) ? NaN : mean(v))
function tops(P); T = [p[argmax(last.(p))] for p in P]; (mean(last.(T)), mean(first.(T)), minimum(last.(T)), maximum(last.(T))); end

# ---- one run ----
function lift_from_surface(W, alpha)                                        # pressure and friction on the wall faces: an independent lift
    x = [w["x"] for w in W]; y = [w["y"] for w in W]; n = length(x); fx = fy = 0.0
    for i in 1:n; a, b = max(i-1, 1), min(i+1, n); tx, ty = x[b]-x[a], y[b]-y[a]; l = hypot(tx, ty); ds = W[i]["ds"]
        nx, ny = -ty/l, tx/l                                                # faces run clockwise from the lower trailing edge: this points outwards
        fx += (-W[i]["Cp"]*nx + W[i]["cfx"])*ds; fy += (-W[i]["Cp"]*ny + W[i]["cfy"])*ds; end
    fy*cosd(alpha) - fx*sind(alpha)
end
function re_from_friction(W, xmax)                                                # Thwaites' laminar layer on the run's own pressures, lower side: the Reynolds number its friction asks for
    x = [w["x"] for w in W]; cp = [w["Cp"] for w in W]; s0 = argmax(cp); I = 0.0; E = Float64[]; u(i) = sqrt(max(1 - cp[i], 0.0))
    for i in s0-1:-1:3; ds = W[i]["ds"]; I += 0.5*(u(i)^5 + u(i+1)^5)*ds; ue = u(i); du = (u(i-1) - u(i+1))/(W[i]["ds"] + 0.5*W[i-1]["ds"] + 0.5*W[i+1]["ds"]); lam = 0.45*du/ue^6*I
        0.0 < lam < 0.08 && 0.003 < x[i] < xmax || continue; shear = (lam + 0.09)^0.62; cf = 2*shear/sqrt(0.45*I/ue^6)*ue; push!(E, (cf/abs(W[i]["Cf"]))^2); end
    isempty(E) ? (NaN, 0) : (median(E), length(E))
end
outline(f) = (P = [parse.(Float64, split(l)) for l in eachline(f) if length(split(l)) == 2 && tryparse(Float64, split(l)[1]) !== nothing]; (first.(P), last.(P)))
function thickness(X, Y); n = argmin(X); U = sort(collect(zip(X[1:n], Y[1:n]))); L = sort(collect(zip(X[n:end], Y[n:end]))); maximum(between(U, x) - between(L, x) for x in .05:.005:.95); end
function off_section(W, X, Y)                                               # largest distance of a wall face's centre from the section file's outline
    maximum(W) do w; minimum(1:length(X)-1) do i; dx, dy = X[i+1]-X[i], Y[i+1]-Y[i]; t = clamp(((w["x"]-X[i])*dx + (w["y"]-Y[i])*dy)/(dx^2+dy^2), 0, 1); hypot(w["x"]-X[i]-t*dx, w["y"]-Y[i]-t*dy); end; end
end

# ---- part 1 ----
println("PART 1: audit of results/runs_m"); const RUN = Dict{Tuple{Int,String},Vector{NamedTuple}}()
let bad = 0, count = 0, W1 = 0.0, W2 = 0.0, W3 = 0.0, WR = Dict{Int,Vector{Float64}}(), OFF = 0.0
    for (c, (key, dir, sec, layer, re, foil, nc)) in CASES, (m, want) in MODELS
        X, Y = outline(foil); q = TOML.parsefile(joinpath(V, "requests_m", "$(key)_$m.toml")); O = NamedTuple[]; missing_ = Float64[]
        q["foil"] |> normpath == normpath(foil) || println("  !! $key $m: the request names another section"); parse(Float64, q["re"]) == re && parse(Int, q["ncrit"]) == nc || println("  !! $key $m: request's Re or N")
        logs = [match(r"^CASE \S+ alpha\s+(\S+) from (\S+)\s+(\S+)\s+\d+ steps.*?CL (\S+) CD (\S+)", l) for l in eachline(joinpath(V, "results", "sweeps", "$(key)_$m.log"))]; logs = [(parse(Float64, l[1]), l[2], l[3], parse(Float64, l[4])) for l in logs if l !== nothing]
        for (i, a) in enumerate(q["alpha"])
            f = joinpath(R, @sprintf("%s_%s_%05.2f.toml", key, m, a)); isfile(f) || (push!(missing_, a); continue); r = TOML.parsefile(f); h = csv(f*".history.csv"); w = csv(f*".surface.csv"); e = h[end]; count += 1; P = String[]
            say(ok, t) = ok || push!(P, t); ok = r["outcome"] == "STEADY" && r["misfits"][1] <= 73
            say(r["foil"] == basename(foil), "section name"); say(parse(Float64, r["re"]) == re, "Re"); say(parse(Int, r["ncrit"]) == nc, "N"); say(r["trip"] == q["trip"][i], "stations"); say(r["alpha"] == a, "angle")
            say(m == "plain" ? r["sst_separation"][1] == 0 : r["sst_separation"] ≈ want, "model"); o = off_section(w, X, Y); OFF = max(OFF, o); say(o < 1e-4, @sprintf("off the section by %.1e", o))
            cs = lift_from_surface(w, a); ok && (W1 = max(W1, abs(cs/r["cl"] - 1))); say(abs(cs/r["cl"] - 1) < 5e-3, @sprintf("lift from the wall %.4f", cs))
            rr, n = re_from_friction(w, min(0.5, r["transition"]["lower"] - 0.01)); n > 2 && push!(get!(WR, c, Float64[]), rr)
            if ok; say(e["steady"] <= 1e-6 && e["k"] <= 1e-7 && e["w"] <= 1e-7, @sprintf("last residuals %.1e %.1e %.1e", e["steady"], e["k"], e["w"])); t = [x["CL"] for x in h[max(1, end-9):end]]; s = (maximum(t) - minimum(t))/r["cl"]; W2 = max(W2, s); say(s < 1e-3, @sprintf("lift moved %.1e in the last 10 steps", s)); say(abs(e["CL"] - r["cl"]) < 1e-6, "history's end")
                T = r["transition"]; d = maximum(abs(T["$(s)_reading"] - T[s]) for s in ("upper", "lower")); W3 = max(W3, d); say(!any(T["$(s)_$t"] for s in ("upper", "lower"), t in ("refused", "spent")), "station refused or spent"); say(d < 0.01, @sprintf("station and reading %.4f apart", d)); end
            L = [l for l in logs if l[1] == a]; isempty(L) || say(any(abs(l[4] - r["cl"]) < 1e-6 for l in L), "not the log's lift (file newer than the log, or the reverse)")
            isempty(P) || (bad += 1; println(@sprintf("  %s %s %g (%s): ", key, m, a, ok ? "counted" : "not counted"), join(P, "; ")))
            push!(O, (a=a, cl=r["cl"], cd=r["cd"], ok=ok, start=r["start"], held=r["held"], up=r["transition"]["upper"], upr=r["transition"]["upper_reading"], cm=r["cm"], other=maximum([l[4] for l in L if l[3] != "STEADY"]; init=-Inf)))
        end
        RUN[c, m] = O; u = [x.a for x in O if !x.ok]; (isempty(missing_) && isempty(u)) || println("  $key $m: asked $(length(q["alpha"])), stored $(length(O)), unsettled at $u, never run or without a start: $missing_")
    end
    println(@sprintf("  %d runs read, %d with a remark. Counted runs: lift from the wall within %.2e of the stored one; lift moves at most %.1e in the last 10 steps; station and reading at most %.4f chord apart; wall faces within %.1e of the section file", count, bad, W1, W2, W3, OFF))
    println("  thickness of the section files, %: ", join([@sprintf("%s %.2f", k[1], 100*abs(thickness(outline(k[6])...))) for (_, k) in CASES], ", "))
    println("  Reynolds number asked for by the laminar friction (Thwaites; median over angles and models): ", join([@sprintf("case %d %.2fe6 (%.1f)", c, median(WR[c])/1e6, Dict(CASES)[c][5]/1e6) for (c, _) in CASES if haskey(WR, c)], ", "))
end

# ---- part 2 ----
println("\nPART 2: L1 to L3, own arithmetic"); const Q = Dict{Tuple{Int,String},Any}(); const TOP = Dict{Int,Any}()
for (c, (key, dir, sec, layer, _...)) in CASES
    P = polars(dir, sec, layer); T = tops(P); TOP[c] = T; println(@sprintf("%d %-9s measured top %.4f at %.1f (%d polar(s), %.4f to %.4f)", c, key, T[1], T[2], length(P), T[3], T[4]))
    for (m, _) in MODELS; O = RUN[c, m]; G = [x for x in O if x.ok]; t = G[argmax([x.cl for x in G])]; hi = [x for x in O if !x.ok && max(x.cl, x.other) > t.cl]
        rel(x) = 100*(x.cl/measured(P, x.a) - 1); low = filter(!isnan, [rel(x) for x in G if x.a <= T[2] - 5]); near = filter(!isnan, [rel(x) for x in G if T[2] - 5 < x.a <= T[2]]); past = filter(!isnan, [rel(x) for x in G if x.a > T[2] + 0.5])
        Q[c, m] = (cl=t.cl, a=t.a, err=100*(t.cl/T[1] - 1), own=isempty(hi), last=t.a == maximum(x.a for x in O), low=mean(abs, low), lown=length(low), near=isempty(near) ? NaN : mean(near), past=isempty(past) ? NaN : mean(past), at=isnan(measured(P, t.a)) ? NaN : rel(t))
        z = Q[c, m]; println(@sprintf("    %-8s top %.4f at %4.1f %+6.2f %%%s%s; up to 5 deg before the top %.1f %% (%d angles); the 5 deg before the top %+.1f %%; after it %+.1f %%", m, z.cl, z.a, z.err, z.own ? "" : " UNSETTLED HIGHER "*join([@sprintf("%g:%.4f", x.a, max(x.cl, x.other)) for x in hi], ' '), z.last ? " LAST ANGLE" : "", z.low, z.lown, z.near, z.past)); end
end
const OTHER = 1.672
err(c, m; other=false, ref=nothing) = 100*(Q[c, m].cl/(ref !== nothing ? ref : other && c == 3 ? OTHER : TOP[c][1]) - 1)
function l3(J, m; other=false, E=nothing)
    e = E === nothing ? [err(c, m; other) for c in J] : E[1]; p = E === nothing ? [err(c, "plain"; other) for c in J] : E[2]; a, b = mean(abs, e), mean(abs, p); w = maximum(abs, e); la, lb = mean(Q[c, m].low for c in J), mean(Q[c, "plain"].low for c in J); own = count(c -> Q[c, m].own, J)
    (a <= 2b/3 && w <= 10 && la <= lb + 1 && own == length(J), @sprintf("mean %.2f of %.2f (allowed %.2f)  worst %.2f  L2 %.2f against %.2f  own top %d of %d", a, b, 2b/3, w, la, lb, own, length(J)))
end
const J6 = [1, 3, 4, 5, 6, 7]
for m in ("griffin", "m2900"), o in (false, true); J = m == "m2900" ? [1, 3, 4, 5, 6] : J6; ok, t = l3(J, m; other=o); println(@sprintf("  L3 %-8s %-22s %s  %s", m, o ? "case 3 against 1.672" : "case 3 against TR 824", ok ? "MET    " : "NOT MET", t), m == "m2900" ? "  (without case 7, not run through)" : ""); end

# ---- part 3 ----
println("\nPART 3: how firm")
for o in (false, true); println("  leaving one case out, published correction, ", o ? "case 3 against 1.672: " : "TR 824: ", join([@sprintf("-%d %s", c, l3(filter(!=(c), J6), "griffin"; other=o)[1] ? "met" : "NOT") for c in J6], ", ")); end
println("  only the cases neither used by the correction's authors nor known when the rules were written (4, 6, 7): ", l3([4, 6, 7], "griffin"))
println(@sprintf("  case 3, other tunnel: lift %.4f is %+.3f %% of 1.672; the lift may fall by %.4f (%.2f %%) before 10 %% is passed", Q[3, "griffin"].cl, err(3, "griffin"; other=true), Q[3, "griffin"].cl - 0.9*OTHER, 100*(1 - 0.9*OTHER/Q[3, "griffin"].cl)))
println(@sprintf("  case 7: %+.2f %%; the lift may fall by %.2f %%", err(7, "griffin"), 100*(1 - 0.9*TOP[7][1]/Q[7, "griffin"].cl)))
println(@sprintf("  case 4, 0.29: %+.2f %% on the mean of the three grits, %+.2f on the lowest, %+.2f on the highest", err(4, "m2900"), err(4, "m2900"; ref=TOP[4][3]), err(4, "m2900"; ref=TOP[4][4])))
let f = joinpath(S, "results", "sweep", "tmr.csv"); println("  Coles and Wadcock's own condition (13.87 deg, Re 1.52e6, tripped; measured lift 1.668), ", relpath(f, V), ":"); for l in eachline(f); println("      ", l); end; end
let S1 = 0.0116009617, G1 = 0.0122218088 - 0.0116009617, C1 = Q[3, "griffin"].cl, f = TOML.parsefile(joinpath(S, "results", "runs", "naca4412_griffin_free_14.00.toml")), t = f["transition"]; g2 = t["upper_reading"] - t["upper"]; z = G1/(G1 - g2); c = C1 + z*(f["cl"] - C1)
    println(@sprintf("  case 3, 14 deg: station %.5f reads %.5f, lift %.4f; station %.5f reads %.5f, lift %.4f; station = reading on the straight line between them: %.5f, lift %.4f, %+.2f %% of 1.520, %+.2f %% of 1.672", S1, S1 + G1, C1, t["upper"], t["upper_reading"], f["cl"], S1 + z*(t["upper"] - S1), c, 100*(c/1.52 - 1), 100*(c/OTHER - 1))); end
let g(k, a) = TOML.parsefile(joinpath(S, "results", "runs", "$(k)_turb_$(a).00.toml")); println("  Fine against Standard mesh, published correction, stored on 27 Dec (tripped at 1 %): ", join([(u = g("$(c)_griffinfine", a); v = g("$(c)_griffin", a); @sprintf("%s %d: %+.2f %%%s", c, a, 100*(u["cl"]/v["cl"] - 1), u["outcome"] == "STEADY" ? "" : " (Fine not settled)")) for (c, a) in (("nlf0416", 12), ("nlf0416", 13), ("nlf0416", 14), ("naca4412", 14), ("naca4412", 15))], ", "))
    println("    so on the Fine mesh, if it falls by 1.1 to 2.1 % there too: case 3 against 1.672 ", join([@sprintf("%+.1f", 100*(Q[3, "griffin"].cl*(1 - d)/OTHER - 1)) for d in (.011, .021)], " to "), " %, case 7 ", join([@sprintf("%+.1f", 100*(Q[7, "griffin"].cl*(1 - d)/TOP[7][1] - 1)) for d in (.011, .021)], " to "), " %"); end
let a = joinpath(S, "..", "laminar_design_20261226", "results", "d2", "store", "df377e90bb28f5e7_4a5d4ccdd15e_16.000000_turb.toml"), p = 100*(TOML.parsefile(a)["cl"]/1.7687 - 1), q = 100*(TOML.parsefile(joinpath(S, "results", "runs", "nlf0416_griffin_turb_13.00.toml"))["cl"]/1.7687 - 1); e = vcat([err(c, "griffin"; other=true) for c in J6], q); f = vcat([err(c, "plain"; other=true) for c in J6], p)
    println(@sprintf("  case 2 (rough; it fitted 0.29 only): plain %+.2f %%, published %+.2f %%. With it, seven cases, other tunnel: published mean %.2f, plain %.2f, worst %.2f", p, q, mean(abs, e), mean(abs, f), maximum(abs, e))); end
let e = vcat([err(c, "griffin") for c in J6 if c != 3], 100*(1.366337/1.668 - 1)), f = vcat([err(c, "plain") for c in J6 if c != 3], 100*(1.648033/1.668 - 1)); println(@sprintf("  case 3 as Coles and Wadcock ran it (computed there, tmr.csv): published %+.1f %%, plain %+.1f %%; then L3: mean %.2f of %.2f, worst %.1f: %s", e[end], f[end], mean(abs, e), mean(abs, f), maximum(abs, e), maximum(abs, e) <= 10 ? "met" : "NOT MET")); end
println(@sprintf("  case 7 against NACA's own tunnel at Re 3e6 (TR 824 p. 173, about 1.40): published %+.1f %%, plain %+.1f %%; case 4 against the range of McCroskey's figure 13 at Re 6e6 (about 1.59 to 1.66): published %+.1f to %+.1f %%, 0.29 %+.1f to %+.1f %%", err(7, "griffin"; ref=1.40), err(7, "plain"; ref=1.40), err(4, "griffin"; ref=1.66), err(4, "griffin"; ref=1.59), err(4, "m2900"; ref=1.66), err(4, "m2900"; ref=1.59)))
println("  case 4: chord fraction of the stagnation point (the lower grit stands at 0.05): ", join([(w = csv(joinpath(R, @sprintf("0012_griffin_%05.2f.toml.surface.csv", a))); i = argmax([q["Cp"] for q in w]); @sprintf("%g: %.3f", a, w[i]["x"])) for a in (8, 10, 12, 14, 16, 18)], ", "))
println("  mean signed error, TR 824: ", join([@sprintf("%s %+.1f", m, mean(err(c, m) for c in (m == "m2900" ? [1, 3, 4, 5, 6] : J6))) for (m, _) in MODELS], ", "), "; 0.29 at Coles and Wadcock's condition ", @sprintf("%+.1f %%", 100*(1.519986/1.668 - 1)))
println("  per case L2, published minus plain, points: ", join([@sprintf("%d %+.1f", c, Q[c, "griffin"].low - Q[c, "plain"].low) for c in J6], ", "))
println("  the first solver against this one, both settled (difference in lift, %):")
for (c, (key, _, sec, layer, _...)) in CASES, (m, _) in MODELS
    D = String[]; for x in RUN[c, m]; f = c in (1, 3) ? joinpath(S, "results", "runs", @sprintf("%s_%s_free_%05.2f.toml", sec, m, x.a)) : joinpath(V, "results", "runs", @sprintf("%s_%s_%05.2f.toml", key, m, x.a)); isfile(f) || continue
        r = TOML.parsefile(f); r["outcome"] == "STEADY" && x.ok && get(r, "trip", "") in ("", TOML.parsefile(joinpath(V, "requests_m", "$(key)_$m.toml"))["trip"][findfirst(==(x.a), TOML.parsefile(joinpath(V, "requests_m", "$(key)_$m.toml"))["alpha"])]) && push!(D, @sprintf("%g %+.2f", x.a, 100*(x.cl/r["cl"] - 1))); end
    isempty(D) || println("      $key $m: ", join(D, ", "))
end
println("  the repeat of S805, published (runs_m) against the first one (v2_trial): ", join([(f = joinpath(V, "results", "v2_trial", @sprintf("s805_griffin_%05.2f.toml", x.a)); r = TOML.parsefile(f); @sprintf("%g %+.3f%s", x.a, 100*(x.cl/r["cl"] - 1), mtime(joinpath(R, basename(f))) > mtime(joinpath(R, "s805_griffin_17.00.toml")) + 3600 || x.a == 17 && time() - mtime(joinpath(R, basename(f))) < 7200 ? "" : " (not repeated yet)")) for x in RUN[6, "griffin"]], ", "))

# ---- part 4 ----
println("\nPART 4: what L1 to L3 do not see. Published against plain, % change at the same angle, both settled")
for (c, (key, _...)) in CASES; A = RUN[c, "plain"]; B = RUN[c, "griffin"]; println(@sprintf("  %-9s", key), join([(p = A[findfirst(y -> y.a == x.a, A)]; @sprintf("%g: CL %+.1f CD %+.1f", x.a, 100*(x.cl/p.cl - 1), 100*(x.cd/p.cd - 1))) for x in B if x.ok && x.a <= 12 && any(y -> y.a == x.a && y.ok, A)], "; ")); end
# drag: points read by the reviewer from the reports' figures (about +-2 %): TP-1861 fig. 11(d), TR 824 p. 141 (circles), SR-440-6919 fig. 13(c), SR-440-6917 fig. 15(c)
const DRAG = Dict(1 => [(.912, .0067), (1.123, .00865), (1.325, .0107), (1.513, .0132), (1.60, .0151), (1.675, .0178)], 3 => [(1.047, .0085), (1.189, .0125), (1.337, .0163), (1.452, .0207)], 5 => [(.87, .0102), (.98, .0105), (1.087, .0109), (1.243, .0132), (1.259, .0154)], 6 => [(.711, .0077), (.841, .0079), (.902, .0097), (.976, .0127)])
println("  drag at the measured lift, computed against measured, %:")
for c in (1, 3, 5, 6), (m, _) in MODELS; G = [(x.cl, x.cd) for x in RUN[c, m] if x.ok && x.a <= Q[c, m].a]; G = [G[i] for i in eachindex(G) if i == 1 || G[i][1] > maximum(g[1] for g in G[1:i-1])]
    println(@sprintf("      case %d %-8s", c, m), join([(d = between(G, l); isnan(d) ? @sprintf("%.3f: -", l) : @sprintf("%.3f: %+.0f", l, 100*(d/k - 1))) for (l, k) in DRAG[c]], ", ")); end
println("  settled of asked: ", join([@sprintf("%s %d of %d", m, sum(count(x -> x.ok, RUN[c, m]) for (c, _) in CASES), sum(length(TOML.parsefile(joinpath(V, "requests_m", "$(k[1])_$m.toml"))["alpha"]) for (_, k) in CASES)) for (m, _) in MODELS], ", "))
println("  counted runs with a held decision: ", join([@sprintf("%s %d", m, sum(count(x -> x.ok && x.held > 0, RUN[c, m]) for (c, _) in CASES)) for (m, _) in MODELS], ", "))
