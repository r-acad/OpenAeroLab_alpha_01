# score.jl [case ...]: the test set read by rules L1 to L3 of PLAN.md. Written before any run of sets P and Q. RUNS=runs_m: the sweeps of Amendment 1 instead of the first runs
# (a run with the held decision counts as settled only if at most 73 cells, 0.1 %, ask for the other one).
# Two readings fixed here: (a) measured lift at an angle = straight line fitted to the measured points within 1.1 deg, or 2.3 deg where the points are sparse (the NACA 0012 has three grits);
# (b) "settles at its own top" = no unsettled run gives more lift than the largest settled one.
using TOML, Printf, Statistics
const H = @__DIR__; const S = joinpath(H, "..", "stall_correction_20261227"); const D = joinpath(H, "..", "laminar_design_20261226", "results")
const STORE = Dict("nlf0416" => joinpath(D, "d2", "store", "df377e90bb28f5e7_4a5d4ccdd15e_"), "naca4412" => joinpath(D, "d1", "store", "7b47a81db7e15f90_86fc53705ece_"))
# number, name, measured rows (file, section, layer), largest lift, its angle, files of a model at an angle
const CASES = [(1, "NLF(1)-0416 smooth", (S, "nlf0416", "free"), 1.767, 14.2), (2, "NLF(1)-0416 rough", (S, "nlf0416", "turb"), 1.769, 14.3), (3, "NACA 4412", (S, "naca4412", "free"), 1.52, 13.1),
               (4, "NACA 0012", (H, "naca0012", "trip"), 1.62, 17.15), (5, "S814", (H, "s814", "free"), 1.320, 10.8), (6, "S805", (H, "s805", "free"), 1.185, 14.2), (7, "NACA 63(3)-618", (H, "naca633618", "free"), 1.423, 10.5)]
const RUNS = get(ENV, "RUNS", "")
const SHORT = Dict("naca0012" => "0012", "s814" => "s814", "s805" => "s805", "naca633618" => "618")
rows(d, sec, layer) = [(parse(Float64, r[3]), parse(Float64, r[4])) for r in (split(l, ',') for l in eachline(joinpath(d, "measured.csv")) if !startswith(l, "#")) if r[1] == sec && r[2] == layer]
function meas(P, a)
    for w in (1.1, 2.3, 4.5)                                             # 4.5 since 28 Dec 2026 (review): the NACA 4412's points at low angles are 5.8 deg apart; before, 4 and 6 deg were left out unsaid
        Q = [p for p in P if abs(p[1] - a) <= w]; x = first.(Q); y = last.(Q); (length(Q) >= 2 && minimum(x) <= a + .3 && maximum(x) >= a - .3 && maximum(x) > minimum(x)) || continue
        mx, my = mean(x), mean(y); return my + sum((x .- mx).*(y .- my))/sum(abs2, x .- mx)*(a - mx)
    end; NaN
end
function runs(c, model)
    d, sec, layer = c[3]; O = NamedTuple[]
    for a in 0:.5:24
        f = RUNS != "" ? joinpath(H, "results", RUNS, @sprintf("%s_%s_%05.2f.toml", get(SHORT, sec, sec), model, a)) : d == S ? joinpath(S, "results", "runs", @sprintf("%s_%s_%s_%05.2f.toml", sec, model, layer, a)) : joinpath(H, "results", "runs", @sprintf("%s_%s_%05.2f.toml", SHORT[sec], model, a))
        RUNS != "" || isfile(f) || d != S || model != "plain" || (f = STORE[sec]*@sprintf("%.6f_%s.toml", a, layer == "free" ? "n9" : "turb")); isfile(f) || continue
        r = TOML.parsefile(f); (get(r, "sst_separation", [0.0])[1] > 0) == (model != "plain") || error("$f: its model is not the one its name says")
        push!(O, (a=a, cl=r["cl"], cd=r["cd"], ok=r["outcome"] == "STEADY" && get(r, "misfits", [0, 0])[1] <= 73))
    end; O
end
function read1(c, model)
    R = runs(c, model); P = rows(c[3]...); G = [r for r in R if r.ok]; isempty(G) && return nothing; t = G[argmax([r.cl for r in G])]
    low = [100*(r.cl/meas(P, r.a) - 1) for r in G if r.a <= c[5] - 5 && !isnan(meas(P, r.a))]
    no = [r.a for r in G if r.a <= c[5] - 5 && isnan(meas(P, r.a))]; isempty(no) || println("  $model: no measured value below the stall at ", join(no, ", "), " deg: left out")
    (top=t, err=100*(t.cl/c[4] - 1), last=t.a == maximum(r.a for r in R), own=!any(!r.ok && r.cl > t.cl for r in R), low=isempty(low) ? NaN : mean(abs, low), R=R)
end
if abspath(PROGRAM_FILE) == @__FILE__
    M = ["plain", "griffin", "m2900"]; want = isempty(ARGS) ? [c[1] for c in CASES] : parse.(Int, ARGS); E = Dict(m => Dict{Int,Any}() for m in M)
    for c in CASES; c[1] in want && !(RUNS != "" && c[1] == 2) || continue; P = rows(c[3]...); println(@sprintf("\n%d %s: measured %.3f at %.1f", c[1], c[2], c[4], c[5]))
        for m in M; q = read1(c, m); q === nothing && continue; E[m][c[1]] = q
            println(@sprintf("  %-8s largest settled %.4f at %4.1f  %+5.1f %%%s%s   below stall %.1f %%", m, q.top.cl, q.top.a, q.err, q.last ? " LAST ANGLE: lower bound" : "", q.own ? "" : " AN UNSETTLED RUN IS HIGHER", q.low))
            println("           ", join([@sprintf("%g:%s%.3f%s", r.a, r.ok ? "" : "(", r.cl, r.ok ? "" : ")") for r in q.R], "  ")); end
        A = sort(unique(vcat([[r.a for r in E[m][c[1]].R] for m in M if haskey(E[m], c[1])]...))); println("  measured ", join([@sprintf("%g:%.3f", a, meas(P, a)) for a in A], "  ")); end
    J = [1, 3, 4, 5, 6, 7]; println("\nL3 over cases ", J, " (case 3 also against the other tunnel, a tenth higher: 1.672)")
    for m in M; K = [i for i in J if haskey(E[m], i)]; isempty(K) && continue; e = [E[m][i].err for i in K]; e2 = [i == 3 ? 100*(E[m][i].top.cl/1.672 - 1) : E[m][i].err for i in K]; l = [E[m][i].low for i in K]
        println(@sprintf("  %-8s cases %s  mean abs. error %.1f %% (%.1f)  range %+.1f to %+.1f (%+.1f to %+.1f)  below stall %.1f %%  own top settled in %d of %d", m, K, mean(abs, e), mean(abs, e2), minimum(e), maximum(e), minimum(e2), maximum(e2), mean(filter(!isnan, l)), count(i -> E[m][i].own, K), length(K))); end
end
