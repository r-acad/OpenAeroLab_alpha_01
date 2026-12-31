# the search functions themselves, driven by modelled readings; the loop repeats the march's order: a flow that stands still is read, a flow that breaks up is taken back and read again
using Printf
const SOLVER = joinpath(ARGS[1], "solvers", "pbcav_s1030"); s = replace(read(joinpath(ARGS[1], "tools/tests/pbcav_transition.jl"), String), "\r\n" => "\n")
include_string(Main, replace(s[1:first(findfirst("@testset \"the predicted transition\" begin\n", s))-1], r"const SOLVER = [^\n]*\n" => ""), "head")
const t = case(; kw=Dict("PB_SST_NCRIT" => "9")).w.turb.tr; const J = P.TRANSITION_JUMP
# random pairs of sides with a known truth. Side i reads: a plain function (slope k, one fixed point), or a leap by d at q; a flow breaks up beyond a limit of its own (q + b), or when a move was longer than m, or by chance.
# q, the limit and the fixed point follow the other side by c. The end is judged against the truth AT THE OTHER SIDE'S FINAL STATION.
using Random
at(x, d) = P.station_of(t, x, d)
get_(q, k) = get(q, k, false)
function one(rng; verbose=false, cs=(-0.3, -0.1, 0.0, 0.1, 0.3), chance=0.0, mlong=Inf, both=false)
    side() = (; kind=both ? :leap : rand(rng, (:plain, :leap)), f0=rand(rng, 0.3:0.01:0.6), k=rand(rng, (-0.8, -0.5, 0.0, 0.3, 0.6)), d=rand(rng, (0.007, 0.012, 0.03, 0.08)), b=rand(rng, (0.0, 0.002, 0.004, 0.009, 0.05, Inf)), c=rand(rng, cs), s0=rand(rng, (-0.06, -0.03, -0.012, -0.004, 0.004, 0.012, 0.03)))
    U = side(); L = side(); o = (U.f0, L.f0)
    place(S, oth, o0) = S.f0 + S.c*(oth - o0)
    read_(S, x, q) = S.kind === :plain ? q + S.k*(x - q) : x < q - 0.002 ? x + max(0.4*(q - x), 0.0021) : x < q + 0.02 ? q + S.d : q - 0.02
    brk(S, x, q) = S.kind === :leap && x > q + S.b
    start(S) = S.f0 + (S.kind === :leap ? min(S.s0, -0.0005) : S.s0)
    P.restart_transition!(t, at(start(U), 1), at(start(L), -1); handed=true); n = 0; nb = 0; good = (start(U), start(L)); path = String[]
    while n < 300
        n += 1; u, l = P.transition_stations(t)
        if n > 1 && (brk(U, u, place(U, l, o[2])) || brk(L, l, place(L, u, o[1])) || max(abs(u - good[1]), abs(l - good[2])) > mlong || rand(rng) < chance)
            nb += 1; P.refuse_move!(t); push!(path, @sprintf("x(%.4f/%.4f)", u, l)); u, l = P.transition_stations(t); maximum(abs.((u, l) .- good)) < 1e-9 || error("restored stations differ")
        end
        good = (u, l); push!(path, @sprintf("%.4f/%.4f", u, l)); t.up.r = at(clamp(read_(U, u, place(U, l, o[2])), 0.001, 0.9), 1); t.lo.r = at(clamp(read_(L, l, place(L, u, o[1])), 0.001, 0.9), -1)
        P.follow_transition!(t, true) > 0 || break
    end
    u, l = P.transition_stations(t); rec = P.transition_record(t); a, b = P.transition_reading(t); bad = String[]
    for (S, x, r, oth, o0, nm) in ((U, u, a, l, o[2], "upper"), (L, l, b, u, o[1], "lower"))
        q = place(S, oth, o0); near = abs(x - r) <= 0.0021; J = P.TRANSITION_JUMP; ref = get_(rec, nm*"_refused"); sp = get_(rec, nm*"_spent")
        truth = S.kind === :plain ? abs(x - r) : abs(x - q - min(S.d, 0.02))                       # how far from a proper end: the reading, or the place of the leap
        lim = S.kind === :leap ? q + S.b - x : Inf
        near || sp || (ref ? min(abs(lim), truth) < 1.6J : truth < 1.6J) || push!(bad, @sprintf("%s %s off %.4f%s", nm, S.kind, truth, ref ? " refused" : " UNMARKED"))
        ref && S.kind === :plain && push!(bad, nm*" plain side marked refused")
    end
    verbose && println("   ", (U=U, L=L), "\n   ", join(path, " "), "\n   reads ", round.((a, b); digits=4), " tries ", (t.up.tries, t.lo.tries), " ", bad)
    step(S, x, r, u2, l2) = nothing
    broken(uu, ll) = brk(U, uu, place(U, ll, o[2])) || brk(L, ll, place(L, uu, o[1]))
    stale = String[]
    if get_(rec, "upper_refused") && abs(a - u) > 0.0021; w = u + sign(a - u)*1.05*P.TRANSITION_JUMP; broken(w, l) || push!(stale, @sprintf("upper refused at %.4f, reads %.4f, but %.4f/%.4f holds", u, a, w, l)); end
    if get_(rec, "lower_refused") && abs(b - l) > 0.0021; w = l + sign(b - l)*1.05*P.TRANSITION_JUMP; broken(u, w) || push!(stale, @sprintf("lower refused at %.4f, reads %.4f, but %.4f/%.4f holds", l, b, u, w)); end
    far = max(get_(rec, "upper_refused") ? abs(a - u) : 0.0, get_(rec, "lower_refused") ? abs(b - l) : 0.0)
    verbose && println("   ", stale)
    (; n, nb, stale, far, bad, spent=get_(rec, "upper_spent") || get_(rec, "lower_spent"), single=hasproperty(t, :single) && t.single)
end
for (nm, kw) in (("limits by place", (;)), ("limits by place, sides independent", (; cs=(0.0,))), ("both leap, independent", (; both=true, cs=(0.0,))), ("both sides leap", (; both=true)), ("weakly coupled (0.1)", (; cs=(-0.1, 0.1))), ("moves over 0.008 break the flow", (; mlong=0.008)), ("a tenth lost by chance, independent", (; chance=0.1, cs=(0.0,))))
    N = 20000; R = [one(Xoshiro(i); kw...) for i in 1:N]; B = findall(r -> !isempty(r.bad), R); un = count(r -> any(contains("UNMARKED"), r.bad), R); pl = count(r -> any(contains("plain side marked"), r.bad), R)
    println(nm, ": ", N, " pairs, wrong ends ", length(B), " (unmarked ", un, ", plain side marked refused ", pl, "), endless ", count(r -> r.n >= 300, R), ", spent ", count(r -> r.spent, R), ", single ", count(r -> r.single, R), "; flows mean ", round(sum(r -> r.n, R)/N; digits=1), " most ", maximum(r -> r.n, R), ", taken back mean ", round(sum(r -> r.nb, R)/N; digits=2))
    Z = findall(r -> !isempty(r.stale), R); println("   refused though one step on still holds: ", length(Z), ", plain sides refused: ", pl, ", taken back mean there ", isempty(Z) ? 0 : sum(i -> R[i].nb, Z)/length(Z))
    for i in first(Z, 2); println("  seed ", i); one(Xoshiro(i); kw..., verbose=true); end
end
