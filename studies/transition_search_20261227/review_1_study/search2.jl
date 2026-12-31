# the search functions themselves, driven by modelled readings; the loop repeats the march's order: a flow that stands still is read, a flow that breaks up is taken back and read again
using Printf
const SOLVER = joinpath(ARGS[1], "solvers", "pbcav_s1030"); s = replace(read(joinpath(ARGS[1], "tools/tests/pbcav_transition.jl"), String), "\r\n" => "\n")
include_string(Main, replace(s[1:first(findfirst("@testset \"the predicted transition\" begin\n", s))-1], r"const SOLVER = [^\n]*\n" => ""), "head")
const t = case(; kw=Dict("PB_SST_NCRIT" => "9")).w.turb.tr; const J = P.TRANSITION_JUMP
at(x, d) = P.station_of(t, x, d)
function go(u0, l0, ru, rl, breaks; log=false, nmax=200)
    P.restart_transition!(t, at(u0, 1), at(l0, -1); handed=true); n = 0; nb = 0; path = String[]; good = (u0, l0)
    while n < nmax
        n += 1; u, l = P.transition_stations(t)
        if n > 1 && breaks(u, l, nb); nb += 1; P.refuse_move!(t); push!(path, @sprintf("x(%.4f/%.4f)", u, l)); u, l = P.transition_stations(t); maximum(abs.((u, l) .- good)) < 1e-9 || println("   RESTORED STATIONS DIFFER ", (u, l), good); end
        good = (u, l); t.up.r = at(clamp(ru(u, l), 0.001, 0.9), 1); t.lo.r = at(clamp(rl(u, l), 0.001, 0.9), -1); push!(path, @sprintf("%.4f/%.4f", u, l))
        P.follow_transition!(t, true) > 0 || break
    end
    u, l = P.transition_stations(t); q = P.transition_record(t); a, b = P.transition_reading(t)
    log && (println("   ", join(path, " ")); @printf("   ended after %d readings, %d taken back: upper %.4f reads %.4f refused %s tries %d; lower %.4f reads %.4f refused %s tries %d\n", n, nb, u, a, get(q,"upper_refused",missing), t.up.tries, l, b, get(q,"lower_refused",missing), t.lo.tries))
    (; n, nb, u, l, a, b, ur=get(q,"upper_refused",missing), lr=get(q,"lower_refused",missing), bu=(t.up.a, t.up.b), bl=(t.lo.a, t.lo.b), tu=t.up.tries, tl=t.lo.tries)
end
println("CAP: reading g behind the station up to a fixed point at 0.80, start 0.633, no flow breaks up")
for g in (0.006, 0.009, 0.012); r = go(0.42, 0.633, (u, l) -> 0.42, (u, l) -> l < 0.80 ? l + g : 0.80, (_...) -> false); println("  g ", g, ": ended after ", r.n, " readings at ", round(r.l; digits=4), " reads ", round(r.b; digits=4), " refused ", r.lr, " tries ", r.tl); end
if isdefined(P, :refuse_move!)
    # both sides: the upper reading is a plain function of its station (slope k), no leap, no break-up of its own; the lower one leaps by d at q and breaks the flow beyond q + b
    N = 0; far = 0; farflag = 0; lone = 0; worst = 0.0; loop = 0
    for du in (-0.05, -0.03, -0.015, 0.015, 0.03, 0.05), k in (-0.5, 0.0, 0.3), d in (0.007, 0.012, 0.03), b in (0.0, 0.002, 0.004, 0.009), s0 in (0.0005, 0.006, 0.02)
        fix = 0.35; q = 0.62; f(u) = fix + k*(u - fix); g(l) = l < q - 0.002 ? l + max(0.4*(q - l), 0.0021) : l < q + 0.02 ? q + d : q - 0.02
        r = go(fix + du, q - s0, (u, l) -> f(u), (u, l) -> g(l), (u, l, _) -> l > q + b); global N += 1; r.n >= 200 && (global loop += 1); off = abs(r.u - fix)
        x = go(fix + du, q - s0, (u, l) -> f(u), (u, l) -> l, (_...) -> false); abs(x.u - fix) > 0.005 && (global lone += 1)
        off > 0.005 && (global far += 1; r.ur && (global farflag += 1); global worst = max(worst, off))
    end
    println("BOTH SIDES: ", N, " cases; upper side ends more than 0.005 from its one fixed point in ", far, " (marked refused in ", farflag, "), worst ", round(worst; digits=4), "; with the lower side at rest ", lone, "; endless ", loop)
end
