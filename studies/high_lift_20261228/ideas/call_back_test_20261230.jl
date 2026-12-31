# call_test.jl <solver>: the station rule alone (to go into tools/tests/pbcav_transition.jl)
using Test; const SOLVER = ARGS[1]; include(joinpath(SOLVER, "src", "pbcav", "PBCav.jl")); const P = PBCav
s = replace(read(joinpath(SOLVER, "..", "..", "tools", "tests", "pbcav_transition.jl"), String), "\r\n" => "\n"); a = findfirst("const BASE", s)[1]; b = findfirst("@testset \"the predicted transition\"", s)[1]; include_string(Main, s[a:b-1])
@testset "a station called back" begin
    c = case(; kw=Dict("PB_SST_NCRIT" => "9", "PB_SST_NCRIT_FRICTION" => "on")); t = c.w.turb.tr; S(x, side) = P.station_of(t, x, side); X(q) = P._interp1(t.S, t.x, q); J = P.TRANSITION_JUMP
    # a layer that separates 0.02 chord ahead of `sep` once it is laminar beyond `sep`: the flow finds no rest there, its friction shows it `late` readings after the move. From a station ahead of `sep` the reading is `far`
    function search(side, sep, far; late=1, friction=true, start=0.3, exact=true)
        P.restart_transition!(t, S(side > 0 ? start : 0.2, 1), S(side < 0 ? start : 0.2, -1); handed=false); t.friction = friction; t.exact = exact; q, o = side > 0 ? (t.up, t.lo) : (t.lo, t.up); o.r = o.s; age = 100; n = calls = 0; lost = false
        while n < 4000
            n += 10; age += 10; past = X(q.s) > sep; q.r = S(past && age > 10late ? sep - 0.02 : far, side); met = !past && age > 40
            way = met ? 0.0 : P.call_back!(t); calls += way > 0; way > 0 || (way = P.follow_transition!(t, met)); way > 0 ? (age = 0) : met && break
        end
        (; n, calls, x=X(q.s), other=X(o.s), tries=q.tries)
    end
    for side in (1, -1), (sep, far) in ((0.69, 0.712), (0.69, 0.85), (0.45, 0.46), (0.31, 0.8)), late in (0, 1, 3)
        z = search(side, sep, far; late); @test sep - 1.2J <= z.x <= sep && 1 <= z.calls <= 9 && z.n < 1500 && z.other ≈ 0.2 && z.tries <= P.TRANSITION_TRIES
    end
    z = search(-1, 0.69, 0.712; friction=false); @test z.calls == 0 && z.x > 0.7                                    # the pressure alone shows no such separation: as before
    z = search(-1, 0.9, 0.712); @test z.calls == 0 && isapprox(z.x, 0.712; atol=1e-9)                              # a layer that stays attached: straight to the reading
    # two readings are not enough, one that comes back starts the count again; a station that no converged flow sent on is not called back, nor one whose reading lies behind it
    for side in (1, -1); q = side > 0 ? t.up : t.lo
        set(; from=true, exact=true) = (P.restart_transition!(t, S(side > 0 ? 0.7 : 0.2, 1), S(side < 0 ? 0.7 : 0.2, -1); handed=false); t.up.r = t.up.s; t.lo.r = t.lo.s; t.friction = true; t.exact = exact; q = side > 0 ? t.up : t.lo; from && (side > 0 ? (q.a = S(0.6, 1)) : (q.b = S(0.6, -1))); q)
        read(x) = (q.r = S(x, side); P.call_back!(t)); set(); @test read(0.65) == read(0.65) == 0 && read(0.699) == 0 && read(0.65) == read(0.65) == 0 && read(0.64) > 0 && isapprox(X(q.s), 0.65; atol=1e-3) && t.moves == 1
        @test isapprox(X(side > 0 ? q.b : q.a), 0.7; atol=1e-9) && q.calls == 0 && q.tries == 1
        set(; from=false); @test all(read(0.65) == 0 for _ in 1:6); set(; exact=false); @test all(read(0.65) == 0 for _ in 1:6); set(); @test all(read(0.75) == 0 for _ in 1:6)
        set(); side > 0 ? (q.a = S(0.697, 1)) : (q.b = S(0.697, -1)); @test read(0.65) == read(0.65) == 0 && read(0.65) > 0 && isapprox(X(q.s), 0.697; atol=1e-9)      # near the station that sent it on: that one
        set(); q.tries = P.TRANSITION_TRIES + 1; @test all(read(0.65) == 0 for _ in 1:6)
    end
end
