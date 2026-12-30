using Test, Printf
# The transition that the low-speed solver predicts from its own surface pressure (transition.jl; PB_SST_NCRIT). CPU, about five minutes with 3 threads.
#   julia --startup-file=no --threads=8 --project=solvers/pbcav_s1030/src/pbcav tools/tests/pbcav_transition.jl
const SOLVER = get(ENV, "SOLVER", normpath(joinpath(@__DIR__, "..", "..", "solvers", "pbcav_s1030")))
include(joinpath(SOLVER, "src", "pbcav", "PBCav.jl"))
using .PBCav
const P = PBCav
const BASE = Dict("PB_DOMAIN" => "freeair", "PB_STOP" => "run", "PB_FOIL" => joinpath(SOLVER, "tools", "naca0012_tmr_sharp_app1201.dat"), "PB_MESH" => "64,40,1e-3,1.30,40,16",
    "PB_MESH_TE_BASE" => "0", "PB_MARCH" => "steady", "PB_TURBULENCE" => "sst", "PB_SST_TU_INF" => "0.01", "PB_SST_MUT_RATIO" => "10", "PB_RE" => "6e6", "PB_STEADY_TOL" => "1e-6",
    "PB_TURB_STEADY_TOL" => "1e-7", "PB_VORTEX" => "point", "PB_CPL_VISC_NONORTH" => "jacobian", "PB_TURB_OMEGA_BOUND" => "0.2")
function case(; alpha=4.0, kw=Dict{String,String}())
    k, src = P.read_knobs(merge(BASE, Dict("PB_ALPHA" => string(alpha)), kw)); b = P.freeair_blocks(P.cblocks(P.generate_v1(P.mesh_call(k, src)); label="test"))
    fs = P.FreeStream(; alpha); m = P.build_faces(b); bc = P.freeair_bcset(m, fs); cfg = P.freeair_config(k); w = P.pbwork(m, bc, cfg); st = P.allocate_state(m)
    G = P.lifting_circulation(m, bc, cfg, fs; work=w); P.vortex_projection_start!(st, m, bc, cfg, fs, G; work=w)
    (; k, b, fs, m, bc, cfg, w, st, pv=P.PointVortex(; relax=0.5, every=10, G))
end
steady(c; kw...) = P.freeair_steady!(c.st, c.m, c.bc, c.cfg, c.fs; wall_cap=900.0, kw..., vortex=c.pv, steady_tol=1e-6, turb_steady_tol=1e-7, work=c.w)

@testset "the predicted transition" begin
@testset "the knob" begin
    base = Dict("PB_DOMAIN" => "freeair", "PB_RE" => "3e6", "PB_TURBULENCE" => "sst"); on = merge(base, Dict("PB_MARCH" => "steady", "PB_SST_NCRIT" => "5"))
    k, s = P.read_knobs(base); @test k["PB_SST_NCRIT"] == 0 && P.freeair_config(k).sst_ncrit == 0 && !occursin("PB_SST_NCRIT", P.knob_receipt(k, s, base))
    k, s = P.read_knobs(on); @test P.freeair_config(k).sst_ncrit == 5 && occursin("PB_SST_NCRIT=5", P.knob_receipt(k, s, on))
    @test occursin("transition=predicted ncrit=5", P.freeair_config_line(P.freeair_config(k), P.FreeStream(; alpha=0.0), k))
    line(kw) = (q = P.read_knobs(kw)[1]; P.freeair_config_line(P.freeair_config(q), P.FreeStream(; alpha=0.0), q))
    @test P.freeair_config(k).sst_ncrit_friction === :auto && !occursin("FRICTION", P.knob_receipt(k, s, on)) && !occursin("separation=", line(on))
    no = merge(on, Dict("PB_SST_NCRIT_FRICTION" => "off")); k, s = P.read_knobs(no); @test P.freeair_config(k).sst_ncrit_friction === :off && occursin("PB_SST_NCRIT_FRICTION=off", P.knob_receipt(k, s, no)) && occursin("ncrit=5 separation=pressure", line(no))
    @test P.read_knobs(merge(base, Dict("PB_SST_NCRIT_FRICTION" => "off")))[1]["PB_SST_NCRIT_FRICTION"] === :off
    fr = merge(on, Dict("PB_SST_NCRIT_FRICTION" => "on")); k, s = P.read_knobs(fr); @test P.freeair_config(k).sst_ncrit_friction === :on && occursin("PB_SST_NCRIT_FRICTION=on", P.knob_receipt(k, s, fr))
    @test occursin("transition=predicted ncrit=5 separation=friction", P.freeair_config_line(P.freeair_config(k), P.FreeStream(; alpha=0.0), k))
    @test_throws ArgumentError P.read_knobs(merge(base, Dict("PB_SST_NCRIT_FRICTION" => "on")))
    hinge = Dict("PB_MESH_HINGE" => "0.75,0.002,0.002,0.1"); kind(d...) = P.freeair_config(P.read_knobs(merge(on, hinge, d...))[1]).sst_ncrit_friction      # a deflected control: from the start, unless told otherwise
    @test kind() === :on && kind(Dict("PB_SST_NCRIT_FRICTION" => "off")) === :off && kind(Dict("PB_SST_NCRIT_FRICTION" => "auto")) === :on
    @test P.freeair_config(P.read_knobs(merge(base, hinge))[1]).sst_ncrit_friction === :auto                                                                   # turbulent from the nose: nothing to read
    for bad in (Dict("PB_SST_NCRIT_FRICTION" => "yes"), Dict("PB_MARCH" => "time"), Dict("PB_TURBULENCE" => "laminar"), Dict("PB_SST_NCRIT" => "-1"), Dict("PB_SST_NCRIT" => "x"), Dict("PB_SST_LAMINAR" => "0.1,0.1")); @test_throws ArgumentError P.read_knobs(merge(on, bad)); end
end

@testset "the laminar layer on known flows" begin
    # each flow starts at a stagnation point, as a section's does: the speed rises linearly over the first 0.001 to 0.002
    s = collect(range(0, 1.0; length=4001))[2:end]
    howarth(g, nc=1e9) = P.laminar_end(g, [q < 0.002 ? q/0.002 : 1.002 - q for q in g], 1e6, nc)
    _, how, Nx, x = howarth(s); println("Howarth's flow u = 1 - x separates at ", x); @test how === :separation && isapprox(x, 0.1199; atol=0.006)      # the exact 0.1199
    # u = x^m, m = -0.0904: the similar layer on the verge of separation stays attached a little ahead of it and separates a little behind it
    power(m) = P.laminar_end(s, [q < 0.002 ? q/0.002 : (q/0.002)^m for q in s], 1e6, 1e9)[2]; @test power(-0.06) === :limit && power(-0.12) === :separation
    flat(re, n; m=300) = (g = [1e-5*1e5^(k/m) for k in 0:m]; P.laminar_end(g, min.(1.0, g ./ 1e-3), re, n)); a = flat(1e7, 9)
    @test a[2] === :amplification && a[3] == 9 && flat(1e7, 5)[1] < a[1] && isapprox(flat(2e7, 9)[1], a[1]/2; rtol=0.02) && flat(1e4, 9)[2] === :limit      # Re_x at transition is one number
    @test isapprox(1e7*a[1], 3.96e6; rtol=0.03)      # by hand: the closure's flat-plate layer has H = 2.569, for which N grows by 0.0092 per unit of Re_theta from 345
    println("flat plate: Re_x at N = 9 ", 1e7*a[1], ", at N = 5 ", 1e7*flat(1e7, 5)[1])
    @test isapprox(flat(1e7, 9; m=60)[1], a[1]; rtol=0.03)
    @test P.laminar_end(s, zeros(length(s)), 1e6, 9)[2] === :limit                                # no flow at all
    # separation inside a long face: Howarth's flow on faces of 0.012, the faces shifted along the wall in 60 steps. The point stays where it is, whatever face it is in
    shifted = map(range(0, 1; length=61)) do f
        g = vcat(collect(range(0.0002, 0.004; length=20)), [0.004 + 0.012*(k + f) for k in 0:40]); howarth(g)[4]
    end
    behind = map(range(0, 1; length=61)) do f          # and the turbulent point, one unit of N behind it, no more than it: N and the thickness belong to the finest march
        g = vcat(collect(range(0.0002, 0.004; length=20)), [0.004 + 0.012*(k + f) for k in 0:40]); howarth(g, Nx + 1)[1]
    end
    println("Howarth's flow on faces of 0.012: separates between ", extrema(shifted), ", turbulent between ", extrema(behind))
    @test maximum(abs, diff(behind)) < 1e-4 && all(q -> isapprox(q, howarth(s, Nx + 1)[1]; atol=0.003), behind)
    @test all(q -> isapprox(q, x; atol=0.003), shifted) && maximum(abs, diff(shifted)) < 1e-4
    # behind separation the waves grow on until N = ncrit: the turbulent point leaves the separation point steadily as ncrit passes the N reached there
    @test isapprox(P.LAM_HS, 3.8307; atol=1e-4) && P._lam_cf(P.LAM_HS - 1e-6) > 0 > P._lam_cf(P.LAM_HS + 1e-6)
    near = [howarth(s, Nx + d) for d in -0.5:0.05:1.0]; before = filter(q -> q[2] === :amplification, near); after = filter(q -> q[2] === :separation, near)
    println("N at separation ", Nx, "; the point against ncrit - N: ", [(d, round(howarth(s, Nx + d)[1]; digits=5)) for d in (-0.5, -0.05, 0.05, 0.5, 1.0)])
    @test length(before) + length(after) == length(near) && length(before) >= 8 && length(after) >= 18 && all(q -> q[1] == q[4], before) && all(q -> isapprox(q[4], x; atol=1e-9), after)
    @test issorted(first.(near)) && maximum(diff(first.(near))) < 0.002
    # by hand: the layer leaves the wall at van Ingen's angle, tan = 17.5/Re_theta, theta stays, so H = 3.8307 + 17.5 s/(Re_theta theta), no further than the fastest growth;
    # the envelope of XFOIL written out again, and small even steps
    function grown(n, th, rt)
        way = 0.0; waves = 0.0; ds = th/50
        while waves < n && way < 10
            q = 1/(min(3.8307 + 17.5*(way + ds/2)/(rt*th), 10.96) - 1); lc = 2.492*q^0.43 + 0.7 + 0.7*tanh(14q - 9.24); r = clamp((log10(rt) - lc + 0.08)/0.16, 0, 1)
            waves += ds/th*r^2*(3 - 2r)*(0.028/q - 0.0345*exp(-(3.87q - 2.52)^2))*(3q^3 - 5.5q^2 + 2.7q - 0.05); way += ds
        end
        way
    end
    @test isapprox(howarth(s, Nx + 1)[1] - x, grown(1, 2.94e-4, 259.0); rtol=0.1)                                       # Thwaites' theta at the exact point, the speed 0.88 there
    @test 1.05 < (howarth(s, Nx + 1)[1] - x)/(howarth(s, Nx + 0.5)[1] - x) < 1.95                                        # the waves grow ever faster
    bs = P.behind_separation; @test all(q -> isapprox(bs(0.3, 9 - q[1], 2e-4, q[2], 9.0, 9.0) - 0.3, grown(q[1], 2e-4, q[2]); rtol=3e-3), Iterators.product((0.3, 1, 5, 9), (10.0, 20.0, 60.0, 200.0, 800.0, 3000.0)))
    @test isapprox(bs(0.3, 4.0, 2e-4, 1e9, 9.0, 1.0) - 0.3, 5*2e-4/0.024522; rtol=1e-3) && 10.5 < P.LAM_HM < 11.5        # very thin layers stay as they separated: dN/ds = 0.024522/theta
    @test bs(0.3, 4.0, 4e-4, 800.0, 9.0, 1.0) - 0.3 ≈ 2*(bs(0.3, 4.0, 2e-4, 800.0, 9.0, 1.0) - 0.3) && bs(0.3, 9.5, 2e-4, 800.0, 9.0, 1.0) == 0.3 && bs(0.3, 4.0, 2e-4, 800.0, 9.0, 0.31) == 0.31 && (w = bs(0.3, 4.0, 2e-4, 800.0, 9.0, 1.0) - 1e-6; bs(0.3, 4.0, 2e-4, 800.0, 9.0, w) == w)
    @test bs(0.3, 4.0, 2e-4, 5.0, 9.0, 1.0) == 1.0        # no wave grows below Re_theta = 7, whatever the shape
    # an edge speed that falls to zero separates as one that falls to nearly zero
    stop(u) = P.laminar_end([0.001k for k in 1:300], [k <= 5 ? k/5 : k <= 100 ? 1.0 : k == 101 ? u : 0.9 for k in 1:300], 1e6, 9.0); @test stop(0.0)[2] === :separation && stop(0.0) == stop(1e-6) && isapprox(stop(0.0)[1], stop(1e-3)[1]; atol=1e-4) && 0.1 < stop(0.0)[4] < 0.1001
    # its way behind separation, by hand: Blasius' thickness 0.664 sqrt(0.0975/1e6) = 2.07e-4 grows by (H + 2) times the fall of the speed, 8 %, before the layer separates
    @test isapprox(stop(0.0)[1] - stop(0.0)[4], grown(9, 2.24e-4, 221.0); rtol=0.03)
    # near the critical Re_theta the local speed counts: Howarth's flow at Re 2.7e4, with Thwaites' thickness 0.294/sqrt(Re) and speed 0.88 at separation
    slow(nc) = P.laminar_end(s, [q < 0.002 ? q/0.002 : 1.002 - q for q in s], 2.7e4, nc); n0 = slow(1e9)[3]; th = 0.294/sqrt(2.7e4); println("Re 2.7e4: one unit of N behind separation takes ", slow(n0 + 1)[1] - slow(n0 + 1)[4])
    @test isapprox(slow(n0 + 1)[1] - slow(n0 + 1)[4], grown(1, th, 2.7e4*0.88*th); rtol=0.1)
    # half the speed at twice the Reynolds number is the same flow
    for nc in (5.0, 9.0); a = howarth(s, nc); b = P.laminar_end(s, [q < 0.002 ? q/0.004 : 0.501 - q/2 for q in s], 2e6, nc); @test a[2] === b[2] === :separation && all(isapprox.(a[[1, 3, 4]], b[[1, 3, 4]]; rtol=1e-9)); end
    # the nose of a coarse mesh: the speed rises several times over from one station to the next. An accelerating layer cannot separate, whatever the step
    for (a, r) in Iterators.product((0.0005, 0.001, 0.002, 0.004), (0.0003, 0.001, 0.003))
        g = [a + 0.0045*(1.12^k - 1)/0.12 for k in 0:22]; @test P.laminar_end(g, [q/(q + r) for q in g], 3e6, 1e9)[2] === :limit
    end
end

@testset "a separation that the friction shows" begin
    s = collect(range(0, 1.0; length=4001))[2:end]; flat = min.(s ./ 0.002, 1.0); re = 1e6; full = P.laminar_end(s, flat, re, 9.0); @test full[2] === :limit
    # told to separate, the layer leaves with what it has there: by hand, Blasius' thickness and the envelope written out in "the laminar layer on known flows"
    q = P.laminar_end(s, flat, re, 9.0, 0.5); th = 0.664*sqrt(0.5/re); @test q[2] === :separation && q[4] ≈ 0.5 && 0.5 < q[1] < 0.6
    @test isapprox(q[1], P.behind_separation(0.5, q[3], th, re*th, 9.0, 1.0); atol=3e-4) && isapprox(q[3], P.laminar_end(s[s .<= 0.5], flat[s .<= 0.5], re, 1e9)[3]; rtol=1e-3)
    # a place between two stations counts as such, and moves the end evenly
    ends = [P.laminar_end(s[1:40:end], flat[1:40:end], re, 9.0, x)[1] for x in 0.40:0.001:0.44]; @test maximum(abs, diff(ends, dims=1) .- 0.001) < 3e-4
    # nothing is known, or the equations end the layer before: as without it, to the last bit
    how = [u < 0.002 ? u/0.002 : 1.002 - u for u in s]
    @test P.laminar_end(s, flat, re, 9.0, Inf) === full && P.laminar_end(s, how, re, 9.0, 0.3) === P.laminar_end(s, how, re, 9.0) && P.laminar_end(s, flat, 1e7, 9.0, 0.9)[2] === :amplification
    @test P.laminar_end(s, flat, re, 9.0, 1e-4) === full && P.laminar_end(s, zero(s), re, 9.0, 0.5)[2] === :limit
    # so close behind the nose that no wave can grow on what has left the wall: the attached layer's own end, which comes first, not the last station
    thin = P._laminar_march(vcat(s[s .< 0.0013], 0.0013), vcat(how[s .< 0.0013], 0.65), 2e5, 9.0, 1.0, true); own = P.laminar_end(s, how, 2e5, 9.0); println("left the wall at 0.0013: ", thin[1], ", the attached layer's end ", own[1])
    @test thin[1] > own[1] + 0.1 && P.laminar_end(s, how, 2e5, 9.0, 0.0013) === own
    # where the friction turns: the zero between two places; a single backward place, the front of the stagnation point and what lies behind the station do not count
    g = collect(0.0:0.1:2.0); f = 1.05 .- g; T = P.friction_turns
    @test T(g, f, 3.0) ≈ 1.05 && T(g, f, 1.0) == Inf && T(g, f, 1.15) ≈ 1.05 && T(g, abs.(f), 3.0) == Inf && T(g, -abs.(f), 3.0) == Inf
    b = copy(f); b[5:6] .= -0.1; @test T(g, b, 3.0) ≈ 1.05; b[5:7] .= -0.1; @test 0.3 < T(g, b, 3.0) < 0.4
    b = copy(f); b[4] = -1; @test T(g, b, 3.0) ≈ 1.05; b[1:3] .= -1; b[4] = 0.75; @test T(g, b, 3.0) ≈ 1.05; b[5:7] .= -0.1; @test 0.3 < T(g, b, 3.0) < 0.4
end

@testset "stations on a section" begin
    c = case(; kw=Dict("PB_SST_LAMINAR" => "0.1,0.3")); t = c.w.turb.tr; v = Array(c.w.turb.lam)
    @test t.ncrit == 0 && t.up.rest && t.lo.rest && all(isapprox.(P.transition_stations(t), (0.1, 0.3); atol=1e-9)) && issorted(t.S) && t.x[argmin(t.x)] == 0
    @test all(isapprox.([P._interp1(t.S, t.x, P.station_of(t, x, s)) for x in (0.02, 0.3, 0.77), s in (1, -1)], [0.02, 0.3, 0.77]; atol=1e-9))
    wall = [first(i for (i, k) in zip(t.cells, t.col) if k == q) for q in eachindex(t.faces)]
    @test isapprox(sum((1 .- v[wall]) .* diff(t.S)), t.up.s - t.lo.s; rtol=1e-12) && count(q -> 0 < v[q] < 1, wall) == 2      # the laminar length is exact on any mesh
    @test all(q -> (c.m.yc[q] > 0 ? 0.1 : 0.3) + 0.05 > c.m.xc[q], findall(==(0.0), v))
    # the friction along the wall, on a made flow: a force along the stream on every face, against it from 0.4 to 0.7 chord on the lower side. Only a station behind 0.4 sees it
    m = c.m; L = P.LoadsWork(m); w = Int.(Array(L.walls)); @test w[t.at] == t.faces && all(isapprox.(hypot.(t.tx, t.ty), 1.0; atol=1e-12))
    back = [m.byf[b] < 0 && 0.4 < m.bxf[b] < 0.7 for b in w]; fx = [(k ? -1.0 : 1.0)*m.bSmag[b] for (b, k) in zip(w, back)]; cf = P.wall_friction(t, fx, zero(fx))
    sm = 0.5 .* (t.S[1:end-1] .+ t.S[2:end]); up = sm .> t.S[argmin(t.x)]; xm = 0.5 .* (t.x[1:end-1] .+ t.x[2:end]); on = xm .> 0.1
    @test all(>(0.9), cf[up .& on]) && all(<(-0.9), cf[.!up .& on .& .!(0.39 .< xm .< 0.71)]) && all(>(0.9), cf[.!up .& (0.41 .< xm .< 0.69)]) && count(.!up .& (0.41 .< xm .< 0.69)) >= 3
    cp = [x < 0.02 ? 1 - x/0.02 : 0.0 for x in xm]; cp[argmax(cp)] = 1.0
    q = P.Transition(9.0, t.faces, t.S, t.x, t.cells, t.col, t.at, t.tx, t.ty, P.Station(P.station_of(t, 0.3, 1)), P.Station(P.station_of(t, 0.8, -1)), 0, false, false, true, false, 0)
    P.read_transition!(q, cp, 1e6); a = P.transition_reading(q); P.read_transition!(q, cp, 1e6, cf); b = P.transition_reading(q); println("a made bubble from 0.4: the reading goes from ", a, " to ", b)
    @test a[1] == b[1] && a[2] > 0.8 && 0.38 < b[2] < 0.55 && q.lo.how === :separation
    q.lo.s = P.station_of(t, 0.35, -1); P.read_transition!(q, cp, 1e6, cf); @test P.transition_reading(q) == a
    # the same bubble on the upper side is seen from the upper side's station, and from that alone
    top = [m.byf[b] > 0 && 0.4 < m.bxf[b] < 0.7 for b in w]; cg = P.wall_friction(t, [(k ? -1.0 : 1.0)*m.bSmag[b] for (b, k) in zip(w, top)], zero(fx))
    for (u, l, seen) in ((0.8, 0.3, true), (0.3, 0.8, false)); q.up.s = P.station_of(t, u, 1); q.lo.s = P.station_of(t, l, -1); P.read_transition!(q, cp, 1e6, cg); d = P.transition_reading(q); @test d[2] == a[2] && (seen ? 0.38 < d[1] < 0.55 : d[1] == a[1]); end
    # a force of one size along the wall on every face has the friction 1 everywhere: both components, each face in its place
    fx = zeros(length(w)); fy = zero(fx); for (k, b) in enumerate(t.at); fx[b] = t.tx[k]*(t.S[k+1] - t.S[k]); fy[b] = t.ty[k]*(t.S[k+1] - t.S[k]); end
    @test all(isapprox.(P.wall_friction(t, fx, fy), 1.0; atol=1e-12)) && maximum(abs, P.wall_friction(t, fx, zero(fy)) .- 1) > 0.5 && !all(isapprox.(t.tx, 1.0; atol=1e-3))
    # on a mesh that lists its wall faces in another order, or runs round the section the other way, every face keeps its own friction
    n = length(w); mix = sortperm(mod.(37 .* (1:n), 101)); wd = P._host(c.w.turb.wdist); fx = [(k ? -1.0 : 1.0)*m.bSmag[b]*(1 + m.bxf[b]) for (b, k) in zip(w, back)]; cf = P.wall_friction(t, fx, zero(fx)); @test !issorted(mix)
    for (turn, o) in ((1, mix), (-1, 1:n), (-1, mix)); m2 = P.PBMesh((k === :foil ? m.foil[o] : k === :yn ? turn .* m.yn : getfield(m, k) for k in fieldnames(P.PBMesh))...); t2 = P.transition_work(m2, c.cfg, wd)
        @test w[o][t2.at] == t2.faces && P.wall_friction(t2, fx[o], zero(fx)) ≈ (turn > 0 ? cf : -reverse(cf)); end
end

@testset "stations left far from their readings" begin
    c = case(; kw=Dict("PB_SST_NCRIT" => "9")); t = c.w.turb.tr; at(x) = P.station_of(t, x, -1); up(x) = P.station_of(t, x, 1); @test !t.friction && t.auto
    # a bubble's far end holds the station: no move is left, the march no longer gets on (stuck), the reading asks for 0.55
    function left!(on, auto=false); t.friction = on; t.auto = auto; t.exact = false; t.moves = P.TRANSITION_MOVES; t.up = P.Station(up(0.06)); t.lo = P.Station(at(0.742)); t.lo.r = at(0.55); t.lo.rest = true; t; end
    go(stuck; met=false) = P.follow_transition!(t, met, stuck)
    left!(false); @test all(go(true) == 0 for _ in 1:50) && t.lo.s == at(0.742) && !t.friction && !P.settled(t) && endswith(P.transition_line(t), " settled=no")
    for on in (false, true), auto in (false, true); left!(on, auto); @test all(go(false) == 0 for _ in 1:300) && t.friction == on && t.lo.s == at(0.742) && t.moves == P.TRANSITION_MOVES; end     # while the march gets on nothing happens
    left!(true); @test isapprox(go(true), abs(at(0.742) - at(0.55))/2; rtol=1e-9) && t.moves == P.TRANSITION_MOVES + 1 && t.up.s == t.up.r && all(go(false) == 0 for _ in 1:20)      # half the way, once
    for _ in 1:12; go(true); end; @test P.settled(t) && (n = t.moves; all(go(true) == 0 for _ in 1:50) && t.moves == n)                                        # near its reading it stays
    @test occursin("separation=friction", P.transition_line(t)) && !occursin("settled", P.transition_line(t)) && P.transition_record(t)["settled"] && P.transition_record(t)["separation"] == "pressure and friction"
    left!(true); t.exact = true; @test go(true) > 0                                                                                                     # also in a flow that was at rest once
    # auto: the friction is taken up, the stations begin anew from where they stand, with a short move first
    for ex in (false, true); left!(false, true); t.exact = ex; @test go(true) == 0 && t.friction && t.moves == 0 && !t.exact && !t.lo.rest && t.lo.s == at(0.742) && t.up.s == up(0.06); end
    t.lo.r = at(0.55); t.up.r = up(0.3); @test isapprox(go(false), P.TRANSITION_FIRST; rtol=1e-9) && isapprox(abs(t.lo.s - at(0.742)), 0.02; rtol=1e-9) && isapprox(abs(t.up.s - up(0.06)), 0.02; rtol=1e-9)
    # either side alone is enough; near its readings (0.009 chord) or with a move left a run never takes it up
    left!(false, true); t.lo.r = t.lo.s; t.up.r = up(0.3); go(true); @test t.friction
    left!(false, true); t.lo.r = at(0.733); go(true); @test !t.friction && t.lo.s == at(0.742)
    left!(false, true); t.moves = P.TRANSITION_MOVES - 1; t.lo.rest = false; go(true); @test !t.friction
    # once the flow was at rest only converged readings move a station: a march that is stuck then has none to come, whatever moves are left
    left!(false, true); t.moves = 3; t.exact = true; @test go(false) == 0 && !t.friction; go(true); @test t.friction
    # what converged readings have bracketed no longer holds once a station has been sent on: it is not accepted 0.06 chord off for a bracket turned inside out
    left!(true); t.exact = true; t.lo.a, t.lo.b = at(0.80), at(0.70); t.lo.ga = 0.01; t.lo.gb = -0.01; go(true); t.lo.r = at(0.56); @test t.lo.a == -Inf && t.lo.b == Inf && go(false; met=true) > 0.01
    # a new start of the same run keeps it, the finer mesh takes it over with the stations; a run without it hands nothing on
    left!(false, true); go(true); P.restart_transition!(t, t.up.s, t.lo.s); @test t.friction
    b = case(; kw=Dict("PB_SST_NCRIT" => "9", "PB_MESH" => "96,40,1e-3,1.30,60,16")).w.turb.tr; P.hand_on!(b, t); @test b.friction && b.handed && all(isapprox.(P.transition_stations(b), P.transition_stations(t); atol=1e-9))
    t.friction = false; P.hand_on!(b, t); @test !b.friction
    # but not a friction that auto took up and that left a station far off all the same; asked for from the start it stays
    for (auto, r, on) in ((true, 0.55, false), (true, 0.735, true), (false, 0.55, true)); left!(true, auto); t.lo.r = at(r); P.hand_on!(b, t); @test b.friction == on; end
    for (k, on, auto) in (("on", true, false), ("off", false, false), ("auto", false, true)); q = case(; kw=Dict("PB_SST_NCRIT" => "9", "PB_SST_NCRIT_FRICTION" => k)).w.turb.tr; @test q.friction == on && q.auto == auto; end
    @test all(P._sst_admits(:sst_ncrit_friction)(P.with_config(c.cfg; sst_ncrit_friction=v)) == (v !== :sometimes) for v in (:auto, :on, :off, :sometimes)) && !(:sst_ncrit_friction in P.SST_DENSITY_NEUTRAL_FIELDS)
end

@testset "moving the stations" begin
    c = case(; kw=Dict("PB_SST_NCRIT" => "9")); t = c.w.turb.tr; at(x) = P.station_of(t, x, 1); up() = P.transition_stations(t)[1]; J = P.TRANSITION_JUMP
    @test up() == 0 && !t.up.rest && t.moves == 0
    # as the march does: a reading every 10 steps, which the flow answers `late` readings after a move; at the tolerances (its own reading) after 40 steps without one
    function march(f; late=0, form=0, start=nothing)
        start === nothing ? P.restart_transition!(t, at(0.0), P.station_of(t, 0.5, -1); handed=false) : P.restart_transition!(t, at(start), P.station_of(t, 0.5, -1); handed=true)
        t.lo.r = t.lo.s; used = Float64[]; age = 0; n = 0
        while n < 3000
            n += 10; age += 10; met = n > form && age > 40; push!(used, up()); t.up.r = at(f(n, met ? up() : used[max(1, end-late)]))
            way = P.follow_transition!(t, met); way > 0 ? (age = 0) : met && return n
        end
        n
    end
    n = march((n, x) -> 0.3); @test isapprox(up(), 0.3; atol=1e-9) && t.moves == 1 && n <= 60
    for late in (0, 1, 2)
        n = march((n, x) -> n <= 80 ? (isodd(n ÷ 10) ? 0.35 : 0.40) : 0.6; late, form=80); @test isapprox(up(), 0.6; atol=P.TRANSITION_NEAR) && n < 350      # swings while the flow forms, then stays
        for q in (0.05, 0.2, 0.4, 0.6), (hi, lo) in ((0.9, 0.02), (q + 0.05, 0.02), (0.9, q - 0.03))                                              # a reading that jumps at q
            n = march((n, x) -> x < q ? hi : lo; late); @test abs(up() - q) < 1.2*J && n < 1500 && t.moves < P.TRANSITION_MOVES + P.TRANSITION_TRIES
        end
        for k in (0.8, -0.5, -3.0, -6.0); march((n, x) -> clamp(0.4 + k*(x - 0.4), 0.001, 0.9); late); @test abs(1 - k)*abs(up() - 0.4) <= 1.05*P.TRANSITION_NEAR || abs(up() - 0.4) < J; end
    end
    # both sides at once, each reading following both stations: limits taken before the other side moved must not end the search
    for (k1, k2, c1, c2) in ((-2.5, -1.5, 0.3, -0.3), (-3.0, -3.0, 0.3, 0.3), (-1.0, -2.0, -0.3, 0.2))
        P.restart_transition!(t, at(0.0), P.station_of(t, 0.0, -1); handed=false); age = 0; n = 0; f(x) = clamp(x, 0.001, 0.9); gu = gl = 1.0
        while n < 3000
            n += 10; age += 10; u, l = P.transition_stations(t); gu = f(0.4 + k1*(u - 0.4) + c1*(l - 0.5)); gl = f(0.5 + k2*(l - 0.5) + c2*(u - 0.4))
            t.up.r = at(gu); t.lo.r = P.station_of(t, gl, -1); met = age > 40; P.follow_transition!(t, met) > 0 ? (age = 0) : met && break
        end
        u, l = P.transition_stations(t); @test n < 3000 && abs(gu - u) < (1 - k1)*J && abs(gl - l) < (1 - k2)*J
    end
    # a jump on the upper side while the lower one follows it a little: the search must end at the jump, not when its tries run out
    for q in 0.2:0.05:0.6, d in (0.12, 0.16), (c1, c2) in ((0.01, 0.01), (-0.01, -0.01), (-0.1, -0.1), (-0.3, -0.3), (0.3, 0.3)), start in (0.0, 0.5)
        P.restart_transition!(t, at(start), P.station_of(t, 0.0, -1); handed=false); age = 0; n = 0; jump(l) = q + c1*(l - 0.4)
        while n < 3000
            n += 10; age += 10; u, l = P.transition_stations(t); t.up.r = at(clamp(jump(l) + (u < jump(l) ? d : -d), 0.001, 0.9)); t.lo.r = P.station_of(t, 0.4 + c2*(u - q), -1)
            met = age > 40; P.follow_transition!(t, met) > 0 ? (age = 0) : met && break
        end
        u, l = P.transition_stations(t); @test n < 3000 && abs(u - jump(l)) < 1.2*J && abs(l - 0.4 - c2*(u - q)) < J && t.up.tries <= P.TRANSITION_TRIES
    end
    # the NACA 2412 with its control 10 degrees down (30 Dec 2026): the lower reading jumps between 0.6949 and 0.6986 while the upper station moves by 0.0057. Shorter than a jump that is
    # accepted, so another round has nothing to find; with a reading farther off than that the two limits no longer hold and the search goes on
    for (r, ends) in ((0.6985, true), (0.708, false))
        P.restart_transition!(t, at(0.1085), P.station_of(t, 0.6986, -1); handed=true); t.up.r = at(0.1028); t.lo.r = P.station_of(t, 0.6949, -1); @test P.follow_transition!(t, true) > 0 && isapprox(P.transition_stations(t)[2], 0.6949; atol=1e-9)
        t.up.r = at(0.1041); t.lo.r = P.station_of(t, r, -1); @test (P.follow_transition!(t, true) == 0) == ends && isapprox(P.transition_stations(t)[1], 0.1028; atol=1e-9)
    end
    # limits that have crossed by more than a jump say nothing about one: the search goes on, however near the reading is (`b` below `a` by `cross`, the other side has moved in between)
    for (cross, gap, ends) in ((0.06, 0.0047, false), (0.004, 0.0047, true), (0.004, 0.006, false), (-0.004, 0.0047, true)), side in (1, -1)
        q = P.Station(0.5); q.longest = 1.0; q.tries = 1; q.r = q.s + side*gap; side > 0 ? (q.b = q.s - cross; q.gb = -0.01; q.ob = 1.0) : (q.a = q.s + cross; q.ga = 0.01; q.oa = 1.0)
        @test (P.settle_station!(q, 1.02, 0.0, 2.0) == 0) == ends
    end
    # stations handed on by the coarsened mesh: a poor first reading moves them by no more than 0.1
    P.restart_transition!(t, at(0.6), P.station_of(t, 0.5, -1); handed=true); t.lo.r = t.lo.s; t.up.r = at(0.004); P.follow_transition!(t, false); @test isapprox(up(), 0.5; atol=0.002)
end

@testset "the bound on k" begin
    # on in the steady mode and with a laminar part, at the value of omega's; off for the time march; PB_TURB_OMEGA_BOUND = 0 switches both off
    kb(p...) = P.freeair_config(P.read_knobs(merge(Dict("PB_DOMAIN" => "freeair", "PB_RE" => "3e6", "PB_TURBULENCE" => "sst"), Dict(p...)))[1]).turb_k_bound
    @test kb() == 0 && kb("PB_MARCH" => "steady") == 0.2 && kb("PB_SST_LAMINAR" => "0.1,0.2") == 0.2 && kb("PB_MARCH" => "steady", "PB_TURB_OMEGA_BOUND" => "0") == 0
    @test kb("PB_MARCH" => "steady", "PB_TURB_OMEGA_BOUND" => "0.1") == 0.1 && P.PBConfig(; mu=1e-3, dt=1e-3, nonorth=1.0).turb_k_bound == 0
    @test_throws ArgumentError P.check_turbulence_config(P.with_config(P.PBConfig(; mu=1e-3, dt=1e-3, nonorth=1.0, turbulence=:sst); turb_k_bound=1.0))
    # k falling by up to ten orders from cell to cell: the net negative skewness correction takes at most 0.2 of what feeds the cell, and nothing else changes
    c = case(; kw=Dict("PB_SST_LAMINAR" => "0.3,0.4")); m = c.m; T = c.w.turb; rk = P.lev(c.st.rk, 1); c.st.dt = 1e-3
    for i in 1:m.nc; rk[i] = c.cfg.rho_l*T.kin*10.0^(-10*mod(0.618034*i, 1.0)); end
    function shares(cfg; time_term=false)                                                    # per cell: the correction, its budget, the part the system took when it is negative; the rest
        @assert P.turb_update!(c.w, m, c.st, c.bc, cfg); P.assemble_komega!(c.w, m, c.st, c.bc, cfg; time_term)
        C = zeros(m.nc); Q = cfg.rho_l .* T.Pk .* m.vol
        for i in 1:m.nc, q in 1:4
            f = m.cface[q, i]
            f > m.nf ? (Q[i] += T.kbr[f-m.nf]) : f > 0 ? (C[i] += T.kfc[f]; Q[i] -= T.ksys.upper[f]*T.k[m.nei[f]]) : (C[i] -= T.kfc[-f]; Q[i] -= T.ksys.lower[-f]*T.k[m.own[-f]])
        end
        (; C, Q, S=-T.kshr .* T.k, cut=copy(T.kcut), kbq=copy(T.kbq), dg=copy(T.ksys.diag), sh=copy(T.kshr), rest=map(copy, (T.ksys.rhs, T.ksys.upper, T.ksys.lower, T.wsys.diag, T.wsys.rhs, T.wsys.upper, T.wsys.lower, T.wcut)))
    end
    x = shares(c.cfg); C = x.C; Q = x.Q; neg = findall(<(0), C); over = count(C .< -0.2 .* Q); println("the bound on k: ", over, " of ", m.nc, " cells beyond it")
    @test over > 50 && count(C .< -Q) > 10 && all(>=(0), Q) && all(isapprox.(x.S[neg], max.(C[neg], -0.2 .* Q[neg]); rtol=1e-9)) && all(iszero, x.S[C .> 0])
    @test all(isapprox.(x.kbq, Q; rtol=1e-12)) && all(isapprox.(x.cut, max.(0, -0.2 .* Q .- C); atol=1e-12*maximum(abs, C)))
    v = shares(c.cfg; time_term=true); @test v.dg != x.dg && v.cut == x.cut && v.kbq == x.kbq && v.sh == x.sh                      # the budget is the steady one in a step as well
    x = shares(c.cfg); t = P.k_bound_tail(c.w, m, c.cfg); @test occursin(" k_bound=0.2 k_bound_final_cells=$over ", t)
    off = P.with_config(c.cfg; turb_k_bound=0.0); y = shares(off)
    @test all(isapprox.(y.S[neg], C[neg]; rtol=1e-9)) && all(iszero, y.cut) && all(iszero, y.kbq) && P.k_bound_tail(c.w, m, off) == ""
    @test all(isfinite, x.dg) && all(isfinite, x.rest[1]) && y.C == C && y.rest == x.rest && all(abs.((y.dg .- y.sh) .- (x.dg .- x.sh)) .<= 1e-14 .* (x.dg .+ y.dg))
    lam = T.lam; T.lam = nothing; z = shares(c.cfg); T.lam = lam; @test count(>(0), z.cut) > 50 && all(z.S .>= -0.2*(1 + 1e-9) .* z.Q)      # turbulent everywhere as well
end
@testset "a run that the bound on k lets end" begin
    # a thick rear edge and given stations on a small mesh: the full correction leaves one skewed cell beside the laminar part without a positive k, and the k residual above
    # its rule for ever, at converged loads; with the bound the run ends, at the same loads
    f = joinpath(mktempdir(), "thick.dat"); g = [parse.(Float64, split(l)) for l in readlines(BASE["PB_FOIL"])[2:end] if length(split(l)) == 2][1:3:end]; n = length(g)
    open(io -> (println(io, "thick"); foreach(i -> println(io, g[i][1], " ", g[i][2] + (2i <= n ? 1 : -1)*0.005*g[i][1]), 1:n)), f, "w")
    kw = Dict("PB_FOIL" => f, "PB_MESH" => "64,48,3e-4,1.25,30,20", "PB_MESH_LE_DS" => "0", "PB_MESH_TE_BASE" => "8", "PB_MESH_TE_DS" => "6.4e-4", "PB_MESH_TE_TOPOLOGY" => "strip", "PB_MESH_REMAP" => "common",
              "PB_MESH_REMAP_STRIP" => "graded", "PB_RE" => "1e6", "PB_CPL_AU" => "0.95", "PB_CPL_RESTART" => "60", "PB_SST_LAMINAR" => "0.08,0.55")
    go(b, c=case(; kw); n=200) = (d = merge(c, (; cfg=P.with_config(c.cfg; turb_k_bound=b))); r = steady(d; max_steps=n); P.omega_bound_census!(d.w, d.m, d.st, d.bc, d.cfg);
             println("bound on k ", b, ": ", r.outcome, " after ", length(r.hist), " steps, k residual ", r.hist[end].steady_k, ", CL ", r.loads.CL, ", CD ", r.loads.CD, P.k_bound_tail(d.w, d.m, d.cfg)); r)
    a = go(0.2); c0 = case(; kw); b = go(0.0, c0); h = b.hist[end]
    @test a.outcome === :STEADY && a.hist[end].steady_k <= 1e-7
    @test b.outcome === :REACHED && h.steady < 1e-7 && h.steady_w < 1e-7 && h.steady_k > 2e-7
    @test isapprox(a.loads.CL, b.loads.CL; rtol=1e-6) && isapprox(a.loads.CD, b.loads.CD; rtol=1e-6)
    # a steady run from that flow, whose cell is at the floor, ends as well: the start raises k there, and only there
    k0 = copy(P.lev(c0.st.rk, 2)); @test P.free_floor_cells!(c0.st, c0.m, c0.bc, c0.w, P.with_config(c0.cfg; turb_k_bound=0.0)) == 0 && P.lev(c0.st.rk, 2) == k0
    n = P.free_floor_cells!(c0.st, c0.m, c0.bc, c0.w, c0.cfg); q = findall(P.lev(c0.st.rk, 2) .!= k0); println("k raised in ", n, " cells"); @test n == length(q) >= 1 && all(<(1e-9*c0.w.turb.kin), k0[q])
    for L in 1:P.NTIME; copyto!(P.lev(c0.st.rk, L), k0); end
    e = go(0.2, c0; n=120); @test e.outcome === :STEADY && isapprox(e.loads.CD, a.loads.CD; rtol=1e-6)
end

@testset "a run that reads the friction" begin
    # a long laminar bubble, its station given behind it: what the march reads there with the option is the reading of the solver's own friction, not that of the pressure alone
    kw = Dict("PB_RE" => "2e5", "PB_SST_LAMINAR" => "0.8,0.8"); a = case(; alpha=0.0, kw); @test steady(a).outcome === :STEADY; x = P._steady_snapshot(a.st, 0.0)[1]
    function read(on; n=1, moves=0, hold=200, friction=on == "on"); d = case(; alpha=0.0, kw=Dict("PB_RE" => "2e5", "PB_SST_NCRIT" => "9", "PB_SST_NCRIT_FRICTION" => on)); P._steady_restore!(d.st, x); t = d.w.turb.tr
        P.restart_transition!(t, P.station_of(t, 0.8, 1), P.station_of(t, 0.8, -1); handed=true); t.friction = friction
        r = steady(d; max_steps=n, opt=P.SteadyOptions(; tr_hold=hold), on_step=(_...) -> moves > 0 && !t.friction && (t.moves = moves)); (; t, r, m=d.m, fs=d.fs, now=P.transition_reading(t)); end
    off = read("off"); on = read("on"); t = on.t; w = P.surface_distribution(on.r.lw, on.m, on.fs); q = P.qinf(on.fs)
    cf = P.wall_friction(t, Array(on.r.lw.fvx), Array(on.r.lw.fvy)) ./ q; way = sign(sum(t.tx .* (t.x[2:end] .> 0.5) .* cf)); own = w.Cf[t.at]
    @test t.friction && !off.t.friction && w.face[t.at] == t.faces && all(isapprox.(abs.(cf), abs.(own); atol=1e-12)) && (all(isapprox.(cf, own; atol=1e-12)) || all(isapprox.(cf, -own; atol=1e-12)))
    z = deepcopy(t); P.read_transition!(z, w.Cp[t.at], 2e5); plain = P.transition_reading(z); P.read_transition!(z, w.Cp[t.at], 2e5, cf); println("station 0.8: the pressure reads ", plain, ", with the friction ", P.transition_reading(z), ", the march ", on.now, " (option off ", off.now, ")")
    @test all(isapprox.(P.transition_reading(z), on.now; atol=1e-9)) && all(isapprox.(plain, off.now; atol=2e-3)) && all(on.now .< off.now .- 0.02)
    # handed on from the coarsened mesh it stays through the start of the march
    up = read("auto"; friction=true); @test up.t.friction && all(isapprox.(up.now, on.now; atol=1e-9)) && !read("auto").t.friction
end

# a march with the predicted transition, watched and touched step by step
state(c) = reduce(vcat, vec(Array(x)) for x in P._steady_snapshot(c.st, 0.0)[1])
# `used`: from the first step on the moves are used up, until the friction is taken up at step `at`
# `hit(k, state, t, at)`: what is done to the run after its step k; `trial`: the steps that a coarse start's trial has; `rest`: those for closing at an earlier rest, `wait`: those without progress after which it goes back there; `look(k, record, case)`: the same with the step's record
function march(alpha, mode; hold=200, used=false, n=400, tol=0.0, trial=800, rest=50, wait=400, hit=nothing, look=nothing, blowup=100.0, window=50, sephold=100, more=Dict{String,String}(), kw...); c = case(; alpha, kw=merge(more, Dict("PB_RE" => "5e5", "PB_SST_NCRIT" => "9", "PB_SST_NCRIT_FRICTION" => mode))); t = c.w.turb.tr; k = at = 0
    r = steady(c; max_steps=n, kw..., opt=P.SteadyOptions(; tr_hold=hold, load_tol=tol, tr_trial=trial, tr_rest=rest, tr_wait=wait, sep_hold=sephold, blowup, load_window=window), on_step=(st, r, _...) -> (k += 1; at == 0 && t.friction && (at = k); used && !t.friction && (t.moves = P.TRANSITION_MOVES); hit === nothing || hit(k, st, t, at); look === nothing || look(k, r, c)))
    println("auto, ", alpha, " deg, ", mode, ": ", r.outcome, " ", length(r.hist), " taken up ", at, " ", P.transition_line(t)); (; r, t, at, c, x=state(c)); end
@testset "auto, from start to rest" begin
    # a run that settles on the pressure is the same with auto to the last bit; at 2 deg the friction would have changed it
    a = march(2.0, "off"); b = march(2.0, "auto"); @test a.r.outcome === b.r.outcome === :STEADY && !b.t.friction && a.x == b.x && [q.steady for q in a.r.hist] == [q.steady for q in b.r.hist]
    z = deepcopy(b.t); P.read_transition!(z, P.surface_distribution(b.r.lw, b.c.m, b.c.fs).Cp[z.at], 5e5); @test all(isapprox.(P.transition_reading(z), P.transition_reading(b.t); atol=1e-9))      # to the end of the pressure alone
    # the friction taken up on the way: the run comes to rest with its stations at their readings
    d = march(4.0, "auto"; hold=1, used=true); @test d.r.outcome === :STEADY && d.t.friction && 5 < d.at < 60 && P.settled(d.t) && maximum(abs.(P.transition_stations(d.t) .- P.transition_reading(d.t))) < 4e-3
    # steps without progress count from the last halving of the residual: 20 of them are not yet reached at step 20; 0: never
    e = march(0.0, "auto"; hold=20, used=true, n=45); @test 21 < e.at < 45; @test march(0.0, "auto"; hold=0, used=true, n=45).at == 0
    # and they count anew from a move (let at step 20) and from a return to the start (a broken flow at step 15, the return at 21): else the friction comes at step 31 as above, or at the reading of step 41
    hit = (k, st, t, at) -> k == 20 && (t.moves = P.TRANSITION_MOVES - 1; t.up.rest = t.lo.rest = false); e = march(0.0, "auto"; hold=20, used=true, n=60, hit); @test e.at == 0 || e.at > 40
    e = march(0.0, "auto"; hold=20, used=true, n=45, hit=(k, st, t, at) -> k == 15 && (P.lev(st.ux, 2) .*= 10.0)); @test e.r.steady.restarts == 1 && e.at == 0
    @test march(0.0, "auto"; hold=60, used=true, n=110).at == 0                                              # more than 60 steps without a halving in all, never 40 in a row
end

@testset "a coarse start that tries the friction" begin
    # a coarse start's end (settled loads) with a station left far off: the friction is tried from there, and kept where the march ends again with its stations near; the pressure alone ends there
    g = march(0.0, "auto"; used=true, tol=1e-2); h = march(0.0, "off"; used=true, tol=1e-2); n0 = length(h.r.hist)
    @test h.r.outcome === :SETTLED && !P.settled(h.t) && g.r.outcome in (:SETTLED, :STEADY) && g.t.friction && P.settled(g.t) && g.at == n0 + 1 && length(g.r.hist) > n0 + 20
    # a trial that comes to no such end is as if it had not been: flow, circulation, loads, laminar part and stations are those of the pressure alone
    now(t) = (t.up.s, t.lo.s, t.up.r, t.lo.r, t.moves, t.exact); same(a, b) = a.x == b.x && a.c.pv.G == b.c.pv.G && a.r.loads == b.r.loads && a.r.outcome === b.r.outcome && !a.t.friction && Array(a.c.w.turb.lam) == Array(b.c.w.turb.lam) && now(a.t) == now(b.t)
    s = march(0.0, "auto"; used=true, tol=1e-2, trial=20); @test same(s, h) && s.at == n0 + 1 && length(s.r.hist) == n0 + 20 && startswith(s.r.steady.trial, "out of steps")        # out of its own steps
    s = march(0.0, "auto"; used=true, tol=1e-2, n=n0 + 24); @test same(s, h) && s.at == n0 + 1 && length(s.r.hist) == n0 + 24 && startswith(s.r.steady.trial, "out of steps")      # out of the march's, in the middle of its acceleration
    s = march(0.0, "auto"; used=true, tol=1e-2, blowup=1.0, hit=(k, st, t, at) -> at > 0 && k == at + 3 && (P.lev(st.ux, 2) .*= 1.5)); @test same(s, h) && s.at == n0 + 1 && length(s.r.hist) == n0 + 5 && s.r.steady.restarts == 0 && startswith(s.r.steady.trial, "diverged")      # diverged
    s = march(0.0, "auto"; used=true, tol=1e-2, hit=(k, st, t, at) -> at > 0 && k == at + 5 && (P.lev(st.ux, 2) .*= 30.0)); @test same(s, h) && s.at == n0 + 1 && length(s.r.hist) < n0 + 20 && s.r.refusal == "" && s.r.reason === :none && startswith(s.r.steady.trial, "a step refused")      # refused
    # at rest again but with the stations held far off: no better end; loads that only settle so do not end the trial
    held(t) = (t.exact = true; t.moves = P.TRANSITION_MOVES; t.up.tries = t.lo.tries = 99)
    s = march(0.0, "auto"; used=true, tol=1e-2, hit=(k, st, t, at) -> at > 0 && held(t)); @test same(s, h) && s.at == n0 + 1 && length(s.r.hist) < n0 + 20 && startswith(s.r.steady.trial, "at rest with") && g.r.steady.trial == h.r.steady.trial == ""
    q = march(0.0, "off"; used=true, tol=1e-2, window=10); s = march(0.0, "auto"; used=true, tol=1e-2, window=10, hit=(k, st, t, at) -> at > 0 && held(t))      # judged over ten steps the loads settle long before the flow
    @test q.r.outcome === :SETTLED && length(q.r.hist) < n0 - 30 && same(s, q) && s.at == length(q.r.hist) + 1 && length(s.r.hist) > length(q.r.hist) + 20
    s = march(0.0, "auto"; used=true, tol=1e-2, stop_requested=st -> st.nstep >= n0 + 10); @test s.r.outcome === :STOPPED && s.t.friction && length(s.r.hist) == n0 + 10               # a stop is a stop
    s = march(0.0, "auto"; used=true, tol=1e-2, trial=0); @test same(s, h) && s.at == 0
    # the same for an end at the tolerances, where no converged reading is left that would move a station; a run that is no coarse start (load_tol = 0) ends there without a trial
    hit = (k, st, t, at) -> t.friction || held(t); h = march(0.0, "off"; used=true, tol=1e-12, hit); s = march(0.0, "auto"; used=true, tol=1e-12, hit, trial=20)
    @test h.r.outcome === :STEADY && !P.settled(h.t) && same(s, h) && s.at == length(h.r.hist) + 1; s = march(0.0, "auto"; used=true, hit); @test same(s, h) && s.at == 0
end

@testset "out of steps or time on the way to the next rest" begin
    # 3 deg: at rest a first time with a station 0.003 chord from its reading, which then moves on; a march that ends before the next rest goes back to the first one and closes there
    seen = Tuple{Float64,Float64}[]; full = march(3.0, "off"; hit=(k, st, t, at) -> push!(seen, P.transition_stations(t))); @test full.r.outcome === :STEADY
    k = findlast(i -> seen[i] != seen[i+1], 1:length(seen)-1); h = full.r.hist[k]; met(q) = q.steady <= 1e-6 && q.Gamma_defect <= 1e-6 && max(q.steady_k, q.steady_w) <= 1e-7; @test met(h)      # on_step comes before the move of the same step
    back(r) = r.r.outcome === :STEADY && P.transition_stations(r.t) == seen[k] && met(r.r.hist[end]) && isapprox(r.r.loads.CL, h.CL; rtol=1e-5) && isapprox(r.r.loads.CD, h.CD; rtol=1e-5) && P.settled(r.t) && Array(r.c.w.turb.lam) != Array(full.c.w.turb.lam)
    a = march(3.0, "off"; n=k + 5); @test back(a) && k + 5 < length(a.r.hist) <= k + 20 && a.r.steady.closing >= 2
    b = march(3.0, "off"; rest=0); @test b.x == full.x && b.r.outcome === :STEADY                                                                     # enough steps: nothing changes
    c = march(3.0, "off"; n=k + 5, rest=0); @test c.r.outcome === :REACHED && length(c.r.hist) == k + 5 && P.transition_stations(c.t) != seen[k]                     # switched off: as it stands
    d = march(3.0, "off"; n=k - 5); @test d.r.outcome === :REACHED && length(d.r.hist) == k - 5                                                                      # no rest yet: none to go back to
    e = let t0 = 0.0, cap = full.r.wall + 20                                                                                                                       # out of time
        march(3.0, "off"; wall_cap=cap, hit=(i, st, t, at) -> (i == 1 && (t0 = time()); i == k + 5 && sleep(max(0.0, cap - (time() - t0))))); end; @test back(e) && k + 5 < length(e.r.hist) <= k + 20 && e.x == a.x
    s = march(3.0, "off"; n=k + 5, stop_requested=st -> st.nstep >= k + 3); @test s.r.outcome === :STOPPED && length(s.r.hist) == k + 3 && s.t.back == 0             # a stop is a stop
    # a rest far from its reading is none
    far = march(3.0, "off"; n=k + 5, hit=(i, st, t, at) -> i == k && (t.up.s += 0.05)); @test far.r.outcome === :REACHED && far.t.back == 0
    # told in the record and the line: the step gone back to; the moves made until then, and what the stations were read from there
    @test a.t.back == e.t.back == k && P.transition_record(a.t)["returned_to_step"] == k && occursin("returned_to_step=$k", P.transition_line(a.t)) && a.t.moves == full.t.moves - 1
    @test full.t.back == 0 && !haskey(P.transition_record(full.t), "returned_to_step") && !occursin("returned", P.transition_line(full.t))
    f = march(3.0, "off"; n=k + 5, hit=(i, st, t, at) -> i == k + 3 && (t.friction = true)); @test f.x == a.x && !f.t.friction && f.t.back == k
    # out of steps while it closes at the next rest, or on its very step: the steps to close are all it lacks, and it gets them there
    l = findfirst(i -> i > k && met(full.r.hist[i]), eachindex(full.r.hist)); @test l < length(full.r.hist)
    for n in (l, length(full.r.hist) - 1); q = march(3.0, "off"; n); @test q.r.outcome === :STEADY && q.x == full.x && q.t.back == 0 && length(q.r.hist) == length(full.r.hist); end
    # but not where it closes with a station farther from its reading than the kept flow had: back to that one
    q = march(3.0, "off"; n=l + 1, hit=(i, st, t, at) -> i == l && (t.up.s += 0.006; t.up.tries = t.lo.tries = 99)); @test q.t.back == k && q.x == a.x && q.r.outcome === :STEADY
    # nor where a later rest is farther from its reading than the first: the nearest is kept, not the latest
    q = march(3.0, "off"; n=l + 5, hit=(i, st, t, at) -> i == l && (t.up.s += 0.0045)); @test q.t.back == k && q.x == a.x && q.r.outcome === :STEADY
    # the steps to close where it is do not suffice: back to the kept flow after all, once
    q = march(3.0, "off"; n=l, rest=1); @test q.t.back == k && q.r.outcome === :REACHED && length(q.r.hist) == l + 2 && P.transition_stations(q.t) == seen[k]
    # the steps to close do not suffice: the end says what ran out
    q = march(3.0, "off"; n=k + 5, rest=1); @test q.r.outcome === :REACHED && length(q.r.hist) == k + 6 && q.t.back == k
    q = let t0 = 0.0, cap = full.r.wall + 20
        march(3.0, "off"; rest=1, wall_cap=cap, hit=(i, st, t, at) -> (i == 1 && (t0 = time()); i == k + 5 && sleep(max(0.0, cap - (time() - t0))))); end; @test q.r.outcome === :INCOMPLETE && length(q.r.hist) == k + 6 && q.t.back == k
    # no progress on the way to the next rest: back to the first one, within the steps and the time that are left. The flow is shaken from step k + 1 on until it has gone back.
    # How long the shaken flow keeps halving its distance depends on the processor's last digits (236 steps in all on one, 280 on another, the same end): the steps are plenty, and going back before they are used up is what is tested
    jolt(st, i) = foreach(L -> P.lev(st.ux, L) .*= 1 + 1e-3*(-1)^i, 1:P.NTIME)                                                                                # every time level: the march goes on from the last one
    shake = (i, st, t, at) -> i > k && t.back == 0 && jolt(st, i)
    q = march(3.0, "off"; n=k + 400, wait=30, hit=shake); @test back(q) && q.t.back == k && q.t.moves == a.t.moves; @test k + 30 < length(q.r.hist) < k + 400
    q = march(3.0, "off"; n=k + 60, wait=0, rest=1, hit=shake); @test q.r.outcome === :REACHED && length(q.r.hist) == k + 61 && q.t.back == k          # switched off: back only when the steps are used up
    r = march(3.0, "off"; n=k + 34, wait=30, hit=shake); @test back(r) && r.t.back == k && r.x == a.x && k + 34 < length(r.r.hist) < k + 110          # shortly before the limit: it gets the steps to close all the same
    q = march(3.0, "off"; n=k - 5, wait=1); @test q.r.outcome === :REACHED && length(q.r.hist) == k - 5 && q.t.back == 0                               # no rest yet: it goes on
    # shaken on, it needs more steps to close there than it is given: the end of the steps is the end, whatever the limit was
    q = march(3.0, "off"; n=k + 34, wait=30, rest=1, hit=(i, st, t, at) -> i > k && jolt(st, i)); @test q.r.outcome === :REACHED && k + 31 < length(q.r.hist) <= k + 36 && q.t.back == k
    # two rests on the way, the second one nearer: back to the second (a station moved by hand at each makes them, so that the flow has more than the closing steps to do there)
    at2 = Int[]; s2 = Float64[]; two = (i, r, c) -> met(r) && length(at2) < 2 && (c.w.turb.tr.up.s += (0.004, 0.0045)[length(at2)+1]; push!(at2, i); push!(s2, c.w.turb.tr.up.s))
    march(3.0, "off"; look=two, stop_requested=_ -> length(at2) == 2); @test length(at2) == 2; n = at2[2] + 5; first2 = copy(at2); empty!(at2); empty!(s2)
    q = march(3.0, "off"; n, look=two, rest=200); @test at2 == first2 && q.t.back == at2[2] && q.r.outcome === :STEADY && q.t.up.s == s2[2] && P.settled(q.t) && length(q.r.hist) > n
    # at rest on the very last step with a station that was to move on, nearer than the kept flow's: it closes there, and the record says that the stations were not settled
    empty!(at2); empty!(s2); q = march(3.0, "off"; n=first2[2], look=two); @test at2 == first2 && q.r.outcome === :STEADY && q.t.back == first2[2] && q.t.up.s == s2[2] && length(q.r.hist) <= first2[2] + 5
    # a coarse start's trial that runs out goes back to the end it started from, never to a rest before that
    left = (i, r, c) -> (t = c.w.turb.tr; !t.friction && i > k && met(r) && t.up.tries < 99 && (t.up.s += 0.05; t.exact = true; t.moves = P.TRANSITION_MOVES; t.up.tries = t.lo.tries = 99))
    g = march(3.0, "off"; tol=1e-12, look=left); q = march(3.0, "auto"; tol=1e-12, look=left, n=length(g.r.hist) + 5)
    @test g.r.outcome === :STEADY && !P.settled(g.t) && q.at == length(g.r.hist) + 1 && length(q.r.hist) == length(g.r.hist) + 5 && q.r.outcome === :STEADY && q.x == g.x && q.t.back == 0 && !q.t.friction
    # nor while the trial does not get on: it has its own number of steps (the first rest was passed without standing still for so long)
    stood(h) = (b = Inf; s = 0; m = 0; for r in h; z = max(r.steady/1e-6, r.Gamma_defect/1e-6, r.steady_k/1e-7, r.steady_w/1e-7); z < 0.5b ? (b = z; s = 0) : (s += 1); m = max(m, s); end; m); w = stood(@view g.r.hist[k+1:end]) + 5
    q = march(3.0, "auto"; tol=1e-12, look=left, wait=w, n=length(g.r.hist) + w + 80, hit=(i, st, t, at) -> t.friction && jolt(st, i))
    @test q.at == length(g.r.hist) + 1 && length(q.r.hist) == length(g.r.hist) + w + 80 && stood(@view q.r.hist[length(g.r.hist)+1:end]) >= w && q.r.outcome === :STEADY && q.x == g.x && q.t.back == 0 && !q.t.friction && occursin("out of steps", q.r.steady.trial)
    # with the separation correction and its cells held at the rest: held again as they were there
    kept = Ref{Any}(nothing); seen2 = Tuple{Int,Bool,Bool}[]; more = Dict("PB_SST_SEPARATION" => "griffin2026"); rest1 = Ref(0)
    hold = (i, r, c) -> (T = c.w.turb; kept[] === nothing && met(r) && (rest1[] = i; kept[] = (T.hold, Array(T.a1))); kept[] === nothing || push!(seen2, (i, T.hold, Array(T.a1) == kept[][2])); rest1[] > 0 && i == rest1[] + 5 && (T.a1 .= 1.0))
    march(3.0, "off"; more, sephold=1, window=10, look=hold, stop_requested=_ -> rest1[] > 0); @test rest1[] > 0 && kept[][1]; n = rest1[] + 5; rest1[] = 0; kept[] = nothing; empty!(seen2)
    q = march(3.0, "off"; more, sephold=1, window=10, look=hold, n); @test rest1[] == n - 5 && q.t.back == rest1[] && q.r.outcome === :STEADY && q.r.steady.held > 0
    @test any(!v[2] for v in seen2 if rest1[] < v[1] <= n) && all(v[2] && v[3] for v in seen2 if v[1] > n) && count(v -> v[1] > n, seen2) >= 2
end

@testset "a run" begin
    a = case(; kw=Dict("PB_SST_NCRIT" => "5")); ra = steady(a); t = a.w.turb.tr; u, l = P.transition_stations(t); println(P.transition_line(t))
    @test ra.outcome === :STEADY && t.exact && t.up.how in (:amplification, :separation) && u < l && maximum(abs.(P.transition_stations(t) .- P.transition_reading(t))) < 4e-3
    r = P.transition_record(t); @test r["upper"] == u && r["ncrit"] == 5 && r["upper_ends_at"] in ("amplification", "separation")
    # the coarsened mesh hands its stations on, and the run ends at the same ones; given to a run as fixed stations they give the same loads
    b = case(; kw=Dict("PB_SST_NCRIT" => "5")); q = P.steady_coarse_start!(b.st, b.m, b.b, b.bc, b.cfg, b.fs, b.pv; work=b.w, wall_cap=900.0, turb_steady_tol=1e-7, min_cells=0)
    ub, lb = P.transition_stations(b.w.turb.tr); rb = steady(b); println("start on the coarsened mesh: ", q.used, ", its stations ", (ub, lb), "; ", P.transition_line(b.w.turb.tr))
    @test q.used && ub > 0 && rb.outcome === :STEADY && maximum(abs.(P.transition_stations(b.w.turb.tr) .- (u, l))) < 4e-3 && isapprox(rb.loads.CD, ra.loads.CD; rtol=5e-3)
    @test b.w.turb.tr.handed && !t.handed
    # and what its stations were read from
    for on in (true, false); b = case(; kw=Dict("PB_SST_NCRIT" => "5", "PB_SST_NCRIT_FRICTION" => on ? "on" : "off")); b.w.turb.tr.friction = !on
        q = P.steady_coarse_start!(b.st, b.m, b.b, b.bc, b.cfg, b.fs, b.pv; work=b.w, wall_cap=900.0, turb_steady_tol=1e-7, min_cells=0); @test q.used && b.w.turb.tr.friction == on; end
# a march that diverges goes back to the stations of its start as well
for h in (false, true)
    g = case(; kw=Dict("PB_SST_NCRIT" => "5")); q = g.w.turb.tr; h && P.restart_transition!(q, P.station_of(q, 0.3, 1), P.station_of(q, 0.4, -1); handed=true); seen = []
    rg = steady(g; opt=P.SteadyOptions(; blowup=1e-12, max_restarts=2), on_step=(_...) -> (push!(seen, P.transition_stations(q)); q.up.s += 0.01; q.moves += 5))
    @test rg.reason === :diverged && length(seen) == 3 && all(==(seen[1]), seen) && (!h || all(isapprox.(seen[1], (0.3, 0.4); atol=1e-9)))
end
d = case(; kw=Dict("PB_SST_LAMINAR" => @sprintf("%.12f,%.12f", u, l))); rd = steady(d); @test rd.outcome === :STEADY && isapprox(rd.loads.CL, ra.loads.CL; rtol=1e-6) && isapprox(rd.loads.CD, ra.loads.CD; rtol=1e-5)
end
end
