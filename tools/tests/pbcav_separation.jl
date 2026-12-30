using Test
# The separation correction of the SST model (turbulence.jl; PB_SST_SEPARATION). CPU, about two minutes with 8 threads.
#   julia --startup-file=no --threads=8 --project=solvers/pbcav_s1030/src/pbcav tools/tests/pbcav_separation.jl
const SOLVER = get(ENV, "SOLVER", normpath(joinpath(@__DIR__, "..", "..", "solvers", "pbcav_s1030")))
include(joinpath(SOLVER, "src", "pbcav", "PBCav.jl"))
using .PBCav
const P = PBCav
const BASE = Dict("PB_DOMAIN" => "freeair", "PB_STOP" => "run", "PB_FOIL" => joinpath(SOLVER, "tools", "naca0012_tmr_sharp_app1201.dat"), "PB_MESH" => "64,40,1e-3,1.30,40,16",
    "PB_MESH_TE_BASE" => "0", "PB_MARCH" => "steady", "PB_TURBULENCE" => "sst", "PB_SST_TU_INF" => "0.01", "PB_SST_MUT_RATIO" => "10", "PB_RE" => "6e6", "PB_STEADY_TOL" => "1e-6",
    "PB_TURB_STEADY_TOL" => "1e-7", "PB_VORTEX" => "point", "PB_CPL_VISC_NONORTH" => "jacobian", "PB_TURB_OMEGA_BOUND" => "0.2")
function case(; alpha=4.0, drop=0, kw=Dict{String,String}())
    k, src = P.read_knobs(merge(BASE, Dict("PB_ALPHA" => string(alpha)), kw)); b = P.freeair_blocks(P.cblocks(P.generate_v1(P.mesh_call(k, src)); label="test")); for _ in 1:drop; b = P.coarsen_blocks(b)[1]; end
    fs = P.FreeStream(; alpha); m = P.build_faces(b); bc = P.freeair_bcset(m, fs); cfg = P.freeair_config(k); w = P.pbwork(m, bc, cfg); st = P.allocate_state(m)
    G = P.lifting_circulation(m, bc, cfg, fs; work=w); P.vortex_projection_start!(st, m, bc, cfg, fs, G; work=w)
    (; k, b, fs, m, bc, cfg, w, st, pv=P.PointVortex(; relax=0.5, every=10, G))
end
steady(c; kw...) = P.freeair_steady!(c.st, c.m, c.bc, c.cfg, c.fs; kw..., wall_cap=150.0, vortex=c.pv, steady_tol=1e-6, turb_steady_tol=1e-7, work=c.w)
fields(c) = [Array(getfield(c.st, f)) for f in P.STATE_FIELDS]
on(s="griffin2026") = Dict("PB_SST_SEPARATION" => s)

@testset "the separation correction" begin
@testset "the knob" begin
    base = Dict("PB_DOMAIN" => "freeair", "PB_RE" => "3e6", "PB_TURBULENCE" => "sst"); yes = merge(base, on())
    k, s = P.read_knobs(base); @test P.freeair_config(k).sst_separation == (0, 0, 0) && !occursin("PB_SST_SEPARATION", P.knob_receipt(k, s, base)) &&
        !occursin("separation", P.freeair_config_line(P.freeair_config(k), P.FreeStream(; alpha=0.0), k))
    k, s = P.read_knobs(yes); @test P.freeair_config(k).sst_separation == (0.275, -5e-4, 0.0) && occursin("PB_SST_SEPARATION=griffin2026", P.knob_receipt(k, s, yes))
    @test occursin("separation_correction=0.275,-0.0005,0", P.freeair_config_line(P.freeair_config(k), P.FreeStream(; alpha=0.0), k))
    @test P.freeair_config(P.read_knobs(merge(base, on("0.29,-4e-4,0.5")))[1]).sst_separation == (0.29, -4e-4, 0.5)
    for bad in ("", "on", "0.275", "0.275,-5e-4", "0.4,-5e-4,0", "0,-5e-4,0", "0.275,5e-4,0", "0.275,0,0", "0.275,-5e-4,-1", "0.275,-5e-4,NaN", "a,b,c"); @test_throws ArgumentError P.read_knobs(merge(base, on(bad))); end
    @test_throws ArgumentError P.read_knobs(merge(yes, Dict("PB_TURBULENCE" => "laminar")))
    @test_throws ArgumentError P.read_knobs(Dict("PB_DOMAIN" => "tunnel", "PB_SST_SEPARATION" => "griffin2026"))
    # the A-plus mesh does not tell a base from the surface: refused with a base, not without one, nor the strip mesh
    te(n, t, more=on()) = P.read_knobs(merge(base, more, Dict("PB_MESH_TE_BASE" => n, "PB_MESH_TE_DS" => "5e-4", "PB_MESH_TE_TOPOLOGY" => t))); @test_throws "A-plus" te("6", "aplus")
    @test te("6", "strip")[1]["PB_SST_SEPARATION"][1] == te("0", "aplus")[1]["PB_SST_SEPARATION"][1] == 0.275 && te("6", "aplus", Dict{String,String}())[1]["PB_SST_SEPARATION"][1] == 0
end

@testset "the sensor on known flows" begin
    # u = (1 - g x, g y) over a wall at y = 0: divergence-free, u_n = g y, slowing down for g > 0
    nu = 1e-6; G = -5e-4
    function at(x, y, g; turn=0.0, shear=0.0)
        c, s = cos(turn), sin(turn); R = [c -s; s c]; J = R*[-g shear; 0 g]*R'; U = R*[1 - g*x + shear*y, g*y]; n = R*[0.0, 1.0]
        P.sst_separation_sensor(y, nu, U[1], U[2], J[1, 1], J[1, 2], J[2, 1], J[2, 2], n[1], n[2], G)
    end
    l, c = at(0.0, 0.002, 1.0); @test l ≈ -7.57e-3*0.002^2/nu + 0.0128 && c ≈ G*(0.002/nu)^0.75
    @test at(0.0, 0.002, 0.0)[1] == 0.0128                                             # no pressure gradient
    @test at(0.0, 0.002, -1.0)[1] > 0.0128                                             # speeding up
    for turn in (0.3, 1.1, 2.7, -2.0), shear in (0.0, 40.0); a = at(0.1, 0.002, 1.0; shear); b = at(0.1, 0.002, 1.0; turn, shear); @test all(isapprox.(a, b; rtol=1e-9)); end
    @test at(0.0, 0.002, 1.0; shear=40.0)[1] ≈ l                                        # a shear layer alone is no pressure gradient
    @test at(0.0, 0.03, 50.0)[1] == -1 && at(0.0, 0.03, -50.0)[1] == 1                  # the published cut
    # it acts from (g d^2/nu) 7.57e-3 - 0.0128 = 5e-4 Re_d^(3/4) on
    d = 0.002; g = (5e-4*(d/nu)^0.75 + 0.0128)/(7.57e-3*d^2/nu)
    a1(g; low=0.275, width=0.0) = (q = at(0.0, d, g); P.sst_separation_a1(q[1], q[2], low, width))
    @test a1(0.999g) == 0.31 && a1(1.001g) == 0.275
    # and never beyond Re_d = 25,200, however strong the gradient
    far(Re) = (q = at(0.0, Re*nu, 1e6); P.sst_separation_a1(q[1], q[2], 0.275, 0.0)); @test far(25_000.0) == 0.275 && far(25_400.0) == 0.31
    # a width spreads the change in proportion, centred on the criterion
    w(r) = P.sst_separation_a1(-r, -1.0, 0.275, 0.4); @test w(0.79) == 0.31 && w(1.21) == 0.275 && w(1.0) ≈ 0.2925 && w(0.9) ≈ 0.31 - 0.25*0.035
    @test P.sst_separation_a1(-0.1, 0.0, 0.275, 0.0) == 0.275 && P.sst_separation_a1(0.0128, 0.0, 0.275, 0.4) == 0.31      # a point at rest
    @test P.sst_separation_a1(-0.1, 0.0, 0.275, 0.4) == 0.275
    for width in (0.0, 0.4); @test P.sst_separation_a1(NaN, -Inf, 0.275, width) == 0.31; end                      # no wall in the domain
    # without a direction (a cell behind an edge) it never acts, whatever the flow
    for d in (1e-5, 1e-3, 0.02), g in (-1e3, 0.0, 5.0, 1e4), width in (0.0, 0.4, 2.0); q = P.sst_separation_sensor(d, nu, 0.3, -0.1, -g, 40.0, 7.0, g, 0.0, 0.0, G); @test q[1] == 0.0128 && P.sst_separation_a1(q..., 0.275, width) == 0.31; end
end

@testset "the limiter's constant" begin
    q = (3e-3, 80.0, 0.01, 1e-6, 1.0, 1.0, 300.0, -2.0, -1.0, 0.4)
    @test P.sst_terms(q...) === P.sst_terms(q..., 1.0, 0.31)
    a, b = P.sst_terms(q...), P.sst_terms(q..., 1.0, 0.275); @test sqrt(a.S2)*a.F2 > 0.31*80 && b.nut ≈ a.nut*0.275/0.31 && a.Pw < 0.44*a.S2 && b.Pw ≈ a.Pw*0.31/0.275       # where the limiter acts mu_t follows a1; the production of omega is at its cap here, 10 beta* k omega/nu_t
    f = (3e-3, 8000.0, 0.01, 1e-6, 1.0, 1.0, 300.0, -2.0, -1.0, 0.4); @test P.sst_terms(f...).nut ≈ P.sst_terms(f..., 1.0, 0.275).nut ≈ 3e-3/8000       # elsewhere it is k/omega
end

@testset "a held decision makes mu_t continuous" begin
    k, w, d, nu = 3e-3, 80.0, 0.01, 1e-6; F2 = P.sst_terms(k, w, d, nu, 1.0, 0.0, 1.0, 0.0, 0.0, 0.0).F2; nut(r, a1) = P.sst_terms(k, w, d, nu, 1.0, 0.0, r*w/F2, 0.0, 0.0, 0.0, 1.0, a1).nut*w/k
    @test nut(0.3099, 0.275) - nut(0.3101, 0.275) > 0.11 && all(abs(nut(r - 1e-4, a) - nut(r + 1e-4, a)) < 1e-3 for r in 0.2:0.001:0.4, a in (-0.275, 0.31))
    for r in (0.32, 0.5); @test nut(r, -0.275) ≈ nut(r, 0.275) ≈ 0.275/r; end; @test nut(0.25, -0.275) ≈ 1 && nut(0.29, -0.275) ≈ 0.275/0.29
    p = P.sst_terms(k, w, d, nu, 1.0, 0.0, 0.5*w/F2, 0.0, 0.0, 0.0, 1.0, -0.275); @test p === P.sst_terms(k, w, d, nu, 1.0, 0.0, 0.5*w/F2, 0.0, 0.0, 0.0, 1.0, 0.275)      # where it acts, the same terms
end

# equation 15 of the paper: 0.31 decides whether the limiter acts, the lower value counts only where it does
@testset "whether the limiter acts is not changed" begin
    k, w, d, nu = 3e-3, 80.0, 0.01, 1e-6; F2 = P.sst_terms(k, w, d, nu, 1.0, 0.0, 1.0, 0.0, 0.0, 0.0).F2
    at(r, a1) = P.sst_terms(k, w, d, nu, 1.0, 0.0, r*w/F2, 0.0, 0.0, 0.0, 1.0, a1)                                         # a shear layer with S F2/w = r
    for r in (0.1, 0.28, 0.29, 0.30, 0.3099); @test at(r, 0.275) === at(r, 0.31) && at(r, 0.275).nut ≈ k/w; end
    for r in (0.3101, 0.33, 0.6); @test at(r, 0.275).nut ≈ 0.275*k/(r*w) && at(r, 0.31).nut ≈ 0.31*k/(r*w); end
    # the productions use the same mu_t; the strain rate decides, not the vorticity (none in the second flow, which is the first one's strain)
    for r in (0.33, 0.6), g in ((0.0, r*w/F2, 0.0, 0.0), (0.0, r*w/F2/2, r*w/F2/2, 0.0))
        t = P.sst_terms(k, w, d, nu, 1.0, g..., 0.0, 1.0, 0.275); gam = t.F1*5/9 + (1 - t.F1)*0.44
        @test t.nut ≈ 0.275*k/(r*w) && t.P ≈ min(t.nut*t.S2, 0.9*k*w) && t.Pw ≈ gam*t.P/t.nut
    end
end

"The kernels' a1 and mu_t in every cell against the formulas, on the gradients that the update leaves behind."
function against_formulas(c, level)
    T = c.w.turb; m = c.m; a(x) = Array(x); P.turb_update!(c.w, m, c.st, c.bc, c.cfg; level)
    u, v = a(P.lev(c.st.ux, level)), a(P.lev(c.st.uy, level)); k, w = a(P.lev(c.st.rk, level))./c.cfg.rho_l, a(P.lev(c.st.rw, level))./c.cfg.rho_l; mut = a(P.lev(c.st.mut, 1)); W = c.w; A1 = a(T.a1); d = a(T.wdist)
    A = [P.sst_separation_a1(P.sst_separation_sensor(d[i], T.nu, u[i], v[i], W.gux[i], W.guy[i], W.gvx[i], W.gvy[i], T.wnx[i], T.wny[i], c.cfg.sst_separation[2])..., c.cfg.sst_separation[1], c.cfg.sst_separation[3]) for i in 1:m.nc]
    M = [c.cfg.rho_l*P.sst_terms(k[i], w[i], d[i], T.nu, c.cfg.rho_l, W.gux[i], W.guy[i], W.gvx[i], W.gvy[i], T.gkx[i]*T.gwx[i] + T.gky[i]*T.gwy[i], 1.0, A[i]).nut for i in 1:m.nc]
    (; same=A1 == A && all(isapprox.(mut, M; rtol=1e-12)), low=count(<(0.31), A), between=count(x -> 0.275 < x < 0.31, A), A)
end
@testset "every cell, both time levels" begin
    for s in ("griffin2026", "0.275,-5e-4,0.4")
        c = case(; alpha=14.0, drop=1, kw=on(s)); steady(c); u1, u2 = P.lev(c.st.ux, 1), P.lev(c.st.ux, 2); u2 .= 0.6 .* u1; P.lev(c.st.uy, 2) .= -0.8 .* P.lev(c.st.uy, 1)      # another flow in level 2
        for f in (:rk, :rw); P.lev(getfield(c.st, f), 2) .= P.lev(getfield(c.st, f), 1); end
        r1 = against_formulas(c, 1); r2 = against_formulas(c, 2); r3 = against_formulas(c, 1); @test r1.same && r2.same && r3.same
        @test r1.low > 0 && r1.A != r2.A && r1.A == r3.A && (s == "griffin2026") == (r1.between == 0)
    end
end

"The opened NACA 0012 with a base of about 0.01 c on a C+H mesh, clean or with a flap: the mesh and the work space only."
function blunt(; baffle="", kw=on(), alpha=0.0, march=false)
    foil = joinpath(mktempdir(), "blunt.dat"); xs = [0.5*(1 - cospi(i/200)) for i in 0:200]; y(x) = 0.6*(0.2969*sqrt(x) - 0.1260x - 0.3516x^2 + 0.2843x^3 - 0.1036x^4) + 0.005x
    open(io -> (println(io, "opened NACA 0012"); foreach(x -> println(io, x, " ", y(x)), reverse(xs)); foreach(x -> println(io, x, " ", -y(x)), xs[2:end])), foil, "w")
    kw = merge(BASE, kw, Dict("PB_ALPHA" => string(alpha), "PB_FOIL" => foil, "PB_MESH" => "96,64,1.5e-4,1.20,40,32", "PB_MESH_LE_DS" => "0", "PB_MESH_TE_BASE" => "16", "PB_MESH_TE_DS" => "3.2e-4", "PB_MESH_TE_TOPOLOGY" => "strip",
        "PB_MESH_REMAP" => "common", "PB_MESH_REMAP_STRIP" => "graded")); isempty(baffle) || (kw["PB_BAFFLE"] = baffle)
    k, src = P.read_knobs(kw); b, plan = P.apply_baffle(P.freeair_blocks(P.cblocks(P.generate_v1(P.mesh_call(k, src)); label="blunt")), k)
    march && (b = P.coarsen_blocks(P.coarsen_blocks(b)[1])[1]); fs = P.FreeStream(; alpha); m = P.build_faces(b; baffle=plan); bc = P.freeair_bcset(m, fs); cfg = P.freeair_config(k); w = P.pbwork(m, bc, cfg); march || return (; m, bc, w)
    st = P.allocate_state(m); G = P.lifting_circulation(m, bc, cfg, fs; work=w); P.vortex_projection_start!(st, m, bc, cfg, fs, G; work=w); (; k, b, fs, m, bc, cfg, w, st, pv=P.PointVortex(; relax=0.5, every=10, G))
end
@testset "the direction away from the wall, over a wall only" begin
    for (name, c) in (("sharp", case(; kw=on())), ("blunt", blunt()), ("flap", blunt(; baffle="gurney:side=lower,h=0.02")))
        T = c.w.turb; m = c.m; nx, ny = Array(T.wnx), Array(T.wny); d = Array(T.wdist); xc, yc = Array(m.xc), Array(m.yc); z = hypot.(nx, ny); off = z .== 0
        @test all(off .| isapprox.(z, 1; atol=1e-12)) && 0 < count(off) < 0.5m.nc
        wq = findall(P.is_wall_bc, Array(c.bc.kind)); xn, yn = Array(m.xn), Array(m.yn); A = Array(m.bna)[wq]; B = Array(m.bnb)[wq]; base = [t in (P.BT_BASE, P.BT_BAFFLE_FRONT, P.BT_BAFFLE_BACK) for t in Array(m.btag)[wq]]
        near(x, y) = map(A, B) do a, b; ex = xn[b] - xn[a]; ey = yn[b] - yn[a]; t = clamp(((x - xn[a])*ex + (y - yn[a])*ey)/(ex^2 + ey^2), 0, 1); (hypot(x - xn[a] - t*ex, y - yn[a] - t*ey), t); end
        @test all(c -> off[c] || isapprox(minimum(first, near(xc[c] - d[c]*nx[c], yc[c] - d[c]*ny[c])), 0; atol=1e-9*max(1, d[c])), 1:m.nc)      # going back by d ends on the wall
        # by hand: the faces at the nearest point, those of the base and of the flap not counted; over the wall where that point lies within one of them, or within 30 degrees of the normal of one
        over(c) = (q = near(xc[c], yc[c]); r = minimum(first, q); any(i -> !base[i] && q[i][1] <= r + 1e-12 && begin
            ex = xn[B[i]] - xn[A[i]]; ey = yn[B[i]] - yn[A[i]]; t = clamp(q[i][2], 0, 1); s = abs((xc[c] - xn[A[i]] - t*ex)*ex + (yc[c] - yn[A[i]] - t*ey)*ey)/(hypot(ex, ey)*r); s <= 0.5 end, eachindex(q)))
        some = 1:(m.nc > 5000 ? 7 : 1):m.nc; @test all(c -> over(c) == !off[c], some)
        # none of the section's own cells (its nose, its surfaces up to the last face), all of the wake far behind it
        edge = maximum(xn[A[.!base]]); own = [i for i in 1:m.nc if m.cblk[i] == 0 && m.NIW < m.ci[i] <= m.NIW + m.NIF && Array(m.cj)[i] <= 3]; name == "flap" || @test !any(off[own])
        @test all(c -> off[c], [i for i in 1:m.nc if xc[i] > edge + 0.5 && abs(yc[i]) < 0.5]) && (name == "flap" || minimum(xc[off]) > edge - 0.01)
    end
    # a flap's plate stands across the stream, as a base does: next to its middle there is no direction on either side
    c = blunt(; baffle="gurney:side=lower,h=0.02"); m = c.m; f = Array(m.baffle); y = Array(m.byf)[f]; f = f[abs.(y .- (minimum(y) + maximum(y))/2) .< 0.003]; o = Array(m.bown)[f]
    @test length(f) > 6 && Set(sign.(Array(m.bSx)[f])) == Set([-1.0, 1.0]) && all(iszero, Array(c.w.turb.wnx)[o]) && all(iszero, Array(c.w.turb.wny)[o])
    n = case(); @test n.w.turb.a1 === nothing && n.w.turb.wnx === nothing
end
@testset "the direction by hand: two walls that meet" begin
    # walls from a to c and from c to b, the flow on their left: the direction of a cell at p; base: the second is a base
    function at(p, a, c, b; base=false)
        nrm(u, v) = (h = hypot(v[1] - u[1], v[2] - u[2]); [-(v[2] - u[2])/h, (v[1] - u[1])/h]); n1 = nrm(a, c); n2 = base ? [0.0, 0.0] : nrm(c, b); nx, ny = [NaN], [NaN]
        P._launch!(P._k_wall_direction!, P.CPU(), 1, nx, ny, [p[1]], [p[2]], [a[1], c[1]], [a[2], c[2]], [c[1], b[1]], [c[2], b[2]], [n1[1], n2[1]], [n1[2], n2[2]], Int32(2)); P.pb_sync(P.CPU()); (nx[1], ny[1])
    end
    dir(x, y, turn; base=false) = at((x, y), (-1.0, 0.0), (0.0, 0.0), (cos(turn), -sin(turn)); base)                     # the first along x, the second turned down by `turn`
    ray(q, r=0.1) = (r*sin(q), r*cos(q)); g = deg2rad
    @test all(isapprox.(dir(-0.3, 0.1, g(90)), (0, 1); atol=1e-12)) && all(isapprox.(dir(0.2, -0.2 + 0.1, g(45)), (sin(g(45)), cos(g(45))); atol=1e-12))      # over the one and over the other
    for q in (5, 29.9); @test all(isapprox.(dir(ray(g(q))..., g(170)), ray(g(q), 1.0); atol=1e-9)) && all(isapprox.(dir(ray(g(170 - q))..., g(170)), ray(g(170 - q), 1.0); atol=1e-9)); end      # within 30 degrees of either wall's normal
    for q in (30.1, 85, 139.9); @test dir(ray(g(q))..., g(170)) == (0, 0); end                                   # in the fan of a sharp edge
    for q in 0:5:55; @test dir(ray(g(q))..., g(55)) != (0, 0); end                                               # a wall that turns by less than 60 degrees has none
    @test dir(ray(g(20))..., g(90); base=true) != (0, 0) && dir(ray(g(31))..., g(90); base=true) == (0, 0) && dir(ray(g(70))..., g(90); base=true) == (0, 0) && dir(0.1, -0.3, g(90); base=true) == (0, 0)      # beside a base's corner and behind the base
    # the shared corner belongs to both walls, also where rounding puts the wall that the cell lies over a little farther away than the other (one corner in seventy with the six decimals of a
    # coordinate file; the two distances then differ by up to 4e-15): every cell here is more than 30 degrees off the first wall's normal and less off the second's
    u(i, j) = mod(i*0.6180339887498949 + j*0.7548776662466927, 1.0); f(z) = round(z; digits=6)
    @test all(1:3000) do i
        x0, y0, l1, l2, r, q, t = f(3u(i, 1) - 1), f(3u(i, 2) - 1), 0.02 + u(i, 3), 0.02 + u(i, 4), 10.0^(8u(i, 5) - 6), g(31 + 28u(i, 6)), 2pi*u(i, 7); put(x, y) = (x0 + cos(t)*x - sin(t)*y, y0 + sin(t)*x + cos(t)*y)
        at(put(r*sin(q), r*cos(q)), f.(put(-l1, 0.0)), (x0, y0), f.(put(l2*cos(g(60)), -l2*sin(g(60))))) != (0, 0)
    end
end
@testset "a march behind a thick edge" begin
    go(kw) = (c = blunt(; kw, alpha=8.0, march=true); r = steady(c; max_steps=600); (c, r)); (c, r), (d, q) = go(on()), go(Dict{String,String}())
    println("blunt edge, 8 degrees: ", r.outcome, " in ", r.nstep, " steps, lift ", r.loads.CL, "; without the correction ", q.outcome, " in ", q.nstep, ", ", q.loads.CL)
    @test r.outcome === :STEADY && q.outcome === :STEADY && abs(r.loads.CL/q.loads.CL - 1) < 0.05 && r.steady.restarts == 0
    P.turb_update!(c.w, c.m, c.st, c.bc, c.cfg); @test all(==(0.31), Array(c.w.turb.a1)[hypot.(Array(c.w.turb.wnx), Array(c.w.turb.wny)) .== 0])
end
@testset "behind the edge the plain model" begin
    c = case(; alpha=14.0, drop=1, kw=on()); steady(c); P.turb_update!(c.w, c.m, c.st, c.bc, c.cfg); T = c.w.turb; a1 = Array(T.a1); off = hypot.(Array(T.wnx), Array(T.wny)) .== 0
    @test all(==(0.31), a1[off]) && any(<(0.31), a1[.!off])
end

@testset "the start from the coarser mesh uses the correction too" begin
    start(kw) = (c = case(; alpha=14.0, kw); q = P.steady_coarse_start!(c.st, c.m, c.b, c.bc, c.cfg, c.fs, c.pv; work=c.w, wall_cap=150.0, max_steps=400, steady_tol=1e-6, turb_steady_tol=1e-7, min_cells=500); (q.used, Array(c.st.p)))
    a, b, same = start(Dict{String,String}()), start(on()), start(on("0.31,-5e-4,0")); @test a[1] && b[1] && a[2] != b[2] && isequal(a[2], same[2])
end

@testset "runs" begin
    off = case(; drop=1); same = case(; drop=1, kw=on("0.31,-5e-4,0")); act = case(; drop=1, kw=on()); high = case(; alpha=14.0, drop=1, kw=on()); high0 = case(; alpha=14.0, drop=1)
    ra, rb, rc, rd, re = steady(off), steady(same), steady(act), steady(high), steady(high0)
    @test ra.outcome === :STEADY && ra.nstep == rb.nstep && all(isequal(x, y) for (x, y) in zip(fields(off), fields(same)))        # a1 = 0.31 everywhere: the plain model bit for bit
    @test rc.outcome === :STEADY && abs(rc.loads.CL/ra.loads.CL - 1) < 0.02
    @test rd.outcome === :STEADY && re.outcome === :STEADY && rd.loads.CL < re.loads.CL && rd.loads.CD > re.loads.CD                   # near the stall less lift and more drag
    a1 = Array(high.w.turb.a1); @test extrema(a1) == (0.275, 0.31) && 0 < count(==(0.275), a1) < length(a1)
    # the constants held once the loads stand still: never in a run that settles by itself; asked for early, the same flow, and the hold is given back
    @test rd.steady.held == 0 && rd.steady.misfits == (0, 0) && re.steady.held == 0
    opt(n) = P.SteadyOptions(; sep_hold=n, load_window=10); never = case(; alpha=14.0, drop=1, kw=on()); rf = steady(never; opt=opt(0)); @test rf.nstep == rd.nstep && all(isequal(x, y) for (x, y) in zip(fields(never), fields(high)))
    early = case(; alpha=14.0, drop=1, kw=on()); seen = Bool[]; rg = steady(early; opt=opt(1), on_step=(s, r, l) -> push!(seen, early.w.turb.hold))
    @test rg.outcome === :STEADY && 10 < rg.steady.held < rg.nstep && any(seen) && !early.w.turb.hold && isapprox(rg.loads.CL, rd.loads.CL; rtol=1e-5)
    @test rg.steady.misfits == P.separation_misfits(early.w, early.m, early.st, early.bc, early.cfg)
    P.turb_update!(early.w, early.m, early.st, early.bc, early.cfg); mt = Array(P.lev(early.st.mut, 1)); P.separation_hold!(early.w, early.m, early.cfg); h = Array(early.w.turb.a1); P.turb_update!(early.w, early.m, early.st, early.bc, early.cfg)
    @test Set(h) == Set([-0.275, 0.31]) && Array(early.w.turb.a1) == h && isequal(mt, Array(P.lev(early.st.mut, 1))) && P.separation_misfits(early.w, early.m, early.st, early.bc, early.cfg) == (0, 0)      # deciding changes nothing at that flow
    early.w.turb.a1 .= 0.31; q = P.separation_misfits(early.w, early.m, early.st, early.bc, early.cfg); @test q[1] == q[2] == count(<(0), h)
    plain = case(; alpha=14.0, drop=1); rh = steady(plain; opt=opt(1)); @test rh.steady.held == 0 && rh.nstep == re.nstep      # the plain model has nothing to hold
    println("held from step ", rg.steady.held, " of ", rg.nstep, ", misfits ", rg.steady.misfits, ", lift ", rg.loads.CL)
    println("lift at 4 degrees ", ra.loads.CL, " -> ", rc.loads.CL, ", at 14 degrees ", re.loads.CL, " -> ", rd.loads.CL, ", steps ", (ra.nstep, rc.nstep, re.nstep, rd.nstep))
end
end
