# JXfoil tests of the dual-number derivatives (src/dual_support.jl, src/derivatives.jl, src/viscous_derivatives.jl),
# of forced transition (XFOIL's XTR: the keywords xtr_top, xtr_bot of the viscous solves), of the Mach number (XFOIL's MACH: the
# keyword mach), of fixed lift and the Reynolds/Mach types (XFOIL's CL and TYPE), of the flap hinge moment (XFOIL's FMOM) and of
# the geometry tools (XFOIL's GDES commands and INTE), against the XFOIL executable.
#   julia --project=third_party/JXfoil -e 'using Pkg; Pkg.test()'      (or: julia --project=third_party/JXfoil test/runtests.jl)
using JXfoil, Test, Printf
const FD = JXfoil.ForwardDiff
const XF = BLModelParams(equations = :xfoil)      # XFOIL's own equations, for every comparison with the XFOIL program (the default is RFOIL's since 28 December 2026)

af = naca4_airfoil(12); n = length(af.x)
camber = 0.01 .* sin.(pi .* clamp.(af.x, 0, 1))

@testset "dual values equal the plain solve, bit for bit" begin
    afd = dual_airfoil(af, zeros(n, 1), reshape(camber, n, 1); extra = 1)
    rd = solve_inviscid_case(afd, dual_scalar(5.0, 2, 2)); rp = solve_inviscid_case(af, 5.0)
    @test jx_value(rd.cl) === rp.cl
    @test jx_value(rd.cm_c4) === rp.cm_c4
    @test all(jx_value(rd.cp) .=== rp.cp)
    @test length(jx_gradient(rd.cl)) == 2 && all(isfinite, jx_gradient(rd.cl))
end

@testset "dual_airfoil and dual_scalar" begin
    afd = dual_airfoil(af, zeros(n, 2), hcat(af.y, camber))
    @test eltype(afd.x) <: FD.Dual{JXfoilTag,Float64,2}
    @test jx_value(afd.y) == af.y
    @test FD.partials(afd.y[3]).values == (af.y[3], camber[3])
    @test FD.partials(dual_scalar(3.0, 3, 2)).values == (0.0, 1.0, 0.0)
    @test isempty(jx_gradient(1.0))
end

@testset "viscous derivative restart (NACA 0012, 4 deg, Re 3e6)" begin
    r = solve_coupled_case_viscal(af, 4.0; reynolds = 3e6, ncrit = 9.0)
    @test r.provenance.converged
    g = viscal_derivatives(dual_airfoil(af, zeros(n, 1), reshape(camber, n, 1); extra = 1), dual_scalar(4.0, 2, 2), r;
                           reynolds = 3e6, ncrit = 9.0, deriv_tol = 1e-4)
    @test g.converged
    @test g.cl_mismatch < 2e-3
    @test abs(jx_value(g.cl) - r.cl) < 2e-3
    # the reference is the least-squares slope of a fine scan (+-0.02 deg): wider differences average the kinks where transition
    # crosses BL stations (+-0.2 deg gave 0.1083 against the local 0.1104), which a local derivative rightly does not see
    hs = collect(range(-0.02, 0.02; length = 5))
    cls = [solve_coupled_case_viscal(af, 4.0 + h; reynolds = 3e6, ncrit = 9.0).cl for h in hs]
    slope = (hcat(ones(5), hs) \ cls)[2]
    @printf("viscous dC_L/dalpha: dual %.6f, fine-scan slope %.6f\n", jx_gradient(g.cl)[2], slope)
    @test isapprox(jx_gradient(g.cl)[2], slope; rtol = 0.005)
end

# (2 Jan 2027) By thickness: the small difference of two large effects. The references are central differences (relative steps 1e-5 to 1e-7, equal to six digits) in a copy
# of the package wholly in double precision, its friction solve converged to 1e-10 (a difference in the delivered single precision is no reference here). The moment and the friction
# along the surface (integral of c_f over the arc of both sides) come from the same copy: a wrong moment, or a returned state without its derivatives, would not show in the lift.
@testset "viscous derivatives by thickness, camber and incidence" begin
    along(s, c) = sum((s[i+1] - s[i]) * (c[i+1] + c[i]) / 2 for i in 1:length(s)-1)
    friction(g) = sum(along(viscal_side_cf(g.state, k; flow = g.flow)...) for k in 1:2)
    for (code, re, a, strips, lift, moment, rubbing) in (
            (12, 6e6, 4.0, false, (0.026162, 0.116485, 0.109737), (-0.00240713, -0.02793722, 0.00046540), (-0.00152000, -0.00078117, -0.00183763)),
            (4412, 3e6, 2.0, false, (0.018127, 0.116459, 0.111604), (0.00535778, -0.02789511, -0.00002392), (0.00320207, 0.00026764, -0.00070741)),
            (12, 6e6, 10.0, true, (0.019719, 0.103408, 0.103814), (0.00102355, -0.02575123, 0.00108699), (-0.03865293, -0.00253879, -0.00585751)),
            (4412, 3e6, 8.0, true, (-0.054749, 0.085691, 0.089413), (0.02172558, -0.02258234, 0.00357138), (-0.01776128, 0.00005909, -0.00265369)))
        f = naca4_airfoil(code); m = length(f.x); bow = 0.01 .* sin.(pi .* clamp.(f.x, 0, 1))
        mean(x) = code == 12 ? 0.0 : x < 0.4 ? 0.04 / 0.16 * (0.8x - x^2) : 0.04 / 0.36 * (0.2 + 0.8x - x^2)
        kw = (; reynolds = re, ncrit = 9.0, (strips ? (xtr_top = 0.1, xtr_bot = 0.1) : (;))...)
        g = viscal_derivatives(dual_airfoil(f, zeros(m, 2), hcat(f.y .- mean.(f.x), bow); extra = 1), dual_scalar(a, 3, 3), solve_coupled_case_viscal(f, a; kw...); kw...)
        d = jx_gradient(g.cl); dm = jx_gradient(g.cm); df = jx_gradient(friction(g))
        @printf("NACA %04d, %.0f deg, %s: dC_L by thickness %.6f (%.6f), camber %.6f (%.6f), incidence %.6f (%.6f)\n", code, a, strips ? "strips" : "free", d[1], lift[1], d[2], lift[2], d[3], lift[3])
        @printf("    dC_m %.6f (%.6f), %.6f (%.6f), %.6f (%.6f); friction %.6f (%.6f), %.6f (%.6f), %.6f (%.6f)\n", dm[1], moment[1], dm[2], moment[2], dm[3], moment[3], df[1], rubbing[1], df[2], rubbing[2], df[3], rubbing[3])
        @test g.converged && g.iterations <= 10
        @test all(isapprox(d[k], lift[k]; rtol = 0.001) for k in 1:3)
        @test all(isapprox(dm[k], moment[k]; rtol = 0.001, atol = 2e-6) for k in 1:3)
        @test all(isapprox(df[k], rubbing[k]; rtol = 0.002, atol = 2e-6) for k in 1:3)
        @test typeof(g.cl) === FD.Dual{JXfoilTag,Float64,3} && eltype(g.state.thet) === FD.Dual{JXfoilTag,Float64,3}
    end
    # two kinds of derivative at once, or one inside another, would be added together: refused
    f = naca4_airfoil(12); m = length(f.x); r = solve_coupled_case_viscal(f, 4.0; reynolds = 6e6); af = dual_airfoil(f, zeros(m, 1), reshape(f.y, m, 1); extra = 1)
    other = FD.Dual{:another}(4.0, 0.0, 1.0); inner = FD.Dual{:another}(FD.Dual{JXfoilTag}(4.0, 1.0), FD.Dual{JXfoilTag}(1.0, 0.0))
    @test_throws ArgumentError viscal_derivatives(af, other, r; reynolds = 6e6)
    @test_throws ArgumentError viscal_derivatives(f, inner, r; reynolds = 6e6)
    @test viscal_derivatives(af, dual_scalar(4.0, 2, 2), r; reynolds = 6e6).converged
end

@testset "plain flap (deflect_flap)" begin
    a12 = naca4_airfoil(12)
    @test deflect_flap(a12, 0.7, 0.0) === a12
    up = deflect_flap(a12, 0.7, 30.0); dn = deflect_flap(a12, 0.7, -30.0)
    # the trailing edge (x 1, y about 0) turns about the hinge (0.7, mid-thickness 0): to x 0.7 + 0.3 cos 30, y -0.3 sin 30
    k = argmin(up.y)
    @test isapprox(up.x[k], 0.7 + 0.3 * cosd(30); atol = 3e-3) && isapprox(up.y[k], -0.3 * sind(30); atol = 3e-3)
    @test abs(maximum(dn.y) + minimum(up.y)) < 1e-9          # a symmetric section: -30 deg is the mirror of +30 deg
    @test all(isfinite, up.x) && all(isfinite, up.y) && length(up.x) > length(a12.x) - 10
    # generic in the number type: the derivative of the deflected outline (a thickness scaling) equals the plain difference
    n12 = length(a12.x); d = dual_airfoil(a12, zeros(n12, 1), reshape(a12.y, n12, 1)); dd = deflect_flap(d, 0.7, 30.0)
    h = 1e-6; p = deflect_flap(Airfoil(a12.name, a12.x, a12.y .* (1 + h)), 0.7, 30.0); m = deflect_flap(Airfoil(a12.name, a12.x, a12.y .* (1 - h)), 0.7, 30.0)
    @test length(p.y) == length(dd.y) == length(m.y)
    @test maximum(abs.(first.(jx_gradient.(dd.y)) .- (p.y .- m.y) ./ (2h))) < 1e-5
    @test maximum(abs.(jx_value.(dd.y) .- up.y)) < 1e-12
    # arc = :inscribed: the hinge at the centre of the circle inscribed on the hinge line, the opening side along that circle
    x12, y12 = a12.x, a12.y; il = argmin(x12); xu = x12[il:-1:1]; yu = y12[il:-1:1]; xl = x12[il:end]; yl = y12[il:end]
    yc, r, tu, tl = JXfoil._inscribed_on_line(xu, yu, xl, yl, 0.7)
    @test abs(yc) < 1e-12                                                    # a symmetric section: the centre on the chord
    @test isapprox(JXfoil._nearest_on_polyline(xu, yu, 0.7, yc)[1], r; atol = 1e-12) && isapprox(JXfoil._nearest_on_polyline(xl, yl, 0.7, yc)[1], r; atol = 1e-12)
    @test r < JXfoil._surface_y_at(xu, yu, 0.7)                              # inscribed: below the half thickness on the line
    ui = deflect_flap(a12, 0.7, 30.0; arc = :inscribed); di = deflect_flap(a12, 0.7, -30.0; arc = :inscribed)
    @test abs(maximum(di.y) + minimum(ui.y)) < 1e-12
    # no kink on the opening side: the largest turning per node near the hinge (upper side) is the arc's own step, 30/12 deg
    turn(f, k) = rad2deg(abs(atan((f.y[k+1]-f.y[k])*(f.x[k]-f.x[k-1]) - (f.x[k+1]-f.x[k])*(f.y[k]-f.y[k-1]), (f.x[k+1]-f.x[k])*(f.x[k]-f.x[k-1]) + (f.y[k+1]-f.y[k])*(f.y[k]-f.y[k-1]))))
    @test maximum(turn(ui, k) for k in 2:length(ui.x)-1 if abs(ui.x[k] - 0.7) < 0.08 && ui.y[k] > 0) < 2.5 + 1e-6
    ddi = deflect_flap(d, 0.7, 30.0; arc = :inscribed)
    pi_ = deflect_flap(Airfoil(a12.name, a12.x, a12.y .* (1 + h)), 0.7, 30.0; arc = :inscribed); mi_ = deflect_flap(Airfoil(a12.name, a12.x, a12.y .* (1 - h)), 0.7, 30.0; arc = :inscribed)
    @test length(pi_.y) == length(ddi.y) == length(mi_.y) && maximum(abs.(first.(jx_gradient.(ddi.y)) .- (pi_.y .- mi_.y) ./ (2h))) < 1e-6
    # merge (6 Dec 2026): a node almost on an inserted point is left out, so no sliver segment forms; off by default
    seg(f) = [hypot(f.x[k+1] - f.x[k], f.y[k+1] - f.y[k]) for k in 1:length(f.x)-1]
    m0 = deflect_flap(a12, 0.7, 30.0; arc = :inscribed, merge = 0.0)
    @test m0.x == ui.x && m0.y == ui.y
    hinges = 0.70 .+ 2.5e-5 .* (0:400)
    @test minimum(minimum(seg(deflect_flap(a12, xh, 30.0; arc = :inscribed))) for xh in hinges) < 0.2 * minimum(seg(a12))    # slivers without it
    @test all(minimum(seg(deflect_flap(a12, xh, s; arc = :inscribed, merge = 0.1))) > 0.99 * minimum(seg(a12)) for xh in hinges, s in (30.0, -30.0))
    dm = deflect_flap(d, 0.7058, 30.0; arc = :inscribed, merge = 0.1)
    pm_ = deflect_flap(Airfoil(a12.name, a12.x, a12.y .* (1 + h)), 0.7058, 30.0; arc = :inscribed, merge = 0.1); mm_ = deflect_flap(Airfoil(a12.name, a12.x, a12.y .* (1 - h)), 0.7058, 30.0; arc = :inscribed, merge = 0.1)
    @test length(pm_.y) == length(dm.y) == length(mm_.y) && maximum(abs.(first.(jx_gradient.(dm.y)) .- (pm_.y .- mm_.y) ./ (2h))) < 1e-6
    @test_throws ArgumentError deflect_flap(a12, 0.7, 30.0; arc = :inscribed, merge = 0.6)
end

include("flap_close.jl")              # the closing side cut as XFOIL's FLAP cuts it (close = :intersect, 11 Dec 2026)
include("flap_nose.jl")               # the control surface with a round nose about its hinge (arc = :tangent, 29 Dec 2026)

# Last (it redefines JXfoil's precision map for the rest of this process): with the Float32 regions run in Float64, central
# differences are clean, and the inviscid dual derivatives must match them closely.
@testset "flap hinge moment (XFOIL's FMOM and FNEW; NACA 0012)" begin
    # The XFOIL executable on this section's coordinates (LOAD, PANE, [MACH m,] FNEW x y, ALFA 4, FMOM): moment, x force, y force.
    # XFOIL read the section from a file; on the loaded file the two codes agree to XFOIL's six printed decimals (the battery of the
    # private record). The in-memory section of these tests gives a panel solution that differs from the loaded file's by up to 2e-6
    # in the moment and 2e-5 in the forces (as in the lift of the other testsets): the tolerances below.
    near(h, ref) = abs(h.moment - ref[1]) < 3e-6 && abs(h.fx - ref[2]) < 2.5e-5 && abs(h.fy - ref[3]) < 2.5e-5
    r = solve_inviscid_case(af, 4.0)
    h = hinge_moment(r, 0.7; y = 0.0)
    @printf("inviscid, hinge (0.7, 0): moment %.6f (XFOIL 0.003565)  forces %.6f %.6f (-0.010265 0.035287)\n", h.moment, h.fx, h.fy)
    @test near(h, (0.003565, -0.010265, 0.035287))
    @test near(hinge_moment(r, 0.8; y = 0.01), (0.001131, -0.005180, 0.018195))
    @test near(hinge_moment(solve_inviscid_case(af, 4.0; mach = 0.5), 0.7; y = 0.0), (0.004106, -0.011847, 0.040957))
    # the hinge height: mid-thickness by default, a fraction of the thickness by yt (XFOIL prints the surface heights 0.0366)
    @test abs(hinge_moment(r, 0.7).y) < 1e-6 && abs(h.top[2] - 0.0366) < 5e-5 && abs(h.bottom[2] + 0.0366) < 5e-5
    @test hinge_moment(r, 0.7; yt = 1.0).y ≈ h.top[2] && hinge_moment(r, 0.7; yt = 0.0).y ≈ h.bottom[2]
    @test abs(h.top[1] - 0.7) < 1e-9 && abs(h.bottom[1] - 0.7) < 1e-9
    # the surface integral (rule = :surface) on a uniform pressure: the closed-form force and moment of the open contour
    x = r.xnode; y = r.ynode; u = JXfoil._hinge_moment(x, y, ones(length(x)), 0.7, 0.01, 0.5, :surface)
    d2(p) = (p[1] - 0.7)^2 + (p[2] - 0.01)^2
    @test abs(u.fx + (u.top[2] - u.bottom[2])) < 1e-6 && abs(u.fy) < 1e-6
    @test abs(u.moment - 0.5 * (d2(u.top) - d2(u.bottom))) < 1e-6
    s = hinge_moment(r, 0.7; y = 0.0, rule = :surface)
    @printf("  the surface integral: moment %.6f, forces %.6f %.6f\n", s.moment, s.fx, s.fy)
    @test 0.9 * h.moment < s.moment < h.moment          # XFOIL's sum adds the two cuts and counts two pieces twice: a few per cent here
    @test_throws ArgumentError hinge_moment(r, 1.2)
    @test_throws ArgumentError hinge_moment(r, 0.7; rule = :other)
    # viscous, Re 3e6 (VISC 3e6, FNEW, ALFA 4, FMOM), and with a Mach number and strips (MACH 0.5, XTR 0.1 0.1, ALFA 2)
    v = solve_coupled_case_viscal(af, 4.0; reynolds = 3e6, ncrit = 9.0, model = XF)
    hv = hinge_moment(v, 0.7; y = 0.0)
    @printf("viscous, hinge (0.7, 0): moment %.6f (XFOIL 0.002092)  forces %.6f %.6f (-0.009088 0.024698)\n", hv.moment, hv.fx, hv.fy)
    @test near(hv, (0.002092, -0.009088, 0.024698))
    @test near(hinge_moment(v, 0.8; y = 0.01), (0.000518, -0.004516, 0.010706))
    vm = solve_coupled_case_viscal(af, 2.0; reynolds = 3e6, ncrit = 9.0, model = XF, mach = 0.5, xtr_top = 0.1, xtr_bot = 0.1)
    hm = hinge_moment(vm, 0.7; y = 0.0, mach = 0.5)
    @printf("viscous, Mach 0.5, strips: moment %.6f (XFOIL 0.001282)  forces %.6f %.6f (-0.010298 0.015188)\n", hm.moment, hm.fx, hm.fy)
    @test near(hm, (0.001282, -0.010298, 0.015188))
    @test_throws ArgumentError hinge_moment(vm, 0.7; y = 0.0)                  # the Mach number of the solve is needed, and checked
    @test_throws ArgumentError hinge_moment(v, 0.7; y = 0.0, mach = 0.5)
    # a deflected flap (deflect_flap at 0.75 c, 10 deg; XFOIL on the same coordinates, FNEW 0.75 0, ALFA 2): the hinge of the flap
    @test all(isapprox.(flap_hinge(af, 0.75), (0.75, 0.0); atol = 1e-9))
    @test abs(flap_hinge(af, 0.75; arc = :inscribed)[2]) < 1e-6
    hf = hinge_moment(solve_inviscid_case(deflect_flap(af, 0.75, 10.0; close = :legacy), 2.0), 0.75; y = flap_hinge(af, 0.75)[2])
    @printf("flap 10 deg, inviscid 2 deg: moment %.6f (XFOIL 0.010997)  forces %.6f %.6f (-0.001188 0.146491)\n", hf.moment, hf.fx, hf.fy)
    @test near(hf, (0.010997, -0.001188, 0.146491))
    # the outline written to a file, as XFOIL read it (29 Dec 2026): both cuts of the closing side to XFOIL's six printed decimals
    mktempdir() do dir
        for (close, ref) in ((:legacy, (0.010992, -0.001224, 0.146462)), (:intersect, (0.011013, -0.001441, 0.146069)))
            f = deflect_flap(af, 0.75, 10.0; close = close); path = joinpath(dir, "flap.dat")
            open(path, "w") do io
                println(io, "flap"); foreach((x, y) -> @printf(io, "%.9f %.9f\n", x, y), f.x, f.y)
            end
            g = hinge_moment(solve_inviscid_case(load_airfoil(path), 2.0), 0.75; y = 0.0)
            @printf("  the same from a file, close = %s: moment %.6f  forces %.6f %.6f (XFOIL %.6f %.6f %.6f)\n", close, g.moment, g.fx, g.fy, ref...)
            @test all(abs.((g.moment, g.fx, g.fy) .- ref) .< 1.1e-6)
        end
    end
end

@testset "forced transition (XFOIL's XTR; NACA 0012, Re 3e6)" begin
    # the reference: the XFOIL executable on this section's own coordinates (LOAD, PANE, VISC 3e6, XTR x_upper x_lower): alpha, C_L, C_D
    ref = [((0.1, 0.1), [(0.0, 0.0000, 0.00849), (2.0, 0.2289, 0.00856), (4.0, 0.4570, 0.00878), (6.0, 0.6791, 0.00972)]),
           ((0.3, 0.6), [(0.0, -0.0063, 0.00594), (2.0, 0.2254, 0.00579), (4.0, 0.4513, 0.00702), (6.0, 0.6734, 0.00853)]),
           ((0.05, 1.0), [(0.0, -0.0128, 0.00700), (2.0, 0.2129, 0.00681), (4.0, 0.4368, 0.00696), (6.0, 0.6548, 0.00760)])]
    for ((xu, xl), rows) in ref
        res = solve_coupled_polar_viscal(af, first.(rows); reynolds = 3e6, ncrit = 9.0, model = XF, sweep_anchor = 0.0, xtr_top = xu, xtr_bot = xl)
        for (q, (a, cl, cd)) in zip(res, rows)
            @printf("forced transition %.2f / %.2f, alpha %.0f: C_L %.4f (XFOIL %.4f)  C_D %.5f (%.5f)  x_tr %.4f / %.4f\n", xu, xl, a, q.cl, cl, q.cd, cd, q.top_xtr, q.bot_xtr)
            @test q.provenance.converged
            @test abs(q.cl - cl) < 3e-4
            @test abs(q.cd - cd) < 2e-5
            @test q.top_xtr <= xu + 1e-3                     # free transition may come first, never later than the strip
        end
    end
    # no strip: the same numbers as without the keywords, bit for bit
    r0 = solve_coupled_case_viscal(af, 4.0; reynolds = 3e6, ncrit = 9.0)
    r1 = solve_coupled_case_viscal(af, 4.0; reynolds = 3e6, ncrit = 9.0, xtr_top = 1.0, xtr_bot = 1.0)
    @test r0.cl === r1.cl && r0.cd === r1.cd && r0.top_xtr === r1.top_xtr && r0.bot_xtr === r1.bot_xtr
    # A strip between the stagnation point and the first BL station (the lower one here: checked on the inviscid start). XFOIL never
    # forces transition there: at this point it leaves the lower surface laminar (C_D 0.00668), and half a degree later it ends in
    # NaN. JXfoil forces in the first interval, which continues the tripped polar (3.75 deg, both codes: C_L 0.4265, C_D 0.00866).
    model = XF; fl = with_forced_transition(JXfoil._xfoil_bl_flow_params(6e6; model = model), 0.005, 0.005)
    inv = solve_inviscid_case(af, 4.0)
    _, lo, _, _ = JXfoil._mrchue_initial_march_with_wake(inv, JXfoil._xfoil_bl_topology_f32(inv); flow = fl, model = model, ncrit = 9.0)
    xi = lo.x[end] - JXfoil._viscal_trip_arcs(inv, fl)[2]
    @test 0 < xi <= lo.x[1]
    r = solve_coupled_case_viscal(af, 4.0; reynolds = 6e6, ncrit = 9.0, model = XF, xtr_top = 0.005, xtr_bot = 0.005)
    @printf("strips at 0.005, 4 deg, Re 6e6: C_L %.4f  C_D %.5f  x_tr %.4f / %.4f
", r.cl, r.cd, r.top_xtr, r.bot_xtr)
    @test r.provenance.converged
    @test r.top_xtr < 0.01 && r.bot_xtr < 0.01
    @test abs(r.cl - 0.4547) < 1e-3 && abs(r.cd - 0.00873) < 5e-5
end

@testset "viscous derivatives with forced transition" begin
    kw = (reynolds = 3e6, ncrit = 9.0, xtr_top = 0.1, xtr_bot = 0.1)
    r = solve_coupled_case_viscal(af, 4.0; kw...)
    g = viscal_derivatives(dual_airfoil(af, zeros(n, 1), reshape(camber, n, 1); extra = 1), dual_scalar(4.0, 2, 2), r; deriv_tol = 1e-4, kw...)
    @test g.converged
    @test abs(jx_value(g.cl) - r.cl) < 2e-3
    hs = collect(range(-0.02, 0.02; length = 5))
    slope = (hcat(ones(5), hs) \ [solve_coupled_case_viscal(af, 4.0 + h; kw...).cl for h in hs])[2]
    bent(h) = JXfoil.Airfoil(af.name, af.x, af.y .+ h .* camber)
    ks = collect(range(-0.05, 0.05; length = 5))
    shape = (hcat(ones(5), ks) \ [solve_coupled_case_viscal(bent(k), 4.0; kw...).cl for k in ks])[2]
    @printf("forced transition: dC_L/dalpha dual %.6f, scan %.6f;  dC_L/dcamber dual %.6f, scan %.6f\n", jx_gradient(g.cl)[2], slope, jx_gradient(g.cl)[1], shape)
    @test isapprox(jx_gradient(g.cl)[2], slope; rtol = 0.005)
    @test isapprox(jx_gradient(g.cl)[1], shape; rtol = 0.01)
end

@testset "Mach number (XFOIL's MACH: the Karman-Tsien correction; NACA 0012)" begin
    @test isapprox(sonic_cp(0.5), -2.1327; atol = 1e-3)              # XFOIL prints -2.13
    @test sonic_cp(0.0) == -Inf
    # inviscid: the XFOIL executable on this section's coordinates (LOAD, PANE, MACH m, ALFA a; its polar file): Mach, alpha, C_L, C_m
    for (m, a, cl, cm) in ((0.3, 2.0, 0.2568, -0.0028), (0.5, 4.0, 0.5900, -0.0042), (0.7, 2.0, 0.3832, -0.0019), (0.7, 4.0, 0.7952, 0.0017))
        r = solve_inviscid_case(af, a; mach = m)
        @printf("inviscid, Mach %.1f, alpha %.0f: C_L %.4f (XFOIL %.4f)  C_m %.4f (%.4f)  lowest Cp %.3f (sonic %.3f)\n", m, a, r.cl, cl, r.cm_c4, cm, minimum(r.cp), sonic_cp(m))
        @test abs(r.cl - cl) < 1.5e-4
        @test abs(r.cm_c4 - cm) < 1.5e-4
    end
    r0 = solve_inviscid_case(af, 4.0); r1 = solve_inviscid_case(af, 4.0; mach = 0.0)
    @test r0.cl === r1.cl && r0.cm_c4 === r1.cm_c4 && all(r0.cp .=== r1.cp)
    # viscous, Re 3e6 (LOAD, PANE, VISC 3e6, MACH m [, XTR]): (Mach, strips), then alpha, C_L, C_D. At Mach 0.5, 4 deg, free transition,
    # XFOIL itself does not converge (400 iterations, transition at a station edge), so that point is left out.
    ref = [((0.5, 1.0, 1.0), [(0.0, 0.0000, 0.00552), (2.0, 0.2635, 0.00588), (6.0, 0.7857, 0.00883)]),
           ((0.7, 1.0, 1.0), [(2.0, 0.3290, 0.00674), (4.0, 0.6613, 0.00846), (5.0, 0.8265, 0.01024)]),
           ((0.5, 0.1, 0.1), [(0.0, 0.0000, 0.00866), (2.0, 0.2713, 0.00878), (4.0, 0.5456, 0.00921)])]
    for ((m, xu, xl), rows) in ref
        res = solve_coupled_polar_viscal(af, first.(rows); reynolds = 3e6, ncrit = 9.0, model = XF, sweep_anchor = first(rows)[1], xtr_top = xu, xtr_bot = xl, mach = m)
        for (q, (a, cl, cd)) in zip(res, rows)
            @printf("Mach %.1f, strips %.1f / %.1f, alpha %.0f: C_L %.4f (XFOIL %.4f)  C_D %.5f (%.5f)  x_tr %.4f / %.4f\n", m, xu, xl, a, q.cl, cl, q.cd, cd, q.top_xtr, q.bot_xtr)
            @test q.provenance.converged
            @test abs(q.cl - cl) < 3e-4
            @test abs(q.cd - cd) < 2e-5
        end
    end
    # Mach 0 by the keyword: the same numbers as without it, bit for bit
    v0 = solve_coupled_case_viscal(af, 4.0; reynolds = 3e6, ncrit = 9.0)
    v1 = solve_coupled_case_viscal(af, 4.0; reynolds = 3e6, ncrit = 9.0, mach = 0.0)
    @test v0.cl === v1.cl && v0.cd === v1.cd && v0.cm_c4 === v1.cm_c4 && v0.top_xtr === v1.top_xtr && v0.bot_xtr === v1.bot_xtr
    # the keyword follows the executable's viscosity law (XFOIL_HVRAT); a flow record carries any other, and must agree with the keyword
    @test JXfoil.XFOIL_HVRAT == 0.0
    fl = JXfoil._xfoil_bl_flow_params(3e6; minf = 0.5)
    @test fl.minf == 0.5f0 && fl.tkbl > 0
    @test_throws ArgumentError solve_coupled_case_viscal(af, 2.0; reynolds = 3e6, mach = 1.0)
    @test_throws ArgumentError solve_coupled_case_viscal(af, 2.0; reynolds = 3e6, mach = 0.3, flow = fl)
    @test_throws ArgumentError solve_inviscid_case(af, 2.0; mach = -0.1)
    # far beyond the correction's validity nothing is returned as converged (XFOIL: 400 iterations and NaN in its transition check); a
    # final state whose edge speed sits at the limiting speed of the gas is marked :edge_speed_limit
    @test JXfoil._kt_edge_speed(1.2f0, fl) == (JXfoil._kt_edge_speed(1.2f0, fl)[1], false) && JXfoil._kt_edge_speed(1.2f0, fl)[1] > 1.2f0
    @test JXfoil._kt_edge_speed(3.2f0, fl)[2] && isfinite(JXfoil._kt_edge_speed(3.2f0, fl)[1])
    @test JXfoil._kt_edge_speed(1.2f0, JXfoil._xfoil_bl_flow_params(3e6)) === (1.2f0, false)
    rs = solve_coupled_case_viscal(af, 8.0; reynolds = 3e6, ncrit = 9.0, model = XF, mach = 0.8)
    @printf("Mach 0.8, 8 deg: converged %s, status %s\n", rs.provenance.converged, rs.provenance.status)
    @test !rs.provenance.converged
end

@testset "viscous derivatives with a Mach number (strips at 0.1, Mach 0.5)" begin
    kw = (reynolds = 3e6, ncrit = 9.0, xtr_top = 0.1, xtr_bot = 0.1, mach = 0.5)
    r = solve_coupled_case_viscal(af, 4.0; kw...)
    g = viscal_derivatives(dual_airfoil(af, zeros(n, 1), reshape(camber, n, 1); extra = 1), dual_scalar(4.0, 2, 2), r; deriv_tol = 1e-4, kw...)
    @test g.converged
    @test abs(jx_value(g.cl) - r.cl) < 2e-3
    hs = collect(range(-0.02, 0.02; length = 5))
    slope = (hcat(ones(5), hs) \ [solve_coupled_case_viscal(af, 4.0 + h; kw...).cl for h in hs])[2]
    bent(h) = JXfoil.Airfoil(af.name, af.x, af.y .+ h .* camber)
    ks = collect(range(-0.05, 0.05; length = 5))
    shape = (hcat(ones(5), ks) \ [solve_coupled_case_viscal(bent(k), 4.0; kw...).cl for k in ks])[2]
    @printf("Mach 0.5, forced transition: dC_L/dalpha dual %.6f, scan %.6f;  dC_L/dcamber dual %.6f, scan %.6f\n", jx_gradient(g.cl)[2], slope, jx_gradient(g.cl)[1], shape)
    @test isapprox(jx_gradient(g.cl)[2], slope; rtol = 0.005)
    @test isapprox(jx_gradient(g.cl)[1], shape; rtol = 0.01)
end

@testset "fixed lift and the Reynolds/Mach types (XFOIL's CL and TYPE; NACA 0012)" begin
    # XFOIL's MRCL
    @test xfoil_type_conditions(1, 3e6, 0.3, 0.5) == (3e6, 0.3)
    @test all(isapprox.(xfoil_type_conditions(2, 3e6, 0.3, 0.25), (6e6, 0.6)))
    @test all(isapprox.(xfoil_type_conditions(3, 1.5e6, 0.3, 0.5), (3e6, 0.3)))
    @test_throws ArgumentError xfoil_type_conditions(2, 3e6, 0.3, 0.0)        # no operating point at zero lift
    @test_throws ArgumentError xfoil_type_conditions(2, 3e6, 0.5, 0.2)        # Mach number above 0.99
    @test_throws ArgumentError xfoil_type_conditions(4, 3e6, 0.3, 0.5)
    # inviscid, the XFOIL executable on this section's coordinates (TYPE t, MACH m, then CL c or ALFA a; its polar file)
    for (ty, m, cl, a) in ((1, 0.5, 0.5, 3.403), (1, 0.5, 0.8, 5.361), (2, 0.3, 0.5, 3.619), (2, 0.3, 0.8, 6.073))
        r = solve_inviscid_case_cl(af, cl; mach = m, type = ty)
        @printf("inviscid, type %d, Mach input %.1f, C_L %.1f: incidence %.4f (XFOIL %.3f)\n", ty, m, cl, r.alpha_deg, a)
        @test abs(r.cl - cl) < 1e-6
        @test abs(r.alpha_deg - a) < 1e-3
    end
    for (a, cl) in ((2.0, 0.3047), (4.0, 0.5464), (6.0, 0.7910))               # type 2 at a given incidence: M sqrt(C_L) = 0.3
        r = solve_inviscid_case(af, a; mach = 0.3, type = 2)
        @test abs(r.cl - cl) < 1.5e-4
    end
    r3 = solve_inviscid_case(af, 4.0; mach = 0.3, type = 3); r1 = solve_inviscid_case(af, 4.0; mach = 0.3)
    @test r3.cl === r1.cl                                                      # type 3 leaves the Mach number alone
    # viscous, Ncrit 9 (VISC re, MACH m, TYPE t, then CL c): type, Reynolds input, Mach input, C_L, then XFOIL's incidence and C_D
    for (ty, re, m, cl, a, cd) in ((1, 3e6, 0.0, 0.5, 4.534, 0.00651), (2, 3e6, 0.3, 0.5, 3.982, 0.00651), (3, 1.5e6, 0.0, 1.0, 8.901, 0.01193))
        q = solve_coupled_case_viscal_cl(af, cl; reynolds = re, ncrit = 9.0, model = XF, mach = m, type = ty)
        @printf("type %d, C_L %.1f: incidence %.4f (XFOIL %.3f)  C_L %.5f  C_D %.5f (%.5f)  Re %.4e\n", ty, cl, q.alpha_deg, a, q.cl, q.cd, cd, q.reynolds)
        @test q.provenance.converged
        @test abs(q.cl - cl) <= 5e-5
        @test abs(q.alpha_deg - a) < 2e-3
        @test abs(q.cd - cd) < 2e-5
        @test isapprox(q.reynolds, xfoil_type_conditions(ty, re, m, cl)[1])
    end
    # types 2 and 3 at a given incidence (ALFA 4): XFOIL's C_L and C_D
    for (ty, re, m, cl, cd) in ((2, 3e6, 0.3, 0.5021, 0.00652), (3, 1.5e6, 0.0, 0.4438, 0.00614))
        q = solve_coupled_case_viscal(af, 4.0; reynolds = re, ncrit = 9.0, model = XF, mach = m, type = ty)
        @printf("type %d, 4 deg: C_L %.4f (XFOIL %.4f)  C_D %.5f (%.5f)  Re %.4e\n", ty, q.cl, cl, q.cd, cd, q.reynolds)
        @test q.provenance.converged
        @test abs(q.cl - cl) < 3e-4
        @test abs(q.cd - cd) < 2e-5
        @test isapprox(q.reynolds, xfoil_type_conditions(ty, re, m, q.cl)[1]; rtol = 1e-4)
    end
    # type 1 by the keyword: the same numbers as without it, bit for bit
    v0 = solve_coupled_case_viscal(af, 4.0; reynolds = 3e6, ncrit = 9.0)
    v1 = solve_coupled_case_viscal(af, 4.0; reynolds = 3e6, ncrit = 9.0, type = 1)
    @test v0.cl === v1.cl && v0.cd === v1.cd && v0.top_xtr === v1.top_xtr && v0.bot_xtr === v1.bot_xtr
    # a lift above the maximum is returned as not reached, with the closest converged solve
    qx = solve_coupled_case_viscal_cl(af, 3.0; reynolds = 3e6, ncrit = 9.0, alpha_guess = 10.0, max_outer = 3)
    @printf("C_L 3.0 asked: converged %s, status %s, closest C_L %.4f at %.3f deg\n", qx.provenance.converged, qx.provenance.status, qx.cl, qx.alpha_deg)
    @test !qx.provenance.converged && qx.provenance.status == :cl_not_reached
    # the flow record and the types exclude each other; duals are refused
    fl = JXfoil._xfoil_bl_flow_params(3e6)
    @test_throws ArgumentError solve_coupled_case_viscal(af, 4.0; reynolds = 3e6, type = 2, flow = fl)
    @test_throws ArgumentError solve_coupled_case_viscal_cl(af, 0.5; reynolds = 3e6, type = 2, flow = fl)
    @test_throws ArgumentError solve_inviscid_case_cl(dual_airfoil(af, zeros(n, 1), reshape(camber, n, 1)), 0.5)
end

# Geometry tools (XFOIL's GDES commands and INTE). References: the XFOIL executable on this section written as a file
# (validation record: tests_gdes_xf.txt, sections/n4412jx.dat); XFOIL works in single precision and saves seven digits.
@testset "geometry tools (XFOIL's TSET, TFAC, HIGH, LERA, TGAP, UNIT, DERO, ADEG, CANG, BEND, INTE; NACA 4412)" begin
    g4 = naca4_airfoil(4412); xt = 1.0e-5                      # xt: XFOIL's own opposite-point tolerance
    pt(a, i, x, y) = abs(a.x[i] - x) < 3.0e-6 && abs(a.y[i] - y) < 3.0e-6
    @testset "the numbers XFOIL prints" begin
        g = geometry_parameters(g4; tol = xt)
        @test isapprox(g.thickness, 0.120203; atol = 1.0e-6) && isapprox(g.xthickness, 0.294; atol = 6.0e-4)
        @test isapprox(g.camber, 0.038164; atol = 1.0e-6) && isapprox(g.xcamber, 0.422; atol = 6.0e-4)
        t = thickness_camber(g4; tol = xt)
        @test isapprox(t.thickness, 0.1202; atol = 6.0e-5) && isapprox(t.xthickness, 0.296; atol = 6.0e-4)
        @test isapprox(t.camber, 0.0370; atol = 6.0e-5) && isapprox(t.xcamber, 0.404; atol = 6.0e-4)
        ca = corner_angles(g4)
        @test isapprox(ca.amax, 12.933; atol = 1.0e-3) && ca.imax == 81
        b = bending_properties(g4); r6(v, ref) = isapprox(v, ref; rtol = 4.0e-6)
        @test r6(b.area, 0.824760e-01) && r6(b.slen, 2.05021) && r6(b.xc, 0.419969) && r6(b.yc, 0.311311e-01)
        @test r6(b.iyy, 0.456695e-02) && r6(b.ixx, 0.755039e-04) && r6(b.j, 0.274292e-03)
        @test r6(b.xct, 0.493218) && r6(b.yct, 0.269071e-01) && r6(b.iyyt, 0.176902) && r6(b.ixxt, 0.429496e-02) && r6(b.jt, 0.132714e-01)
        @test r6(b.xmax - b.xc, 0.580197) && r6(b.ymin - b.yc, -0.601311e-01)
    end
    @testset "TSET 0.10 0.03" begin
        a = set_thickness_camber(g4; thickness = 0.10, camber = 0.03, tol = xt); g = geometry_parameters(a; tol = xt)
        @test length(a.x) == length(g4.x)
        @test pt(a, 2, 0.9997856, 0.5439934e-03) && pt(a, 41, 0.5011252, 0.7531255e-01) && pt(a, 81, -0.1935348e-06, -0.6261089e-04)
        @test pt(a, 121, 0.4988278, -0.1274938e-01) && pt(a, 160, 0.9994398, -0.1623982e-02)
        @test isapprox(g.thickness, 0.099999; atol = 1.5e-6) && isapprox(g.camber, 0.030984; atol = 1.5e-6)
    end
    @testset "HIGH 0.35 0.45" begin
        a = set_highpoints(g4; xthickness = 0.35, xcamber = 0.45, tol = xt); g = geometry_parameters(a; tol = xt)
        @test pt(a, 2, 0.9997881, 0.1361477e-02) && pt(a, 41, 0.5011762, 0.9563994e-01) && pt(a, 81, 0.0, -0.5112956e-03)
        @test pt(a, 121, 0.4988239, -0.1636310e-01) && pt(a, 160, 0.9994410, -0.1251485e-02)
        @test isapprox(g.thickness, 0.120213; atol = 1.5e-6) && isapprox(g.xthickness, 0.347; atol = 6.0e-4)
        @test isapprox(g.camber, 0.038707; atol = 1.5e-6) && isapprox(g.xcamber, 0.460; atol = 6.0e-4)
    end
    @testset "LERA 2 0.2" begin
        a = scale_le_radius(g4, 2.0; blend = 0.2, tol = xt); g = geometry_parameters(a; tol = xt)
        @test pt(a, 2, 0.9997880, 0.1357579e-02) && pt(a, 41, 0.5011817, 0.9360483e-01) && pt(a, 81, -0.3996371e-05, -0.1292877e-02)
        @test pt(a, 121, 0.4988182, -0.1584959e-01) && pt(a, 160, 0.9994410, -0.1254957e-02)
        @test isapprox(g.thickness, 0.133475; atol = 1.5e-6) && isapprox(le_radius(a), 0.02885; atol = 6.0e-6)
    end
    @testset "TGAP 0.01 0.5" begin
        a = set_te_gap(g4, 0.01; blend = 0.5); g = geometry_parameters(a; tol = xt)
        @test pt(a, 2, 1.000282, 0.5059528e-02) && pt(a, 41, 0.5013266, 0.9294387e-01) && pt(a, 81, -0.5630196e-07, -0.4222417e-06)
        @test pt(a, 121, 0.4986744, -0.1515926e-01) && pt(a, 160, 0.9989472, -0.4954256e-02)
        @test isapprox(g.thickness, 0.121292; atol = 1.5e-6)
        gapof(b) = hypot(b.x[1] - b.x[end], b.y[1] - b.y[end])
        @test isapprox(gapof(a), 0.01; atol = 1.0e-7) && isapprox(gapof(set_te_gap(a, 0.004; blend = 0.3)), 0.004; atol = 1.0e-7)
        z = set_te_gap(g4, 0.0)                                  # closed: a sharp edge
        @test gapof(z) < 1.0e-9
        @test 0.0095 < gapof(set_te_gap(z, 0.01)) < 0.00999      # a sharp edge opens along a vector shorter than one, as in XFOIL
    end
    @testset "ADEG 2, TFAC 1.1 0.9, DERO, UNIT" begin
        a = scale_thickness_camber(rotate_airfoil(g4, 2.0); tfac = 1.1, cfac = 0.9, tol = xt)
        @test isapprox(chord_angle(a), -2.177; atol = 6.0e-4)
        a = normalize_airfoil(derotate_airfoil(a)); g = geometry_parameters(a; tol = xt)
        @test pt(a, 2, 0.9997840, 0.1482426e-02) && pt(a, 41, 0.5010464, 0.9179774e-01) && pt(a, 81, 0.3094990e-03, -0.3406172e-02)
        @test pt(a, 121, 0.4990224, -0.2462142e-01) && pt(a, 160, 0.9994449, -0.1392503e-02)
        @test isapprox(g.thickness, 0.132182; atol = 1.5e-6) && isapprox(g.camber, 0.034339; atol = 1.5e-6)
        @test abs(chord_angle(a)) < 1.0e-10 && abs(g.xle) < 1.0e-12 && abs(g.yle) < 1.0e-12 && isapprox(g.xte, 1.0; atol = 1.0e-12)
    end
    @testset "INTE with the NACA 0012, 0.3" begin
        a = interpolate_airfoils(g4, af, 0.3)
        @test pt(a, 2, 0.9997368, 0.1341877e-02) && pt(a, 41, 0.5016122, 0.8010332e-01) && pt(a, 81, 0.9303285e-04, -0.9339356e-03)
        @test pt(a, 121, 0.4985757, -0.2574668e-01) && pt(a, 160, 0.9994913, -0.1270287e-02)
        a0 = interpolate_airfoils(g4, af, 0.0)
        @test maximum(abs.(a0.x .- g4.x)) < 1.0e-12 && maximum(abs.(a0.y .- g4.y)) < 1.0e-12
    end
    @testset "the converged default against XFOIL's tolerance; simple properties" begin
        a = set_thickness_camber(g4; thickness = 0.10, camber = 0.03); ax = set_thickness_camber(g4; thickness = 0.10, camber = 0.03, tol = xt)
        d = max(maximum(abs.(a.x .- ax.x)), maximum(abs.(a.y .- ax.y)))
        @test 0.0 < d < 1.0e-4                                   # XFOIL's stopping tolerance leaves about 1e-5 chord at the nose
        t = thickness_camber(a)
        @test isapprox(t.thickness, 0.10; atol = 2.0e-5)
        @test 0.0290 < t.camber < 0.0310 && abs(t.camber - 0.03) > 1.0e-5     # scaled normal to the chord line, measured along y: as XFOIL, not exact
        @test_throws ArgumentError set_thickness_camber(af; camber = 0.02)       # no camber to scale
        m = scale_airfoil(g4, 1.0; yfactor = -1.0)
        @test m.x == reverse(g4.x) && m.y == -reverse(g4.y)
        s2 = scale_airfoil(g4, 2.0; origin = :te); gs = geometry_parameters(s2)
        @test isapprox(gs.chord, 2 * geometry_parameters(g4).chord; rtol = 1.0e-12) && isapprox(gs.xte, 1.0; atol = 1.0e-12)
        tr = translate_airfoil(g4, 0.1, -0.2)
        @test tr.x == g4.x .+ 0.1 && tr.y == g4.y .- 0.2
        @test isapprox(geometry_parameters(scale_thickness_camber(g4; tfac = 1.5)).area, 1.5 * geometry_parameters(g4).area; rtol = 2.0e-4)
    end
    @testset "derivatives through dual numbers" begin
        fdd(f, v; h = 1.0e-6) = (f(v + h) - f(v - h)) / (2h)
        for (f, v) in ((t -> set_thickness_camber(g4; thickness = t).y[40], 0.14), (c -> set_thickness_camber(g4; camber = c).y[120], 0.03),
                       (t -> set_highpoints(g4; xthickness = t).y[40], 0.35), (r -> scale_le_radius(g4, r; blend = 0.2).y[70], 1.3),
                       (gp -> set_te_gap(g4, gp; blend = 0.5).y[5], 0.004), (fr -> interpolate_airfoils(g4, af, fr).y[40], 0.3),
                       (t -> geometry_parameters(set_thickness_camber(g4; thickness = t)).area, 0.14),
                       (t -> bending_properties(set_thickness_camber(g4; thickness = t)).ixx, 0.14))
            @test isapprox(FD.derivative(f, v), fdd(f, v); rtol = 1.0e-6)
        end
    end
end

@testset "NACA 5-digit sections and repanelling (XFOIL's NACA and PANE / PPAR)" begin
    a = xfoil_naca5_airfoil(23012)
    @test length(a.x) == 160
    # XFOIL's saved section after NACA 23012: points 1, 40, 80, 120, 160. The points lie on XFOIL's outline to 1e-7 chord and
    # slide along it by up to 1e-5 (its panelling iteration stops at 1e-3 and runs in single precision).
    for (i, x, y) in ((1, 1.000000, 0.1260008e-2), (40, 0.3766452, 0.7258039e-1), (80, 0.5241841e-3, 0.4198318e-2), (120, 0.3580522, -0.4513283e-1), (160, 1.000000, -0.1260008e-2))
        @test isapprox(a.x[i], x; atol = 1.0e-5) && isapprox(a.y[i], y; atol = 2.0e-6)
    end
    g = geometry_parameters(a)
    @test isapprox(g.thickness, 0.12; atol = 2.0e-4) && isapprox(g.xcamber, 0.15; atol = 0.01)
    @test_throws ArgumentError xfoil_naca5_airfoil(26012)                   # not one of XFOIL's camber lines
    @test_throws ArgumentError xfoil_naca5_airfoil(4412)
    af = naca4_airfoil(4412); r = repanel_airfoil(af)
    @test length(r.x) == 160 && r.name == af.name
    # XFOIL: LOAD of the same section, PANE, SAVE
    for (i, x, y) in ((1, 1.000167, 0.1248947e-2), (40, 0.3908550, 0.9832627e-1), (80, 0.3707538e-3, 0.7708442e-2), (120, 0.3392270, -0.2066678e-1), (160, 0.9998335, -0.1248947e-2))
        @test isapprox(r.x[i], x; atol = 1.0e-5) && isapprox(r.y[i], y; atol = 2.0e-6)
    end
    r2 = repanel_airfoil(af; npan = 200, cterat = 0.3)
    @test length(r2.x) == 200
    t0 = thickness_camber(af); t2 = thickness_camber(r2)                   # the new points lie on the same outline
    @test isapprox(t2.thickness, t0.thickness; atol = 2.0e-5) && isapprox(t2.camber, t0.camber; atol = 2.0e-5)
    r3 = repanel_airfoil(af; ctrrat = 0.4, xsref1 = 0.3, xsref2 = 0.6)   # a refined stretch on the upper surface
    n0 = count(i -> r.y[i] > 0.02 && 0.3 < r.x[i] < 0.6, eachindex(r.x)); n3 = count(i -> r3.y[i] > 0.02 && 0.3 < r3.x[i] < 0.6, eachindex(r3.x))
    @test n3 > n0
end

@testset "Point commands (XFOIL's CADD, HALF, LINS, SCHECK and the point editing)" begin
    af = naca4_airfoil(4412); c41 = repanel_airfoil(af; npan = 41)
    # XFOIL: the 41-point section loaded, GDES, CADD 5 1 -0.1 1.1 (uniform spline parameter), SAVE: 63 points
    r = refine_corners(c41; atol = 5.0)
    @test r.added == 22 && length(r.airfoil.x) == 63
    for (i, x, y) in ((1, 1.000167, 0.1248900e-2), (20, 0.4903350e-1, 0.4686610e-1), (26, 0.1135280e-1, 0.2344410e-1), (31, 0.9135106e-3, 0.9317320e-2), (45, 0.3251395e-1, -0.2155597e-1))
        @test isapprox(r.airfoil.x[i], x; atol = 1.0e-6) && isapprox(r.airfoil.y[i], y; atol = 1.0e-6)
    end
    @test isapprox(corner_angles(r.airfoil).amax, 9.801; atol = 2.0e-3)                # XFOIL's line after CADD
    ra = refine_corners(c41; atol = 5.0, spline = :arclength)                          # CADD 5 2 -0.1 1.1
    @test ra.added == 22
    @test isapprox(ra.airfoil.x[31], 0.9739498e-3; atol = 1.0e-6) && isapprox(ra.airfoil.y[31], 0.9534953e-2; atol = 1.0e-6)
    @test isapprox(ra.airfoil.x[45], 0.3384187e-1; atol = 1.0e-6) && isapprox(ra.airfoil.y[45], -0.2186063e-1; atol = 1.0e-6)
    rd = refine_corners(c41)                                                           # CADD with XFOIL's default: half the largest angle
    @test rd.added == 10
    @test isapprox(rd.airfoil.x[20], 0.5755421e-2; atol = 1.0e-6) && isapprox(rd.airfoil.y[31], -0.1023828e-1; atol = 1.0e-6)
    @test refine_corners(c41; atol = 3.0, xlimits = (0.0, 0.3)).added == 29            # CADD 3 1 0.0 0.3
    @test refine_corners(c41; atol = 60.0).added == 0
    @test all(i -> r.airfoil.x[i] in c41.x, (1, 3, 63))                                 # the old points are kept
    @test_throws ArgumentError refine_corners(c41; spline = :cubic)
    h = halve_points(af)                                                                # XFOIL's HALF: 161 points -> 81
    @test length(h.x) == 81 && h.x == af.x[1:2:161] && h.y == af.y[1:2:161]
    h2 = halve_points(Airfoil("even", af.x[1:160], af.y[1:160]))                        # an even number: the last point is kept as well
    @test length(h2.x) == 81 && h2.x[end] == af.x[160] && h2.x[80] == af.x[159]
    # XFOIL: GDES, LINS 0 0.8 1 1.3 on the same section
    l = scale_y_linear(af, 0.0, 0.8, 1.0, 1.3)
    @test l.x == af.x
    for (i, y) in ((1, 0.1623735e-2), (20, 0.4214944e-1), (31, 0.7795293e-1), (45, 0.9817407e-1), (100, -0.2517007e-1))
        @test isapprox(l.y[i], y; atol = 1.0e-7)
    end
    @test scale_y_linear(af, 0.0, 1.0, 1.0, 1.0).y ≈ af.y
    @test_throws ArgumentError scale_y_linear(af, 0.5, 1.0, 0.5, 2.0)
    # a splinter segment (a hundredth of its neighbours) is replaced by its midpoint; nothing else moves
    xs = vcat(af.x[1:40], af.x[40] + 0.01 * (af.x[41] - af.x[40]), af.x[41:end]); ys = vcat(af.y[1:40], af.y[40] + 0.01 * (af.y[41] - af.y[40]), af.y[41:end])
    q = remove_short_segments(Airfoil("splinter", xs, ys))
    @test q.removed == 1 && length(q.airfoil.x) == 161 && q.airfoil.x[41:end] == af.x[41:end] && q.airfoil.x[1:39] == af.x[1:39]
    @test isapprox(q.airfoil.x[40], af.x[40] + 0.005 * (af.x[41] - af.x[40]); atol = 1.0e-14)
    @test remove_short_segments(af).removed == 0
    @test_throws ArgumentError remove_short_segments(af; stol = 0.5)
    a1 = add_point(af, 50, 0.3, 0.1)
    @test length(a1.x) == 162 && a1.x[50] == 0.3 && a1.y[50] == 0.1 && a1.x[51] == af.x[50] && a1.x[49] == af.x[49]
    @test delete_point(a1, 50).x == af.x && delete_point(a1, 50).y == af.y
    m = move_point(af, 50, 0.3, 0.1)
    @test length(m.x) == 161 && m.x[50] == 0.3 && m.y[50] == 0.1 && m.x[51] == af.x[51]
    @test_throws ArgumentError add_point(af, 1, 0.0, 0.0)
    @test_throws ArgumentError delete_point(af, 200)
    @testset "derivatives through dual numbers" begin
        fdd(f, v; h = 1.0e-6) = (f(v + h) - f(v - h)) / (2h)
        for (f, v) in ((t -> scale_y_linear(af, 0.0, 1.0, 1.0, t).y[45], 0.7), (t -> scale_y_linear(set_thickness_camber(af; thickness = t), 0.0, 1.0, 1.0, 0.6).y[45], 0.14),
                       (t -> refine_corners(set_thickness_camber(c41; thickness = t); atol = 5.0).airfoil.y[20], 0.12),
                       (t -> halve_points(set_thickness_camber(af; thickness = t)).y[20], 0.14))
            @test isapprox(FD.derivative(f, v), fdd(f, v); rtol = 1.0e-6)
        end
    end
end

@testset "Full-inverse design (XFOIL's MDES)" begin
    # Reference numbers: the XFOIL executable on the same section (its own 160 points), MDES, the commands named, DUMP, PCOP,
    # SAVE: point (index, x, y) of the saved 257-point section and mapping coefficients (n, real, imaginary). XFOIL works in
    # single precision and prints six or seven digits.
    af = naca4_airfoil(4412)
    near(a, ref; tol = 1.0e-5) = all(isapprox(a.x[i], x; atol = tol) && isapprox(a.y[i], y; atol = tol) for (i, x, y) in ref)
    cnear(m, ref; tol = 3.0e-5) = all(abs(m.cn[k + 1] - complex(re, im)) < tol for (k, re, im) in ref)
    m = full_inverse(af)                                                               # MDES
    @test m.converged && abs(m.passes - 11) <= 1                                       # XFOIL: 11 passes
    @test isapprox(m.cl, 0.5177; atol = 6.0e-5) && isapprox(m.te_angle, 15.837; atol = 2.0e-3)
    @test isapprox(real(m.te_gap), 0.0003; atol = 6.0e-5) && isapprox(imag(m.te_gap), 0.0025; atol = 6.0e-5)
    @test length(m.s) == 257 && m.s[1] == 0 && m.s[end] == 1 && m.q[2] > 0 && m.q[end - 1] < 0
    a = inverse_airfoil!(m)                                                            # EXEC: the section again
    @test length(a.x) == 257 && m.converged
    @test near(a, ((1, 1.0001670, 0.0012489), (40, 0.7766055, 0.0533834), (100, 0.1467759, 0.0781668), (129, 0.0040931, 0.0152873), (180, 0.2717818, -0.0239928), (257, 0.9998332, -0.0012490)))
    @test cnear(m, ((1, 0.910574, 0.000084), (2, -0.340572, -0.109193), (3, 0.168161, 0.099219), (10, 0.003510, -0.014297)))
    g0 = geometry_parameters(af); g = geometry_parameters(a)
    @test isapprox(g.thickness, g0.thickness; atol = 3.0e-4) && isapprox(g.camber, g0.camber; atol = 3.0e-4)
    m = full_inverse(af); set_inverse_te!(m; gap = (0.0, 0.01)); a = inverse_airfoil!(m)   # TGAP 0 0.01, EXEC
    @test isapprox(a.x[1] - a.x[end], 0.0; atol = 1.0e-5) && isapprox(a.y[1] - a.y[end], 0.01; atol = 1.0e-5)
    @test near(a, ((1, 1.0000000, 0.0050000), (40, 0.7771490, 0.0565267), (100, 0.1472162, 0.0787729), (129, 0.0041116, 0.0153459), (180, 0.2726147, -0.0249365), (257, 0.9999998, -0.0050000)))
    m = full_inverse(af); set_inverse_te!(m; angle = 8.0); a = inverse_airfoil!(m)     # TANG 8 0, EXEC
    @test near(a, ((1, 1.0001670, 0.0012489), (40, 0.7754102, 0.0461270), (100, 0.1442049, 0.0755297), (129, 0.0039593, 0.0149522), (180, 0.2689286, -0.0195144), (257, 0.9998335, -0.0012489)))
    @test geometry_parameters(a).thickness < g0.thickness - 0.005
    m = full_inverse(af); filter_inverse_speed!(m)                                     # FILT
    @test isapprox(m.cl, 0.517643; atol = 5.0e-5)                                      # XFOIL's Qspec line
    a = inverse_airfoil!(m)
    @test near(a, ((1, 1.0001660, 0.0012490), (40, 0.7765647, 0.0533952), (100, 0.1466969, 0.0782067), (129, 0.0040747, 0.0153048), (180, 0.2717198, -0.0240852), (257, 0.9998336, -0.0012490)))
    m = full_inverse(af); symmetric_inverse_speed!(m); a = inverse_airfoil!(m)         # SYMM, EXEC
    @test near(a, ((1, 1.0001670, 0.0012489), (40, 0.7594154, 0.0314932), (100, 0.1009344, 0.0585657), (129, -0.0003000, 0.0030991), (180, 0.3063406, -0.0620979), (257, 0.9998335, -0.0012489)))
    @test abs(geometry_parameters(a).camber) < 1.0e-4
    m = full_inverse(af); perturb_inverse_coefficient!(m, 3, 0.01 + 0.0im); a = inverse_airfoil!(m)   # PERT 3 0.01 0
    @test near(a, ((1, 1.0001660, 0.0012490), (40, 0.7775241, 0.0548794), (100, 0.1468057, 0.0765847), (129, 0.0040210, 0.0151067), (180, 0.2738198, -0.0229430), (257, 0.9998335, -0.0012490)))
    @test cnear(m, ((1, 0.910574, 0.000084), (2, -0.340571, -0.109193), (3, 0.178161, 0.099219), (4, -0.088290, -0.085181)))
    m = full_inverse(af); set_inverse_alpha!(m; alpha = 4.0); filter_inverse_speed!(m)  # AQ 4, FILT
    @test isapprox(m.cl, 0.998696; atol = 5.0e-5) && !m.hold_cl
    m = full_inverse(af; alpha = 3.0); set_inverse_alpha!(m; cl = 0.8); filter_inverse_speed!(m)   # CQ 0.8, FILT: the lift is held
    @test m.hold_cl && isapprox(m.cl, 0.8; atol = 1.0e-6) && isapprox(rad2deg(m.alpha), 2.3441; atol = 2.0e-4)
    r = inverse_speed(m; alpha = 3.0)
    @test isapprox(r.alpha, 3.0; atol = 1.0e-12) && r.cl > 0.85 && isapprox(rad2deg(m.alpha), 2.3441; atol = 2.0e-4)
    # a new speed (READ): the upper surface 5 % faster around a quarter of the outline, at 2 degrees
    m = full_inverse(af; alpha = 2.0); q0 = copy(m.q); cl0 = m.cl
    @test isapprox(cl0, 0.7586; atol = 6.0e-5)
    qa = [q0[i] * (1 + (q0[i] > 0 ? 0.05 * exp(-((m.s[i] - 0.25) / 0.08)^2) : 0.0)) for i in eachindex(q0)]
    set_inverse_speed!(m, qa); a = inverse_airfoil!(m)
    @test near(a, ((1, 1.0001660, 0.0012489), (40, 0.7739429, 0.0550058), (100, 0.1486570, 0.0790289), (129, 0.0041907, 0.0154423), (180, 0.2718344, -0.0252941), (257, 0.9998336, -0.0012489)))
    @test cnear(m, ((1, 0.910578, 0.000082), (2, -0.331906, -0.108932), (3, 0.167844, 0.106527), (10, 0.003960, -0.014298)))
    @test m.cl > cl0 + 0.003                                                           # more lift, as asked
    i = argmax(qa .- q0)
    @test 0.6 < (m.q[i] - q0[i]) / (qa[i] - q0[i]) < 0.8                               # the section delivers 70 % of the asked peak
    rp = solve_inviscid_case(a, 2.0; repanel = false)                                  # the panel solution agrees with the session
    @test isapprox(rp.cl, m.cl; rtol = 0.01)
    @test maximum(abs.(rp.qnode[5:(end - 4)] .- m.q[5:(end - 4)])) < 0.03
    @test_throws ArgumentError set_inverse_speed!(m, qa[1:(end - 1)])
    @test_throws ArgumentError set_inverse_speed!(m, abs.(qa))
    @test_throws ArgumentError set_inverse_alpha!(m)
    @test_throws ArgumentError inverse_speed(m; alpha = 1.0, cl = 0.5)
    @test_throws ArgumentError perturb_inverse_coefficient!(m, 0, 0.01)
    @test_throws ArgumentError full_inverse(af; nc = 256)
end

@testset "Mixed-inverse design (XFOIL's QDES)" begin
    # Reference numbers: the XFOIL executable on the same section (the same 161 nodes) at 2 degrees: OPER, ALFA, QDES, the target
    # segment marked by node numbers, the prescribed speed read from a file, the commands named, then the nodes (index, x, y) and
    # the four free parameters dumped. XFOIL works in single precision, which this design amplifies: nodes agree to a few 1e-6,
    # free parameters to about 1e-4; with the end constraints (CPXX) to a few 1e-5 and 1e-3.
    af = naca4_airfoil(4412)
    bump(q, i1, i2, a) = [i1 <= i <= i2 ? q[i] * (1 + a * sin(pi * (i - i1) / (i2 - i1))^2) : q[i] for i in eachindex(q)]
    ramp(q, i1, i2, a) = [i1 <= i <= i2 ? q[i] * (1 + a * (i - i1) / (i2 - i1)) : q[i] for i in eachindex(q)]
    wiggle(q, i1, i2, a) = [i1 <= i <= i2 ? q[i] * (1 + a * (isodd(i) ? -1 : 1) * sin(pi * (i - i1) / (i2 - i1))^2) : q[i] for i in eachindex(q)]
    near(m, ref; tol = 2.0e-5) = all(isapprox(m.x[i], x; atol = tol) && isapprox(m.y[i], y; atol = tol) for (i, x, y) in ref)
    dnear(m, ref; tol = 5.0e-4) = all(isapprox(m.qdof[k], ref[k]; atol = tol) for k in 1:4)
    session(i1, i2; kw...) = (let s = mixed_inverse(af; alpha = 2.0, kw...); set_mixed_segment!(s, i1, i2); s; end)
    m = session(20, 50); x0 = copy(m.x); y0 = copy(m.y); q0 = mixed_speed(m).q
    @test length(m.x) == 161 && isapprox(m.cl, 0.7623; atol = 1.0e-4) && m.marked && !m.converged
    @test q0 == mixed_speed(m).q_current && q0[2] > 0 && q0[end - 1] < 0
    mixed_airfoil!(m)                                                                  # QDES, EXEC with the section's own speed
    @test m.converged && m.iterations == 1 && maximum(hypot.(m.x .- x0, m.y .- y0)) < 1.0e-12 && maximum(abs, m.qdof) < 1.0e-10
    m = session(20, 50); set_mixed_speed!(m, bump(q0, 20, 50, 0.03)); a = mixed_airfoil!(m)   # upper surface 3 % faster, EXEC 10
    @test a isa Airfoil && a.x == m.x && m.converged && m.iterations <= 4
    @test near(m, ((22, 0.8415554, 0.0403939), (28, 0.7470737, 0.0606333), (35, 0.6192641, 0.0820842), (42, 0.4814778, 0.0952622), (48, 0.3632249, 0.0990424)))
    @test dnear(m, (-0.01406, -0.01220, 0.00000, 0.00000))
    @test m.x[1:20] == x0[1:20] && m.x[50:end] == x0[50:end] && m.y[1:20] == y0[1:20]   # nodes outside the segment and its ends stay
    @test 2.5e-3 < maximum(hypot.(m.x .- x0, m.y .- y0)) < 3.5e-3 && m.cl > 0.7623 + 0.005
    r = mixed_speed(m)                                                                 # delivered = prescribed plus the free parameters
    fs = (m.sspec[20:50] .- m.sspec[20]) ./ (m.sspec[50] - m.sspec[20])
    @test maximum(abs.(r.q_current[21:49] .- (r.q[21:49] .+ m.qdof[1] .* (1 .- fs[2:30]) .+ m.qdof[2] .* fs[2:30]))) < 1.0e-6
    rp = solve_inviscid_case(a, 2.0; repanel = false)                                  # the panel solution of the new section
    @test maximum(abs.(rp.qnode[21:49] .- r.q_current[21:49])) < 2.0e-3 && isapprox(rp.cl, m.cl; atol = 2.0e-3)
    restore_mixed_airfoil!(m)                                                          # REST
    @test m.x == x0 && m.y == y0 && all(iszero, m.qdof) && isapprox(m.cl, 0.7623; atol = 1.0e-4)
    @test_throws ArgumentError restore_mixed_airfoil!(session(20, 50))
    m = session(20, 50); set_mixed_speed!(m, bump(q0, 20, 50, 0.03)); mixed_airfoil!(m; iterations = 1)   # EXEC 1, EXEC 10
    @test !m.converged && m.iterations == 1 && isapprox(m.history[1].dn, 3.20e-3; atol = 2.0e-5)   # XFOIL prints dNmax = 0.320E-02
    mixed_airfoil!(m)
    @test m.converged && near(m, ((22, 0.8415552, 0.0403934), (28, 0.7470737, 0.0606336), (35, 0.6192642, 0.0820842), (42, 0.4814779, 0.0952625), (48, 0.3632249, 0.0990423)))
    m = session(100, 140); set_mixed_speed!(m, bump(q0, 100, 140, -0.04)); mixed_airfoil!(m)   # lower surface
    @test m.converged && near(m, ((104, 0.1963499, -0.0269101), (112, 0.3289665, -0.0178632), (120, 0.4791899, -0.0097013), (128, 0.6333702, -0.0053055), (136, 0.7753738, -0.0038373)))
    @test dnear(m, (-0.01358, -0.01230, 0.00000, 0.00000))
    m = session(25, 60); set_mixed_speed!(m, ramp(q0, 25, 60, 0.03)); mixed_airfoil!(m)   # a step at the far end: the parameters absorb it
    @test m.converged && near(m, ((28, 0.7467630, 0.0589069), (35, 0.6188363, 0.0788588), (42, 0.4813243, 0.0932449), (50, 0.3247592, 0.0983729), (57, 0.2005420, 0.0880214)))
    @test dnear(m, (0.00076, -0.04138, 0.00000, 0.00000)) && abs(m.qdof[2]) > 0.03
    m = session(20, 50; cpxx = true); set_mixed_speed!(m, bump(q0, 20, 50, 0.03)); mixed_airfoil!(m)   # CPXX: the end constraints
    @test m.converged && near(m, ((22, 0.8415270, 0.0402620), (28, 0.7469485, 0.0599364), (35, 0.6191342, 0.0811042), (42, 0.4814253, 0.0945745), (48, 0.3632239, 0.0989041)); tol = 1.5e-4)
    @test dnear(m, (-0.02582, -0.01769, 0.01939, 0.01184); tol = 4.0e-3) && abs(m.qdof[3]) > 0.01 && abs(m.qdof[4]) > 0.005
    m = session(1, 40); set_mixed_speed!(m, bump(q0, 1, 40, 0.03)); mixed_airfoil!(m)   # from the (blunt) trailing-edge node
    @test m.converged && near(m, ((3, 0.9986592, 0.0016905), (10, 0.9699529, 0.0101122), (20, 0.8695822, 0.0364153), (30, 0.7120411, 0.0665677), (38, 0.5605049, 0.0861602))) && m.x[1] == x0[1]
    @test dnear(m, (-0.01353, -0.00408, 0.00000, 0.00000))
    m = session(20, 50; mach = 0.5); qm = mixed_speed(m).q                             # MACH 0.5
    @test isapprox(m.cl, 0.9236; atol = 2.0e-4) && maximum(qm) > maximum(q0)
    set_mixed_speed!(m, bump(qm, 20, 50, 0.03)); @test maximum(abs.(mixed_speed(m).q .- bump(qm, 20, 50, 0.03))) < 1.0e-12
    mixed_airfoil!(m)
    @test m.converged && near(m, ((22, 0.8415478, 0.0403586), (28, 0.7470146, 0.0603044), (35, 0.6191792, 0.0814433), (42, 0.4814472, 0.0948604), (48, 0.3632246, 0.0989944)))
    @test dnear(m, (-0.01133, -0.00950, 0.00000, 0.00000))
    qw = wiggle(q0, 20, 50, 0.01); m = session(20, 50); set_mixed_speed!(m, qw); smooth_mixed_speed!(m)   # SMOO (XFOIL's default: slopes matched)
    @test all(isapprox(m.qspec[i], v; atol = 2.0e-6) for (i, v) in ((21, 1.098709), (22, 1.110090), (30, 1.198463), (35, 1.227818), (48, 1.372655), (49, 1.380532)))
    @test m.qspec[20] == q0[20] && m.qspec[50] == q0[50] && 0.8 < maximum(abs.(m.qspec .- q0)) / maximum(abs.(qw .- q0)) < 0.9   # a short smoothing length
    m2 = session(20, 50); set_mixed_speed!(m2, qw); smooth_mixed_speed!(m2; slope = false)   # SLOP, SMOO
    @test all(isapprox(m2.qspec[i], v; atol = 2.0e-6) for (i, v) in ((21, 1.098744), (22, 1.110092), (30, 1.198463), (35, 1.227818), (48, 1.372656), (49, 1.380554)))
    @test 1.0e-5 < maximum(abs.(m2.qspec .- m.qspec)) < 1.0e-4 && m2.qspec[25:45] != m.qspec[25:45]
    mixed_airfoil!(m); @test m.converged && maximum(hypot.(m.x .- x0, m.y .- y0)) < 1.0e-4
    reset_mixed_speed!(m)                                                              # QSET: the current speed, the parameters zeroed
    @test all(iszero, m.qdof) && mixed_speed(m).q == mixed_speed(m).q_current
    b = naca4_airfoil(12); m = mixed_inverse(b; alpha = 3.0); set_mixed_segment!(m, 55, 15); qb = mixed_speed(m).q   # NACA 0012, ends given backwards
    @test (m.i1, m.i2) == (15, 55)
    set_mixed_speed!(m, bump(qb, 15, 55, -0.03)); mixed_airfoil!(m)
    @test m.converged && near(m, ((17, 0.9044930, 0.0137907), (25, 0.7936929, 0.0250870), (35, 0.6163937, 0.0403614), (45, 0.4216928, 0.0550865), (53, 0.2730067, 0.0596963)))
    @test dnear(m, (0.01276, 0.01042, 0.00000, 0.00000))
    # refusals; a segment that starts at the trailing-edge node of a sharp section diverges (in XFOIL too): the section is put back
    m = mixed_inverse(af; alpha = 2.0)
    @test_throws ArgumentError mixed_airfoil!(m)
    @test_throws ArgumentError set_mixed_segment!(m, 20, 21)
    @test_throws ArgumentError set_mixed_segment!(m, 0, 30)
    @test_throws ArgumentError set_mixed_speed!(m, q0[1:(end - 1)])
    @test_throws ArgumentError mixed_inverse(af; mach = 1.0)
    set_mixed_segment!(m, 60, 100)
    @test_throws ArgumentError mixed_airfoil!(m)                                       # the stagnation point lies inside
    sh = set_te_gap(af, 0.0); m = mixed_inverse(sh; alpha = 2.0); set_mixed_segment!(m, 1, 40); xs = copy(m.x); gs = copy(m.gam)
    set_mixed_speed!(m, bump(mixed_speed(m).q, 1, 40, 0.02))
    @test_throws ErrorException mixed_airfoil!(m)
    @test m.x == xs && m.gam == gs && all(iszero, m.qdof) && !m.converged
    set_mixed_segment!(m, 2, 40); set_mixed_speed!(m, bump(mixed_speed(m).q, 2, 40, 0.02)); mixed_airfoil!(m)
    @test m.converged && m.x[1] == xs[1] && maximum(abs.(m.x .- xs)) > 1.0e-4
end

# (25 Dec 2026) the continuation audit preferred a converged state that loses momentum in the wake (C_D 0.0019) to the right one.
@testset "The velocities on the panels give the reported lift and moment" begin
    for (name, alpha) in (("2412", 0.0), ("2412", 8.0), ("2412", 14.0), ("0012", -10.0))                              # the coupled solve moves the stagnation point: 2 panels at 14 degrees
        r = solve_coupled_case_viscal(naca4_airfoil(parse(Int, name)), alpha; reynolds=3e6, ncrit=9.0)
        cl, cm = JXfoil._force_coefficients_from_cp(r.inviscid, alpha, 1 .- JXfoil._panel_ue_from_surfaces(r.inviscid, r.upper, r.lower).^2)
        @test r.provenance.converged && abs(cl - r.cl) < 1e-6 && abs(cm - r.cm_c4) < 1e-6
    end
end

@testset "A converged state must keep its momentum in the wake" begin
    r = solve_coupled_case(naca4_airfoil(2412), -2.0; reynolds = 3.0e6, ncrit = 9.0, model = XF)
    @test r.provenance.converged
    @test isapprox(r.cd, 0.00572; atol = 2.0e-5) && isapprox(r.cl, 0.0207; atol = 2.0e-4)      # XFOIL on the same section, from cold and in sequence
    @test isapprox(r.top_xtr, 0.6581; atol = 1.0e-3) && isapprox(r.bot_xtr, 0.2010; atol = 2.0e-3)
    @test JXfoil._wake_keeps_momentum(r) && !JXfoil._wake_keeps_momentum((upper = r.upper, lower = r.lower, cd = 0.0019))
end

# (28 Dec 2026) Which answer the coupled equations give: the full climb from zero runs only where two quick solves disagree.
@testset "The check of the answer (the keyword check)" begin
    kw = (reynolds = 3e6, ncrit = 9.0)
    for (section, alpha) in ((12, 4.0), (12, 14.0), (4412, 7.0), (4412, 14.0))
        s = naca4_airfoil(section); r = solve_coupled_case_viscal(s, alpha; kw...); f = solve_coupled_case_viscal(s, alpha; check = :always, kw...)
        @test r.provenance.converged && isapprox(r.cl, f.cl; atol = 1.0e-3) && isapprox(r.cd, f.cd; rtol = 0.01)
    end
    s = naca4_airfoil(4412); p = solve_coupled_polar_viscal(s, 4.0:1.0:10.0; kw...)
    @test all(r -> r.provenance.converged, p)
    @test all(r -> isapprox(r.cl, solve_coupled_case_viscal(s, r.alpha_deg; kw...).cl; atol = 1.0e-3), p)      # a polar and single solves agree
    near = solve_coupled_case_viscal(s, 6.0; check = :never, kw...)
    q = JXfoil._solve_viscal_from_neighbour(near, s, 7.0; repanel = true, model = BLModelParams(), flow = nothing, viscal_tol = 1.0e-4, xfoil_load_normalize_digits = nothing, kw...)
    @test q.provenance.converged && q.coupling_iterations <= 15 && isapprox(q.cl, p[4].cl; atol = 1.0e-3)                            # the second start is close to its answer
    @test_throws ArgumentError solve_coupled_case_viscal(s, 4.0; check = :sometimes, kw...)
    # DU 97-like trouble on a NACA section: where the solve from rest leaves the curve, the walk in small steps brings the answer back onto it
    s = naca4_airfoil(4415); a = [solve_coupled_case_viscal(s, x; kw...) for x in (13.0, 14.0, 15.0)]; w = JXfoil._solve_viscal_walk(a[1], s, 14.0; repanel = true, model = BLModelParams(), flow = nothing, viscal_tol = 1.0e-4, xfoil_load_normalize_digits = nothing, kw...)
    @test all(r -> r.provenance.converged, a) && abs(a[2].cl - (a[1].cl + a[3].cl) / 2) < 0.02 && isapprox(w.cl, a[2].cl; atol = 1.0e-3)
    # past the stall: the second solve ends in an impossible answer (lift 2.42, drag 0.007), the full check refuses it, and so must the default
    s = naca4_airfoil(9); k9 = (reynolds = 6e6, ncrit = 9.0, model = XF); near = nothing
    for alpha in 0.0:20.0
        q = solve_coupled_case_viscal(s, alpha; continuation_seed = near, check = :never, k9...); q.provenance.converged && (near = q)
    end
    q = solve_coupled_case_viscal(s, 21.0; continuation_seed = near, k9...)
    @printf("NACA 0009, 21 deg from 20: C_L %.4f  C_D %.5f  converged %s\n", q.cl, q.cd, q.provenance.converged)
    @test !(q.provenance.converged && q.cd < 0.05)
end

# (2 Jan 2027) Closed trailing edge: XFOIL leaves the wake's sources out of the equation for the corner of the edge, and the lift with friction comes out too low. Counted (edge_wake, the default with RFOIL's equations)
# the lift is close to that of small openings. The figures of XFOIL 6.97 are from its own program, the same outline, PANE, 4 degrees, strips at 0.05.
@testset "Closed trailing edge with friction (edge_wake)" begin
    f0 = xfoil_naca4_airfoil(15; npan = 400); nose = argmin(f0.x); own = f0.y[1] - f0.y[end]
    edge(gap) = Airfoil("NACA 0015, gap $gap", f0.x, [y + (k < nose ? 0.5 : k > nose ? -0.5 : 0.0) * (gap - own) * x for (k, (x, y)) in enumerate(zip(f0.x, f0.y))])
    kw = (reynolds = 3e6, ncrit = 9.0, xtr_top = 0.05, xtr_bot = 0.05); lift(gap; np = 160, model = BLModelParams()) = (r = solve_coupled_case_viscal(repanel_airfoil(edge(gap); npan = np), 4.0; model, repanel = false, kw...); r.provenance.converged ? r.cl : NaN)
    c, d, o = lift(0.0), lift(0.0; np = 320), lift(2.0e-4); x = BLModelParams(equations = :xfoil); cx, ox = lift(0.0; model = x), lift(2.0e-4; model = x)
    @printf("closed edge: lift %.5f (160 panels), %.5f (320), gap 0.0002 %.5f; XFOIL's equations %.5f and %.5f, XFOIL 0.4218 and 0.4419\n", c, d, o, cx, ox)
    @test isapprox(c, o; rtol = 0.01) && isapprox(c, d; rtol = 0.005)
    f1 = xfoil_naca5_airfoil(23021; npan = 400); tip = argmin(f1.x); gap1 = f1.y[1] - f1.y[end]                        # a thick section: it also sees a term of the wrong size (80 or 120 %)
    thick(gap) = (r = solve_coupled_case_viscal(repanel_airfoil(Airfoil("NACA 23021, gap $gap", f1.x, [y + (k < tip ? 0.5 : k > tip ? -0.5 : 0.0) * (gap - gap1) * x for (k, (x, y)) in enumerate(zip(f1.x, f1.y))]); npan = 160), 6.0; repanel = false, kw...); r.provenance.converged ? r.cl : NaN)
    t = thick(0.0), thick(2.0e-4); @printf("closed edge, NACA 23021 at 6 degrees: lift %.5f, gap 0.0002 %.5f\n", t...); @test isapprox(t...; rtol = 0.01)
    @test isapprox(cx, 0.4218; atol = 0.002) && isapprox(ox, 0.4419; atol = 0.002)                                   # XFOIL's own behaviour stays with its equations
    @test lift(2.0e-4; model = BLModelParams(edge_wake = false)) == o && lift(0.0; model = BLModelParams(edge_wake = false)) < 0.98o      # an open edge does not see the setting
    p = repanel_airfoil(edge(0.0); npan = 160); q = solve_coupled_case_viscal(p, 4.0; repanel = false, kw...); m = length(p.x)
    half = [(k < argmin(p.x) ? 1 : -1) * 0.1 * sin(pi * clamp(p.x[k], 0, 1)) for k in 1:m]; move(t) = solve_coupled_case_viscal(Airfoil("moved", p.x, p.y .+ t .* half), 4.0; repanel = false, viscal_tol = 1e-6, kw...).cl
    g = viscal_derivatives(dual_airfoil(p, zeros(m, 1), reshape(half, m, 1)), 4.0, q; reynolds = 3e6, ncrit = 9.0, xtr_top = 0.05, xtr_bot = 0.05); D = [(move(t) - move(-t)) / 2t for t in (0.02, 0.01)]
    @printf("closed edge: dC_L by thickness dual %.5f, differences %.5f %.5f\n", jx_gradient(g.cl)[1], D...)
    @test g.converged && isapprox(jx_gradient(g.cl)[1], D[2]; rtol = 0.02, atol = 2e-3)
end

# (28 Dec 2026) RFOIL's constants, its shear-lag law and the drag correction are the default; XFOIL's equations by name.
@testset "The boundary-layer equations (the keyword equations of BLModelParams)" begin
    x = BLModelParams(equations = :xfoil); r = BLModelParams()
    @test r == BLModelParams(equations = :rfoil) && !x.lag_with_shape && !x.wake_drag && r.lag_with_shape && r.wake_drag && !x.edge_wake && r.edge_wake
    @test_throws ArgumentError BLModelParams(equations = :other)
    for h in (1.3, 2.0, 3.5, 6.0); d = 1.0e-5; @test isapprox(JXfoil._lag_k_hk(h, r), (JXfoil._lag_k(h + d, r) - JXfoil._lag_k(h - d, r)) / 2d; atol = 1.0e-7); end
    @test Float32(x.gacon) == 6.7f0 && Float32(x.gbcon) == 0.75f0 && JXfoil._lag_k(2.0, x) == 5.6f0 && JXfoil._lag_k_hk(2.0, x) == 0.0
    s = naca4_airfoil(4421); kw = (reynolds = 3e6, ncrit = 9.0)
    a = solve_coupled_case_viscal(s, 14.0; model = x, kw...); b = solve_coupled_case_viscal(s, 14.0; model = r, kw...)
    @test a.provenance.converged && b.provenance.converged && b.cl < a.cl - 0.03                                  # less lift near the stall of a thick section
    c = solve_coupled_case_viscal(af, 2.0; model = x, kw...); d = solve_coupled_case_viscal(af, 2.0; model = r, kw...)
    @test isapprox(c.cl, d.cl; rtol = 0.01) && 1.02 < d.cd / c.cd < 1.20                                           # attached flow: the same lift, more drag
    m = (reynolds = 3e6, ncrit = 9.0, model = r); e = solve_coupled_case_viscal(af, 4.0; m...)
    g = viscal_derivatives(dual_airfoil(af, zeros(n, 1), reshape(camber, n, 1); extra = 1), dual_scalar(4.0, 2, 2), e; deriv_tol = 1e-4, m...)
    hs = collect(range(-0.02, 0.02; length = 5)); R = [solve_coupled_case_viscal(af, 4.0 + h; m...) for h in hs]
    slope(v) = (hcat(ones(5), hs) \ v)[2]
    @printf("RFOIL's equations: dC_L/dalpha dual %.6f, scan %.6f\n", jx_gradient(g.cl)[2], slope([q.cl for q in R]))
    @test g.converged && isapprox(jx_gradient(g.cl)[2], slope([q.cl for q in R]); rtol = 0.005)
end

# Last on purpose: the two methods in the next set switch the package to double precision for the rest of the process; the sets behind it need that.
@testset "inviscid derivatives against central differences (verification precision)" begin
    JXfoil._ptype(::Type{Float32}, ::Type{<:Real}) = Float64
    JXfoil._ptype(::Type{Float32}, ::Type{FD.Dual{Tg,V,N}}) where {Tg,V,N} = FD.Dual{Tg,Float64,N}
    for repanel in (false, true), (dx, dy) in ((zeros(n), af.y), (zeros(n), camber), (0.01 .* sin.(pi .* clamp.(af.x, 0, 1)) .^ 2, zeros(n)))
        r = solve_inviscid_case(dual_airfoil(af, reshape(dx, n, 1), reshape(dy, n, 1)), 5.0; repanel = repanel)
        f(h) = solve_inviscid_case(Airfoil(af.name, af.x .+ h .* dx, af.y .+ h .* dy), 5.0; repanel = repanel)
        h = 1e-4; p = f(h); m = f(-h)
        @test isapprox(jx_gradient(r.cl)[1], (p.cl - m.cl) / (2h); rtol = 1e-5, atol = 1e-9)
        @test isapprox(jx_gradient(r.cm_c4)[1], (p.cm_c4 - m.cm_c4) / (2h); rtol = 1e-5, atol = 1e-9)
    end
end

@testset "inviscid derivatives with a Mach number (verification precision)" begin
    # the Float64 inviscid path of the testset above is still in force here
    for m in (0.5, 0.7), (dx, dy) in ((zeros(n), camber), (0.01 .* sin.(pi .* clamp.(af.x, 0, 1)) .^ 2, zeros(n)))
        r = solve_inviscid_case(dual_airfoil(af, reshape(dx, n, 1), reshape(dy, n, 1); extra = 1), dual_scalar(3.0, 2, 2); mach = m)
        f(h, a = 3.0) = solve_inviscid_case(Airfoil(af.name, af.x .+ h .* dx, af.y .+ h .* dy), a; mach = m)
        h = 1e-4; p = f(h); q = f(-h)
        @test jx_value(r.cl) === f(0.0).cl
        @test isapprox(jx_gradient(r.cl)[1], (p.cl - q.cl) / (2h); rtol = 1e-5, atol = 1e-9)
        @test isapprox(jx_gradient(r.cm_c4)[1], (p.cm_c4 - q.cm_c4) / (2h); rtol = 1e-5, atol = 1e-9)
        @test isapprox(jx_gradient(r.cl)[2], (f(0.0, 3.0 + h).cl - f(0.0, 3.0 - h).cl) / (2h); rtol = 1e-5, atol = 1e-9)
    end
end

@testset "derivatives of the inviscid hinge moment (verification precision)" begin
    # derivatives of the inviscid hinge moment (shape and incidence) against central differences
    for rule in (:xfoil, :surface)
        g = hinge_moment(solve_inviscid_case(dual_airfoil(af, zeros(n, 1), reshape(camber, n, 1); extra = 1), dual_scalar(3.0, 2, 2)), 0.7; y = 0.0, rule = rule)
        f(hh, a = 3.0) = hinge_moment(solve_inviscid_case(Airfoil(af.name, af.x, af.y .+ hh .* camber), a), 0.7; y = 0.0, rule = rule)
        e = 1e-4
        @test jx_value(g.moment) === f(0.0).moment
        @test isapprox(jx_gradient(g.moment)[1], (f(e).moment - f(-e).moment) / (2e); rtol = 1e-4, atol = 1e-8)
        @test isapprox(jx_gradient(g.moment)[2], (f(0.0, 3.0 + e).moment - f(0.0, 3.0 - e).moment) / (2e); rtol = 1e-4, atol = 1e-8)
        @test isapprox(jx_gradient(g.fy)[1], (f(e).fy - f(-e).fy) / (2e); rtol = 1e-4, atol = 1e-8)
    end
end

# (2 Jan 2027) viscal_derivatives solves again from the given answer. Here those restarts do not find it, and the function starts from rest; before, it had no derivative for this point.
# Reference: a copy of JXfoil wholly in double precision, where thickness, a bump and incidence also agree with central differences. And a state whose transition is put one station off must be seen.
@testset "viscous derivatives where the restart fails; transition where the state has it" begin
    s = xfoil_naca5_airfoil(23015); m = length(s.x); nose = argmin(s.x); bump = [k < nose ? 0.01 * sin(pi * clamp(s.x[k], 0, 1)^0.6)^3 : 0.0 for k in 1:m]
    r = solve_coupled_case_viscal(s, -3.0; reynolds = 9e6)
    g = viscal_derivatives(dual_airfoil(s, zeros(m, 1), reshape(bump, m, 1); extra = 1), dual_scalar(-3.0, 2, 2), r; reynolds = 9e6)
    @printf("NACA 23015, -3 degrees: status %s, lift %.6f, by a bump %.6f (0.025266), by incidence %.6f (0.112344)\n", g.status, jx_value(g.cl), jx_gradient(g.cl)...)
    @test g.converged && isapprox(jx_value(g.cl), r.cl; atol = 2e-3) && isapprox(jx_gradient(g.cl)[1], 0.025265650; rtol = 0.01) && isapprox(jx_gradient(g.cl)[2], 0.112344218; rtol = 0.01)
    @test JXfoil._transition_in_place(g.state, g.flow, 9.0)
    for is in 1:2, step in (-1, 1)
        off = deepcopy(g.state); off.itran[is] += step
        @test !JXfoil._transition_in_place(off, g.flow, 9.0)
    end
    # a state that says "laminar to the edge" where the given answer turns turbulent before it (review Q: such states passed)
    @test JXfoil._transition_in_place(g.state, g.flow, 9.0, r); before = [is for is in 1:2 if g.state.itran[is] < g.state.iblte[is] - 1]; @test !isempty(before)
    for is in before
        off = deepcopy(g.state); off.itran[is] = off.iblte[is]; @test !JXfoil._transition_in_place(off, g.flow, 9.0, r)
    end
end
