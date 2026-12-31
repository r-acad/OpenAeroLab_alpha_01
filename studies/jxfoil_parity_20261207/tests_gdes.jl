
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
