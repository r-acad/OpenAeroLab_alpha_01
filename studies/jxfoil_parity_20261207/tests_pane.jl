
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
