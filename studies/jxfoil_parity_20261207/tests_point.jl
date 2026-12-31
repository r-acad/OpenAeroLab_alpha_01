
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
