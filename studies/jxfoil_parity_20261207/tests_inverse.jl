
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
