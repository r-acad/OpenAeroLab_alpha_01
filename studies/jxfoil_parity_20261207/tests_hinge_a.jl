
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
    v = solve_coupled_case_viscal(af, 4.0; reynolds = 3e6, ncrit = 9.0)
    hv = hinge_moment(v, 0.7; y = 0.0)
    @printf("viscous, hinge (0.7, 0): moment %.6f (XFOIL 0.002092)  forces %.6f %.6f (-0.009088 0.024698)\n", hv.moment, hv.fx, hv.fy)
    @test near(hv, (0.002092, -0.009088, 0.024698))
    @test near(hinge_moment(v, 0.8; y = 0.01), (0.000518, -0.004516, 0.010706))
    vm = solve_coupled_case_viscal(af, 2.0; reynolds = 3e6, ncrit = 9.0, mach = 0.5, xtr_top = 0.1, xtr_bot = 0.1)
    hm = hinge_moment(vm, 0.7; y = 0.0, mach = 0.5)
    @printf("viscous, Mach 0.5, strips: moment %.6f (XFOIL 0.001282)  forces %.6f %.6f (-0.010298 0.015188)\n", hm.moment, hm.fx, hm.fy)
    @test near(hm, (0.001282, -0.010298, 0.015188))
    @test_throws ArgumentError hinge_moment(vm, 0.7; y = 0.0)                  # the Mach number of the solve is needed, and checked
    @test_throws ArgumentError hinge_moment(v, 0.7; y = 0.0, mach = 0.5)
    # a deflected flap (deflect_flap at 0.75 c, 10 deg; XFOIL on the same coordinates, FNEW 0.75 0, ALFA 2): the hinge of the flap
    @test all(isapprox.(flap_hinge(af, 0.75), (0.75, 0.0); atol = 1e-9))
    @test abs(flap_hinge(af, 0.75; arc = :inscribed)[2]) < 1e-6
    hf = hinge_moment(solve_inviscid_case(deflect_flap(af, 0.75, 10.0), 2.0), 0.75; y = flap_hinge(af, 0.75)[2])
    @printf("flap 10 deg, inviscid 2 deg: moment %.6f (XFOIL 0.010997)  forces %.6f %.6f (-0.001188 0.146491)\n", hf.moment, hf.fx, hf.fy)
    @test near(hf, (0.010997, -0.001188, 0.146491))
end
