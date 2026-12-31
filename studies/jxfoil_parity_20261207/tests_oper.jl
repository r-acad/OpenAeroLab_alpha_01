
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
        q = solve_coupled_case_viscal_cl(af, cl; reynolds = re, ncrit = 9.0, mach = m, type = ty)
        @printf("type %d, C_L %.1f: incidence %.4f (XFOIL %.3f)  C_L %.5f  C_D %.5f (%.5f)  Re %.4e\n", ty, cl, q.alpha_deg, a, q.cl, q.cd, cd, q.reynolds)
        @test q.provenance.converged
        @test abs(q.cl - cl) <= 5e-5
        @test abs(q.alpha_deg - a) < 2e-3
        @test abs(q.cd - cd) < 2e-5
        @test isapprox(q.reynolds, xfoil_type_conditions(ty, re, m, cl)[1])
    end
    # types 2 and 3 at a given incidence (ALFA 4): XFOIL's C_L and C_D
    for (ty, re, m, cl, cd) in ((2, 3e6, 0.3, 0.5021, 0.00652), (3, 1.5e6, 0.0, 0.4438, 0.00614))
        q = solve_coupled_case_viscal(af, 4.0; reynolds = re, ncrit = 9.0, mach = m, type = ty)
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
