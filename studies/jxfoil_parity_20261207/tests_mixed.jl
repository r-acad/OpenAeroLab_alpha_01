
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
