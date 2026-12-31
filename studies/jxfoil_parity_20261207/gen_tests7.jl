# Stage 7: writes tests_mixed.jl, the package testset of the mixed-inverse design, with the XFOIL executable's dumps of the
# validation record (qdes/x_<tag>.dum: node coordinates and the four free parameters after the design) as reference numbers.
#   julia --startup-file=no gen_tests7.jl <record folder>
using Printf
R = ARGS[1]
function rd(tag)
    L = readlines(joinpath(R, "qdes", "x_$tag.dum")); h = parse.(Float64, split(L[1])); v = [parse.(Float64, split(l)) for l in L[2:end]]
    (; qdof = h[3:6], x = [r[2] for r in v], y = [r[3] for r in v], q = [r[5] for r in v])
end
pts(tag, idx) = (d = rd(tag); "(" * join([@sprintf("(%d, %.7f, %.7f)", i, d.x[i], d.y[i]) for i in idx], ", ") * ")")
dof(tag) = (d = rd(tag); "(" * join([@sprintf("%.5f", v) for v in d.qdof], ", ") * ")")
qs(tag, idx) = (d = rd(tag); "(" * join([@sprintf("(%d, %.6f)", i, d.q[i]) for i in idx], ", ") * ")")
up = (22, 28, 35, 42, 48); lo = (104, 112, 120, 128, 136)
io = IOBuffer()
println(io, """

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
    @test near(m, $(pts("bump_4412_up", up)))
    @test dnear(m, $(dof("bump_4412_up")))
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
    @test m.converged && near(m, $(pts("twice_4412", up)))
    m = session(100, 140); set_mixed_speed!(m, bump(q0, 100, 140, -0.04)); mixed_airfoil!(m)   # lower surface
    @test m.converged && near(m, $(pts("bump_4412_lo", lo)))
    @test dnear(m, $(dof("bump_4412_lo")))
    m = session(25, 60); set_mixed_speed!(m, ramp(q0, 25, 60, 0.03)); mixed_airfoil!(m)   # a step at the far end: the parameters absorb it
    @test m.converged && near(m, $(pts("ramp_4412", (28, 35, 42, 50, 57))))
    @test dnear(m, $(dof("ramp_4412"))) && abs(m.qdof[2]) > 0.03
    m = session(20, 50; cpxx = true); set_mixed_speed!(m, bump(q0, 20, 50, 0.03)); mixed_airfoil!(m)   # CPXX: the end constraints
    @test m.converged && near(m, $(pts("cpxx_4412", up)); tol = 1.5e-4)
    @test dnear(m, $(dof("cpxx_4412")); tol = 4.0e-3) && abs(m.qdof[3]) > 0.01 && abs(m.qdof[4]) > 0.005
    m = session(1, 40); set_mixed_speed!(m, bump(q0, 1, 40, 0.03)); mixed_airfoil!(m)   # from the (blunt) trailing-edge node
    @test m.converged && near(m, $(pts("te_4412", (3, 10, 20, 30, 38)))) && m.x[1] == x0[1]
    @test dnear(m, $(dof("te_4412")))
    m = session(20, 50; mach = 0.5); qm = mixed_speed(m).q                             # MACH 0.5
    @test isapprox(m.cl, 0.9236; atol = 2.0e-4) && maximum(qm) > maximum(q0)
    set_mixed_speed!(m, bump(qm, 20, 50, 0.03)); @test maximum(abs.(mixed_speed(m).q .- bump(qm, 20, 50, 0.03))) < 1.0e-12
    mixed_airfoil!(m)
    @test m.converged && near(m, $(pts("mach_4412", up)))
    @test dnear(m, $(dof("mach_4412")))
    qw = wiggle(q0, 20, 50, 0.01); m = session(20, 50); set_mixed_speed!(m, qw); smooth_mixed_speed!(m)   # SMOO (XFOIL's default: slopes matched)
    @test all(isapprox(m.qspec[i], v; atol = 2.0e-6) for (i, v) in $(qs("smoo_4412", (21, 22, 30, 35, 48, 49))))
    @test m.qspec[20] == q0[20] && m.qspec[50] == q0[50] && 0.8 < maximum(abs.(m.qspec .- q0)) / maximum(abs.(qw .- q0)) < 0.9   # a short smoothing length
    m2 = session(20, 50); set_mixed_speed!(m2, qw); smooth_mixed_speed!(m2; slope = false)   # SLOP, SMOO
    @test all(isapprox(m2.qspec[i], v; atol = 2.0e-6) for (i, v) in $(qs("smoo_slop_4412", (21, 22, 30, 35, 48, 49))))
    @test 1.0e-5 < maximum(abs.(m2.qspec .- m.qspec)) < 1.0e-4 && m2.qspec[25:45] != m.qspec[25:45]
    mixed_airfoil!(m); @test m.converged && maximum(hypot.(m.x .- x0, m.y .- y0)) < 1.0e-4
    reset_mixed_speed!(m)                                                              # QSET: the current speed, the parameters zeroed
    @test all(iszero, m.qdof) && mixed_speed(m).q == mixed_speed(m).q_current
    b = naca4_airfoil(12); m = mixed_inverse(b; alpha = 3.0); set_mixed_segment!(m, 55, 15); qb = mixed_speed(m).q   # NACA 0012, ends given backwards
    @test (m.i1, m.i2) == (15, 55)
    set_mixed_speed!(m, bump(qb, 15, 55, -0.03)); mixed_airfoil!(m)
    @test m.converged && near(m, $(pts("bump_n12", (17, 25, 35, 45, 53))))
    @test dnear(m, $(dof("bump_n12")))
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
end""")
write(joinpath(@__DIR__, "tests_mixed.jl"), String(take!(io))); println("wrote tests_mixed.jl")
