# Stage 6: writes tests_inverse.jl, the package testset of the full-inverse design, with XFOIL's saved coordinates and mapping
# coefficients of the validation record (mdes/x_<tag>.dat, .cn) as reference numbers.
#   julia --startup-file=no gen_tests6.jl <record folder>
using Printf
R = ARGS[1]
rd(tag) = (v = [parse.(Float64, split(l)) for l in readlines(joinpath(R, "mdes", "x_$tag.dat"))[2:end] if length(split(l)) == 2]; (first.(v), last.(v)))
cn(tag) = [parse.(Float64, split(l)) for l in readlines(joinpath(R, "mdes", "x_$tag.cn"))]
pts(tag, idx) = (xy = rd(tag); length(xy[1]) == 257 || error(tag); "(" * join([@sprintf("(%d, %.7f, %.7f)", i, xy[1][i], xy[2][i]) for i in idx], ", ") * ")")
cns(tag, ks) = (c = cn(tag); "(" * join([@sprintf("(%d, %.6f, %.6f)", k, c[k + 1][2], c[k + 1][3]) for k in ks], ", ") * ")")
idx = (1, 40, 100, 129, 180, 257)
io = IOBuffer()
println(io, """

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
    @test near(a, $(pts("rt_4412", idx)))
    @test cnear(m, $(cns("rt_4412", (1, 2, 3, 10))))
    g0 = geometry_parameters(af); g = geometry_parameters(a)
    @test isapprox(g.thickness, g0.thickness; atol = 3.0e-4) && isapprox(g.camber, g0.camber; atol = 3.0e-4)
    m = full_inverse(af); set_inverse_te!(m; gap = (0.0, 0.01)); a = inverse_airfoil!(m)   # TGAP 0 0.01, EXEC
    @test isapprox(a.x[1] - a.x[end], 0.0; atol = 1.0e-5) && isapprox(a.y[1] - a.y[end], 0.01; atol = 1.0e-5)
    @test near(a, $(pts("gap_4412", idx)))
    m = full_inverse(af); set_inverse_te!(m; angle = 8.0); a = inverse_airfoil!(m)     # TANG 8 0, EXEC
    @test near(a, $(pts("ang_4412", idx)))
    @test geometry_parameters(a).thickness < g0.thickness - 0.005
    m = full_inverse(af); filter_inverse_speed!(m)                                     # FILT
    @test isapprox(m.cl, 0.517643; atol = 5.0e-5)                                      # XFOIL's Qspec line
    a = inverse_airfoil!(m)
    @test near(a, $(pts("filt_4412", idx)))
    m = full_inverse(af); symmetric_inverse_speed!(m); a = inverse_airfoil!(m)         # SYMM, EXEC
    @test near(a, $(pts("symm_4412", idx)))
    @test abs(geometry_parameters(a).camber) < 1.0e-4
    m = full_inverse(af); perturb_inverse_coefficient!(m, 3, 0.01 + 0.0im); a = inverse_airfoil!(m)   # PERT 3 0.01 0
    @test near(a, $(pts("pert_4412", idx)))
    @test cnear(m, $(cns("pert_4412", (1, 2, 3, 4))))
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
    @test near(a, $(pts("read_4412_bump", idx)))
    @test cnear(m, $(cns("read_4412_bump", (1, 2, 3, 10))))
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
end""")
write(joinpath(@__DIR__, "tests_inverse.jl"), String(take!(io))); println("wrote tests_inverse.jl")
