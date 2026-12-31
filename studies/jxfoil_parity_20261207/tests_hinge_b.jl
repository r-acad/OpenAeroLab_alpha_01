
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
