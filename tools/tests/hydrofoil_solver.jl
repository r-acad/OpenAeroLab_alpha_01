# The hydrofoil solver from nothing on a small mesh: a flow without vapour marched from the free stream to its steady state, the exact
# Jacobian and the exact derivatives of lift, drag and lowest pressure against differences, and the growth of a cavity at a lower pressure.
using Test, Random
const SOLVER = joinpath(@__DIR__, "..", "..", "solvers", "hydrofoil")
include(joinpath(SOLVER, "cav_adjoint.jl"))

foil = joinpath(SOLVER, "data", "naca0012_tmr_sharp.dat")
kv = Dict("mesh" => "marched", "foil" => foil, "nfoil" => "64", "nwake" => "24", "nnormal" => "40", "far" => "15", "wake_aspect" => "100", "dn1" => "3e-5", "alpha" => "4", "re" => "3e6", "mach" => "0.15",
    "turb" => "sa", "wdiag" => "1", "vortex" => "0.3")
water(sigma) = make_par(; sigma, alpha_deg=4.0, Re=3e6, mach=0.15)
G = mesh_from_keys(kv); foreach(println, apply_options!(kv)); C = Cav(G, water(12.0)); q = freestream(C)
march!(C, q; steps, cfl, tol=1e-9, wet=true, cflramp=20.0) = newton!(C, q; steps, cfl, growth=1.5, cflmax=1e8, cflramp, tol, ref=reference(C), tupdate=:log, tlim=3.0, wet, verbose=false)[2]

@testset "a flow without vapour from the free stream" begin
    t = time(); hist = march!(C, q; steps=80, cfl=10.0); F = functionals(C, q)
    @printf("%d x %d cells: C_L %.5f, C_D %.6f, lowest Cp %.4f, residual %.1e after %d steps, %.0f s\n", G.NI, G.NJ, F.cl, F.cd, F.cpmin_hard, hist[end], length(hist), time() - t); flush(stdout)
    @test hist[end] < 1e-9
    @test isapprox(F.cl, 0.43576; atol=2e-4)            # the value of 31 December 2026 on this mesh; 0.4407 on a finer one
    @test isapprox(F.cd, 0.013021; atol=2e-5)
    @test F.vapour == 0
end

@testset "the Jacobian at a disturbed flow with vapour" begin
    rng = MersenneTwister(1); D = Cav(G, water(1.2)); p = copy(q); p[4, :, :] .= 0.05 .* rand(rng, G.NI, G.NJ); p[2:3, :, :] .+= 1e-2 * D.P.U .* randn(rng, 2, G.NI, G.NJ)
    v = randn(rng, size(q)); for (m, s) in enumerate((1e-3, D.P.U, D.P.U, 1e-2, D.P.kinf, D.P.winf)); v[m, :, :] .*= s; end
    exact = directional(D, p, v); product = reshape(jacobian(D, p) * vec(v), size(q)); @test maximum(abs, exact .- product) < 1e-11 * maximum(abs, exact)
end

@testset "exact derivatives against flows settled again" begin
    # without the far field's vortex: its strength follows the lift from step to step, which the derivatives do not hold (design.jl: vgrad)
    keep = VORTEX[]; VORTEX[] = 0.0; b = copy(q); settle!(D, p) = newton!(D, p; steps=30, cfl=1e6, growth=3.0, cflmax=1e12, cflramp=1e12, tol=1e-12, ref=reference(D), tupdate=:log, tlim=3.0, wet=true, verbose=false)[2][end]
    @test settle!(C, b) < 1e-11; psi, res = adjoints(C, b; names=(:cl, :cd, :cpmin), wet=true); @test maximum(values(res)) < 1e-8
    vx, vy = bump(G, 0.3, :upper); d = shape_derivative(C, b, psi, vx, vy); h = 1e-5
    F = map((1, -1)) do s; D = on_mesh(C, displaced(G, s * h .* vx, s * h .* vy)); p = copy(b); @test settle!(D, p) < 1e-11; functionals(D, p); end
    VORTEX[] = keep
    for name in (:cl, :cd, :cpmin)
        exact = getfield(d, name).total; difference = (getfield(F[1], name) - getfield(F[2], name)) / 2h
        @printf("d %-6s per chord of bump height: exact %+.7e, difference %+.7e\n", name, exact, difference); flush(stdout)
        @test isapprox(exact, difference; rtol=2e-3)
    end
end

@testset "a cavity grows where the pressure falls below the vapour's" begin
    # the flow without vapour reaches Cp -1.37 at the nose; with a vapour pressure at Cp = -1 it must stop there, and the water turn to vapour
    D = Cav(G, water(1.0)); p = copy(q); remap_state!(p, C.P, D.P); march!(D, p; steps=25, cfl=5.0, tol=1e-6, wet=false); F = functionals(D, p); a = p[4, :, :]; i, j = Tuple(argmax(a))
    x = (G.X[i, j] + G.X[i+1, j]) / 2; y = (G.Y[i, j] + G.Y[i+1, j]) / 2; @printf("vapour volume %.3e, largest share %.3f at x/c %.3f, y/c %+.4f, lowest Cp %.4f\n", F.vapour, a[i, j], x, y, F.cpmin_hard)
    @test all(isfinite, p) && all(0 .<= a .<= 1)
    @test F.vapour > 1e-6 && a[i, j] > 0.05 && 0 < x < 0.3 && y > 0
    @test isapprox(F.cpmin_hard, -1; atol=0.1)
end
