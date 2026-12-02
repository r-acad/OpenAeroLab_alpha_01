# JXfoil tests of the dual-number derivatives (src/dual_support.jl, src/derivatives.jl, src/viscous_derivatives.jl).
#   julia --project=third_party/JXfoil -e 'using Pkg; Pkg.test()'      (or: julia --project=third_party/JXfoil test/runtests.jl)
using JXfoil, Test, Printf
const FD = JXfoil.ForwardDiff

af = naca4_airfoil(12); n = length(af.x)
camber = 0.01 .* sin.(pi .* clamp.(af.x, 0, 1))

@testset "dual values equal the plain solve, bit for bit" begin
    afd = dual_airfoil(af, zeros(n, 1), reshape(camber, n, 1); extra = 1)
    rd = solve_inviscid_case(afd, dual_scalar(5.0, 2, 2)); rp = solve_inviscid_case(af, 5.0)
    @test jx_value(rd.cl) === rp.cl
    @test jx_value(rd.cm_c4) === rp.cm_c4
    @test all(jx_value(rd.cp) .=== rp.cp)
    @test length(jx_gradient(rd.cl)) == 2 && all(isfinite, jx_gradient(rd.cl))
end

@testset "dual_airfoil and dual_scalar" begin
    afd = dual_airfoil(af, zeros(n, 2), hcat(af.y, camber))
    @test eltype(afd.x) <: FD.Dual{JXfoilTag,Float64,2}
    @test jx_value(afd.y) == af.y
    @test FD.partials(afd.y[3]).values == (af.y[3], camber[3])
    @test FD.partials(dual_scalar(3.0, 3, 2)).values == (0.0, 1.0, 0.0)
    @test isempty(jx_gradient(1.0))
end

@testset "viscous derivative restart (NACA 0012, 4 deg, Re 3e6)" begin
    r = solve_coupled_case_viscal(af, 4.0; reynolds = 3e6, ncrit = 9.0)
    @test r.provenance.converged
    g = viscal_derivatives(dual_airfoil(af, zeros(n, 1), reshape(camber, n, 1); extra = 1), dual_scalar(4.0, 2, 2), r;
                           reynolds = 3e6, ncrit = 9.0, deriv_tol = 1e-4)
    @test g.converged
    @test g.cl_mismatch < 2e-3
    @test abs(jx_value(g.cl) - r.cl) < 2e-3
    # the reference is the least-squares slope of a fine scan (+-0.02 deg): wider differences average the kinks where transition
    # crosses BL stations (+-0.2 deg gave 0.1083 against the local 0.1104), which a local derivative rightly does not see
    hs = collect(range(-0.02, 0.02; length = 5))
    cls = [solve_coupled_case_viscal(af, 4.0 + h; reynolds = 3e6, ncrit = 9.0).cl for h in hs]
    slope = (hcat(ones(5), hs) \ cls)[2]
    @printf("viscous dC_L/dalpha: dual %.6f, fine-scan slope %.6f\n", jx_gradient(g.cl)[2], slope)
    @test isapprox(jx_gradient(g.cl)[2], slope; rtol = 0.005)
end

@testset "plain flap (deflect_flap)" begin
    a12 = naca4_airfoil(12)
    @test deflect_flap(a12, 0.7, 0.0) === a12
    up = deflect_flap(a12, 0.7, 30.0); dn = deflect_flap(a12, 0.7, -30.0)
    # the trailing edge (x 1, y about 0) turns about the hinge (0.7, mid-thickness 0): to x 0.7 + 0.3 cos 30, y -0.3 sin 30
    k = argmin(up.y)
    @test isapprox(up.x[k], 0.7 + 0.3 * cosd(30); atol = 3e-3) && isapprox(up.y[k], -0.3 * sind(30); atol = 3e-3)
    @test abs(maximum(dn.y) + minimum(up.y)) < 1e-9          # a symmetric section: -30 deg is the mirror of +30 deg
    @test all(isfinite, up.x) && all(isfinite, up.y) && length(up.x) > length(a12.x) - 10
    # generic in the number type: the derivative of the deflected outline (a thickness scaling) equals the plain difference
    n12 = length(a12.x); d = dual_airfoil(a12, zeros(n12, 1), reshape(a12.y, n12, 1)); dd = deflect_flap(d, 0.7, 30.0)
    h = 1e-6; p = deflect_flap(Airfoil(a12.name, a12.x, a12.y .* (1 + h)), 0.7, 30.0); m = deflect_flap(Airfoil(a12.name, a12.x, a12.y .* (1 - h)), 0.7, 30.0)
    @test length(p.y) == length(dd.y) == length(m.y)
    @test maximum(abs.(first.(jx_gradient.(dd.y)) .- (p.y .- m.y) ./ (2h))) < 1e-5
    @test maximum(abs.(jx_value.(dd.y) .- up.y)) < 1e-12
    # arc = :inscribed: the hinge at the centre of the circle inscribed on the hinge line, the opening side along that circle
    x12, y12 = a12.x, a12.y; il = argmin(x12); xu = x12[il:-1:1]; yu = y12[il:-1:1]; xl = x12[il:end]; yl = y12[il:end]
    yc, r, tu, tl = JXfoil._inscribed_on_line(xu, yu, xl, yl, 0.7)
    @test abs(yc) < 1e-12                                                    # a symmetric section: the centre on the chord
    @test isapprox(JXfoil._nearest_on_polyline(xu, yu, 0.7, yc)[1], r; atol = 1e-12) && isapprox(JXfoil._nearest_on_polyline(xl, yl, 0.7, yc)[1], r; atol = 1e-12)
    @test r < JXfoil._surface_y_at(xu, yu, 0.7)                              # inscribed: below the half thickness on the line
    ui = deflect_flap(a12, 0.7, 30.0; arc = :inscribed); di = deflect_flap(a12, 0.7, -30.0; arc = :inscribed)
    @test abs(maximum(di.y) + minimum(ui.y)) < 1e-12
    # no kink on the opening side: the largest turning per node near the hinge (upper side) is the arc's own step, 30/12 deg
    turn(f, k) = rad2deg(abs(atan((f.y[k+1]-f.y[k])*(f.x[k]-f.x[k-1]) - (f.x[k+1]-f.x[k])*(f.y[k]-f.y[k-1]), (f.x[k+1]-f.x[k])*(f.x[k]-f.x[k-1]) + (f.y[k+1]-f.y[k])*(f.y[k]-f.y[k-1]))))
    @test maximum(turn(ui, k) for k in 2:length(ui.x)-1 if abs(ui.x[k] - 0.7) < 0.08 && ui.y[k] > 0) < 2.5 + 1e-6
    ddi = deflect_flap(d, 0.7, 30.0; arc = :inscribed)
    pi_ = deflect_flap(Airfoil(a12.name, a12.x, a12.y .* (1 + h)), 0.7, 30.0; arc = :inscribed); mi_ = deflect_flap(Airfoil(a12.name, a12.x, a12.y .* (1 - h)), 0.7, 30.0; arc = :inscribed)
    @test length(pi_.y) == length(ddi.y) == length(mi_.y) && maximum(abs.(first.(jx_gradient.(ddi.y)) .- (pi_.y .- mi_.y) ./ (2h))) < 1e-6
end

# Last (it redefines JXfoil's precision map for the rest of this process): with the Float32 regions run in Float64, central
# differences are clean, and the inviscid dual derivatives must match them closely.
@testset "inviscid derivatives against central differences (verification precision)" begin
    JXfoil._ptype(::Type{Float32}, ::Type{<:Real}) = Float64
    JXfoil._ptype(::Type{Float32}, ::Type{FD.Dual{Tg,V,N}}) where {Tg,V,N} = FD.Dual{Tg,Float64,N}
    for repanel in (false, true), (dx, dy) in ((zeros(n), af.y), (zeros(n), camber), (0.01 .* sin.(pi .* clamp.(af.x, 0, 1)) .^ 2, zeros(n)))
        r = solve_inviscid_case(dual_airfoil(af, reshape(dx, n, 1), reshape(dy, n, 1)), 5.0; repanel = repanel)
        f(h) = solve_inviscid_case(Airfoil(af.name, af.x .+ h .* dx, af.y .+ h .* dy), 5.0; repanel = repanel)
        h = 1e-4; p = f(h); m = f(-h)
        @test isapprox(jx_gradient(r.cl)[1], (p.cl - m.cl) / (2h); rtol = 1e-5, atol = 1e-9)
        @test isapprox(jx_gradient(r.cm_c4)[1], (p.cm_c4 - m.cm_c4) / (2h); rtol = 1e-5, atol = 1e-9)
    end
end
