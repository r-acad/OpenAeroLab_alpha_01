# JXfoil tests of the control surface as it is built (arc = :tangent, 29 Dec 2026): a rigid control with a round nose about its hinge.
"The turning of an outline at node k, degrees (counter-clockwise outline: positive on a convex wall)."
_turning(f, k) = (a = (f.x[k] - f.x[k-1], f.y[k] - f.y[k-1]); b = (f.x[k+1] - f.x[k], f.y[k+1] - f.y[k]); atand(a[1]*b[2] - a[2]*b[1], a[1]*b[1] + a[2]*b[2]))
"The radius of the circle through three nodes."
_radius3(f, k) = (a = hypot(f.x[k]-f.x[k-1], f.y[k]-f.y[k-1]); b = hypot(f.x[k+1]-f.x[k], f.y[k+1]-f.y[k]); c = hypot(f.x[k+1]-f.x[k-1], f.y[k+1]-f.y[k-1]); a*b*c / (2abs((f.x[k]-f.x[k-1])*(f.y[k+1]-f.y[k-1]) - (f.y[k]-f.y[k-1])*(f.x[k+1]-f.x[k-1]))))

@testset "control surface with a round nose (arc = :tangent)" begin
    a12 = naca4_airfoil(12; n = 401); a4412 = naca4_airfoil(4412; n = 401); narc = 24
    sides(af) = (il = argmin(af.x); (af.x[il:-1:1], af.y[il:-1:1], af.x[il:end], af.y[il:end]))
    for (af, xh) in ((a12, 0.75), (a4412, 0.75), (a4412, 0.9), (a12, 0.6)), share in (0.0, 0.25, 0.5, 1.0)
        xu, yu, xl, yl = sides(af); q = flap_nose(af, xh; yhinge = share); H = q.hinge
        # the radius of the nose on a side is the hinge's distance from that surface, and the hinge divides the two as asked
        @test q.upper_radius ≈ JXfoil._nearest_on_polyline(xu, yu, H...)[1] atol = 1e-12
        @test q.lower_radius ≈ JXfoil._nearest_on_polyline(xl, yl, H...)[1] atol = 1e-12
        @test (1 - share) * q.lower_radius ≈ share * q.upper_radius atol = 1e-9
        @test flap_hinge(af, xh; arc = :tangent, yhinge = share) == H
        for d in (20.0, -20.0, 40.0)
            f = deflect_flap(af, xh, d; arc = :tangent, yhinge = share, narc = narc, merge = 0.1); up = d > 0
            r = up ? q.upper_radius : q.lower_radius; foot = up ? q.upper_foot : q.lower_foot
            # rigid: both corners of the trailing edge keep their distance from the hinge and turn by the deflection
            for (i, j) in ((1, 1), (length(f.x), length(af.x)))
                u = (af.x[j] - H[1], af.y[j] - H[2]); v = (f.x[i] - H[1], f.y[i] - H[2])
                @test hypot(v...) ≈ hypot(u...) atol = 1e-12
                @test atand(u[1]*v[2] - u[2]*v[1], u[1]*v[1] + u[2]*v[2]) ≈ -d atol = 1e-9
            end
            r < 1e-6 && continue                                    # the hinge on the opening surface: a corner there, no arc
            # the opening side: the nose from its foot to the foot's turned image, on the circle about the hinge, of that radius of curvature
            on = [k for k in 1:length(f.x) if (f.y[k] > H[2]) == up && abs(hypot(f.x[k] - H[1], f.y[k] - H[2]) - r) < 1e-9 * r + 1e-13]
            @test length(on) == narc + 1 && on == on[1]:on[end]
            @test all(abs(_radius3(f, k) - r) < 1e-6 * r for k in on[2:end-1])
            ends = up ? (on[end], on[1]) : (on[1], on[end])         # the fixed end first
            @test hypot(f.x[ends[1]] - foot[1], f.y[ends[1]] - foot[2]) < 1e-12
            # no corner where the nose meets the fixed surface and where it meets the control's: only the steps of the arc and of the surface's own nodes
            @test all(abs(_turning(f, k)) < abs(d) / narc + 0.3 for k in on)
            # and the outline has one real corner near the hinge, on the side that closes, of the angle turned (the share of its two flanks' own curvature aside)
            sharp = [k for k in 2:length(f.x)-1 if abs(f.x[k] - H[1]) < 0.12 && abs(_turning(f, k)) > abs(d) / narc + 0.5]
            @test length(sharp) == 1 && abs(_turning(f, sharp[1]) + abs(d)) < 1.5     # re-entrant, wherever the hinge lies
        end
    end
    # the inscribed circle is the hinge midway; a symmetric section turned up is the mirror of itself turned down
    for d in (15.0, -30.0)
        s = deflect_flap(a4412, 0.75, d; arc = :tangent); i = deflect_flap(a4412, 0.75, d; arc = :inscribed)
        @test length(s.x) == length(i.x) && maximum(hypot.(s.x .- i.x, s.y .- i.y)) < 1e-11
    end
    up = deflect_flap(a12, 0.75, -25.0; arc = :tangent); dn = deflect_flap(a12, 0.75, 25.0; arc = :tangent)
    @test maximum(abs.(up.x .- reverse(dn.x))) < 1e-10 && maximum(abs.(up.y .+ reverse(dn.y))) < 1e-10
    # derivatives of the outline, the hinge and the radius (dual numbers against central differences: a thickness scaling, a camber-like displacement)
    n = length(a4412.x); bump = 0.01 .* sin.(pi .* clamp.(a4412.x, 0, 1)) .^ 2; dY = hcat(a4412.y, bump); h = 1e-6
    ad = dual_airfoil(a4412, zeros(n, 2), dY); g(af) = (f = deflect_flap(af, 0.75, 20.0; arc = :tangent, yhinge = 0.3); q = flap_nose(af, 0.75; yhinge = 0.3); vcat(f.x, f.y, q.hinge[2], q.upper_radius, q.lower_radius))
    vd = g(ad); @test maximum(abs.(jx_value.(vd) .- g(a4412))) < 1e-12
    for k in 1:2
        p = g(Airfoil("p", a4412.x, a4412.y .+ h .* dY[:, k])); m = g(Airfoil("m", a4412.x, a4412.y .- h .* dY[:, k]))
        @test length(p) == length(vd) == length(m) && maximum(abs.([jx_gradient(v)[k] for v in vd] .- (p .- m) ./ (2h))) < 2e-6
    end
    # a hinge on the surface that opens: one corner node there, no segment without length, and finite derivatives that match the differences
    for (share, d) in ((1.0, 20.0), (0.0, -20.0), (1.0, -20.0), (0.0, 20.0))
        o(af) = deflect_flap(af, 0.75, d; arc = :tangent, yhinge = share, merge = 0.1); f = o(a4412); fd = o(ad)
        @test minimum(hypot.(diff(f.x), diff(f.y))) > 1e-7
        q = flap_nose(a4412, 0.75; yhinge = share); opens = d > 0 ? q.upper_radius : q.lower_radius
        opens < 1e-9 && @test count(k -> hypot(f.x[k] - q.hinge[1], f.y[k] - q.hinge[2]) < 1e-9, eachindex(f.x)) == 1
        v = vcat(fd.x, fd.y); @test length(fd.x) == length(f.x) && all(all(isfinite, jx_gradient(u)) for u in v)
        for k in 1:2
            p = o(Airfoil("p", a4412.x, a4412.y .+ h .* dY[:, k])); m = o(Airfoil("m", a4412.x, a4412.y .- h .* dY[:, k]))
            @test length(p.x) == length(m.x) == length(f.x) && maximum(abs.([jx_gradient(u)[k] for u in v] .- (vcat(p.x, p.y) .- vcat(m.x, m.y)) ./ (2h))) < 2e-6
        end
    end
    # a hinge all but on that surface: a nose too small for a spline is one node as well, and the panel method solves the outline
    for off in (1e-7, 1e-5, 1e-4, 1e-3), (share, d) in ((1 - off, 2.0), (1 - off, 40.0), (off, -20.0))
        f = deflect_flap(a4412, 0.75, d; arc = :tangent, yhinge = share, merge = 0.1); g = deflect_flap(a4412, 0.75, d; arc = :tangent, yhinge = round(share), merge = 0.1)
        @test minimum(hypot.(diff(f.x), diff(f.y))) > 4e-8
        @test abs(JXfoil.solve_inviscid_case(f, 2.0).cl - JXfoil.solve_inviscid_case(g, 2.0).cl) < 0.05
    end
    @test_throws ArgumentError deflect_flap(a12, 0.75, 5.0; arc = :tangent, yhinge = 1.2)
    @test_throws ArgumentError flap_nose(a12, 1.5)
end
