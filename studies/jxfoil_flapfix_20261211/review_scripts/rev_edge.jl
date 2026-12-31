# Reviewer's edge cases for close = :intersect (11 Dec 2026).
#   julia --project=<pkg_new> rev_edge.jl
using JXfoil, Printf
io = open(joinpath(@__DIR__, "out", "edge.txt"), "w"); pr(s) = (println(s); println(io, s); flush(io))
minseg(f) = minimum(hypot(f.x[k+1] - f.x[k], f.y[k+1] - f.y[k]) for k in 1:length(f.x)-1)
dups(f) = count(k -> f.x[k] == f.x[k+1] && f.y[k] == f.y[k+1], 1:length(f.x)-1)

# A flat-bottomed section: upper y = 0.08 x (1 - x) (sampled), lower y = 0 from (0,0) to (1,0) with chosen nodes.
function flatbottom(xlow)
    xu = collect(range(1.0, 0.0; length = 41)); yu = 0.08 .* xu .* (1 .- xu)
    Airfoil("flat", vcat(xu, xlow[2:end]), vcat(yu, zeros(length(xlow) - 1)))
end
xh = 0.75
# the hinge (yhinge 0.5): y = 0.04 * 0.75 * 0.25 / 1 ... read it from flap_hinge
pr("1. crossing on a node of the closing side (flat lower surface: crossing at xh -+ yh tan(d/2))")
for d in (10.0, 3.0, 25.0), mg in (0.0, 0.1)
    af0 = flatbottom(collect(0.0:0.05:1.0)); hx, hy = flap_hinge(af0, xh)
    a = xh - hy * tan(deg2rad(d) / 2); b = xh + hy * tan(deg2rad(d) / 2)
    for (lab, xl) in (("fixed node on corner", sort(vcat(collect(0.0:0.05:1.0), [a]))),
                      ("flap node on corner", sort(vcat(collect(0.0:0.05:1.0), [b]))),
                      ("both", sort(vcat(collect(0.0:0.05:1.0), [a, b]))))
        af = flatbottom(xl)
        for cl in (:legacy, :intersect)
            f = deflect_flap(af, xh, d; close = cl, merge = mg)
            pr(@sprintf("  d=%5.1f merge=%.1f %-20s %-9s n=%d  min segment %.2e  exact duplicates %d", d, mg, lab, cl, length(f.x), minseg(f), dups(f)))
        end
    end
end

pr("\n2. no crossing: 2-node flat lower surface, very large deflections")
af = flatbottom([0.0, 1.0])
for d in (120.0, 170.0, 175.0, 178.0, 179.9)
    for cl in (:legacy, :intersect)
        msg = try
            f = deflect_flap(af, xh, d; close = cl); @sprintf("ok n=%d", length(f.x))
        catch e
            "THROWS " * first(sprint(showerror, e), 140)
        end
        pr(@sprintf("  d=%6.1f %-9s %s", d, cl, msg))
    end
end

pr("\n3. a plain airfoil with a dual deflection only, and a Float32 airfoil")
a12 = naca4_airfoil(12); a4412 = naca4_airfoil(4412)
for cl in (:legacy, :intersect)
    msg = try
        f = deflect_flap(a4412, 0.75, dual_scalar(10.0, 1, 1); close = cl)
        h = 1e-6; p = deflect_flap(a4412, 0.75, 10.0 + h; close = cl); m = deflect_flap(a4412, 0.75, 10.0 - h; close = cl)
        e = length(p.x) == length(f.x) == length(m.x) ? maximum(abs.([jx_gradient(v)[1] for v in f.y] .- (p.y .- m.y) ./ 2h)) : NaN
        @sprintf("ok, eltype %s, |dual - FD| (y) %.1e", string(eltype(f.x))[1:min(end, 40)], e)
    catch e
        "FAILS " * first(sprint(showerror, e), 200)
    end
    pr("  dual deflection on a plain airfoil, $cl: $msg")
end
a32 = Airfoil("n4412 f32", Float32.(a4412.x), Float32.(a4412.y))
for cl in (:legacy, :intersect)
    msg = try
        f = deflect_flap(a32, 0.75, 10.0; close = cl); f64 = deflect_flap(a4412, 0.75, 10.0; close = cl)
        @sprintf("ok, eltype %s, n %d (Float64 input: %d)", eltype(f.x), length(f.x), length(f64.x))
    catch e
        "FAILS " * first(sprint(showerror, e), 200)
    end
    pr("  Float32 airfoil, $cl: $msg")
end

pr("\n4. hinge outside the section (yhinge -0.3, 1.3), closing side")
for yht in (-0.3, 1.3), d in (-10.0, 10.0)
    for cl in (:legacy, :intersect)
        msg = try
            f = deflect_flap(a4412, 0.75, d; yhinge = yht, close = cl); @sprintf("ok n=%d minseg %.1e", length(f.x), minseg(f))
        catch e
            "THROWS " * first(sprint(showerror, e), 120)
        end
        pr(@sprintf("  yhinge=%+.1f d=%+5.1f %-9s %s", yht, d, cl, msg))
    end
end

pr("\n5. very large deflections on NACA 4412, hinge 0.75")
for d in (-120.0, -90.0, 90.0, 120.0, 170.0), arc in (:xfoil, :inscribed)
    msg = try
        f = deflect_flap(a4412, 0.75, d; arc = arc, close = :intersect); @sprintf("ok n=%d", length(f.x))
    catch e
        "THROWS " * first(sprint(showerror, e), 120)
    end
    pr(@sprintf("  d=%+6.1f %-9s %s", d, arc, msg))
end

pr("\n6. cost: NACA 0012 with n nodes, +10 deg (median of 5 calls, after a warm-up)")
for nn in (161, 1001, 3001, 6001)
    af = naca4_airfoil(12; n = nn)
    ts = Dict{Symbol,Float64}()
    for cl in (:legacy, :intersect)
        deflect_flap(af, 0.75, 10.0; close = cl)
        v = [(@elapsed deflect_flap(af, 0.75, 10.0; close = cl)) for _ in 1:5]; ts[cl] = sort(v)[3]
    end
    pr(@sprintf("  n=%5d legacy %.4f s  intersect %.4f s", nn, ts[:legacy], ts[:intersect]))
end

pr("\n7. inscribed arc with merge 0.1: legacy vs intersect on the closing side (max node difference, node counts)")
for (af, lab) in ((a12, "n0012"), (a4412, "n4412")), x in (0.65, 0.8), d in (-20.0, -5.0, 5.0, 20.0)
    g = deflect_flap(af, x, d; arc = :inscribed, merge = 0.1); h = deflect_flap(af, x, d; arc = :inscribed, merge = 0.1, close = :intersect)
    pr(@sprintf("  %s xh=%.2f d=%+5.1f: n %d / %d %s", lab, x, d, length(g.x), length(h.x),
                length(g.x) == length(h.x) ? @sprintf("max diff %.1e", max(maximum(abs.(g.x .- h.x)), maximum(abs.(g.y .- h.y)))) : "(node counts differ)"))
end
close(io)
