# edge.jl : how the lift with friction depends on the opening of the trailing edge and on the panels (side trial for N4, PLAN.md)
include("count.jl")
closed(f) = (g = f.y[1] - f.y[end]; i = argmin(f.x); Airfoil(f.name, f.x, [y - (k < i ? .5 : k > i ? -.5 : 0.)*g*x for (k, (x, y)) in enumerate(zip(f.x, f.y))]))
opened(f, g) = (i = argmin(f.x); Airfoil(f.name, f.x, [y + (k < i ? .5 : k > i ? -.5 : 0.)*g*x for (k, (x, y)) in enumerate(zip(f.x, f.y))]))
open(joinpath(@__DIR__, "results", "edge.txt"), "w") do io
    for (s, f, re, a) in (("0015", n4(15), 3e6, 4.), ("0012", n4(12), 3e6, 4.), ("C97_1", points(C97), 8.18e6, 0.)), t in (.05, 1.)
        c = closed(f); @printf(io, "%s, %g degrees, %s, own gap %.5f\n", s, a, t < 1 ? "strips" : "free", f.y[1] - f.y[end])
        for g in (0., 1e-4, 3e-4, 1e-3, 2e-3, 3.15e-3); R = [try split(row(opened(c, g), re, a, t, n, q), ',') catch; fill("-", 12) end for (n, q) in ((160, .15), (160, 1.2), (320, 1.2))]
            println(io, @sprintf("   gap %.5f  ", g), join(["lift $(r[5]) drag $(r[6])$(r[11] == "true" ? "" : " NOT SETTLED")" for r in R], " | ")); flush(io); end
    end
end
