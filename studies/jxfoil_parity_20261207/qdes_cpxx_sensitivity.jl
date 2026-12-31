# Stage 7: how sensitive are the end-constraint (CPXX) designs to the speed value just outside the segment? XFOIL's single-precision
# speeds carry round-off of 1e-4 to 1e-3 there (qdes_roundoff.jl); the constraint compares a second difference across the segment's end.
#   julia --startup-file=no --project=<worktree JXfoil> qdes_cpxx_sensitivity.jl
using JXfoil, Printf
const J = JXfoil
here = @__DIR__
for (sec, al, i1, i2) in (("n4412jx.dat", 2.0, 20, 50), ("n66.dat", 2.0, 20, 55))
    af = load_airfoil(joinpath(here, "sections", sec))
    function run(d1, d2; cpxx = true)
        m = J.mixed_inverse(af; alpha = al, cpxx); J.set_mixed_segment!(m, i1, i2)
        q = J.mixed_speed(m).q
        qn = [i1 <= i <= i2 ? q[i] * (1 + 0.03 * sin(pi * (i - i1) / (i2 - i1))^2) : q[i] for i in eachindex(q)]
        qn[i1 - 1] += d1; qn[i2 + 1] += d2
        J.set_mixed_speed!(m, qn); J.mixed_airfoil!(m; iterations = 20); m
    end
    m0 = run(0.0, 0.0)
    for (d1, d2) in ((1e-4, 0.0), (0.0, 1e-4))
        m = run(d1, d2)
        @printf("%-12s speed value at node %d changed by 1e-4: free parameters move by %s; nodes by %.1e\n", sec, d1 != 0 ? i1 - 1 : i2 + 1,
                join([@sprintf("%+.2e", m.qdof[k] - m0.qdof[k]) for k in 1:4], " "), maximum(hypot.(m.x .- m0.x, m.y .- m0.y)))
    end
    n0 = run(0.0, 0.0; cpxx = false); n1 = run(1e-4, 1e-4; cpxx = false)
    @printf("%-12s without the end constraints, both changed by 1e-4: free parameters move by %s; nodes by %.1e\n", sec,
            join([@sprintf("%+.2e", n1.qdof[k] - n0.qdof[k]) for k in 1:4], " "), maximum(hypot.(n1.x .- n0.x, n1.y .- n0.y)))
end
