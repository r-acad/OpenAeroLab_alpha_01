# r3_a1.jl : why the two rules differ by 0.0089 on n66a4's upper surface (R3 step 1, A1): the nose. The new rule on XFOIL's nodes and with the older reader's 16 parts there
include("r3_read.jl")
for n in ("x00", "x15", "n66a2", "n66a4")
    m = startswith(n, "n") ? .02 : .15; x, y, u = dump(n); q = fine(x, y, u); a = old(x, y, u; m, re=3e6); r1 = Old.en_transition(x, y, [cpof(abs(v), m) for v in u]; mach=m, re=3e6, ncrit=9.0)
    b = low(x, y, u; re=3e6); c = low(q...; re=3e6); @printf("%-6s upper: older, 16 parts %.4f, as it is %.4f (%s) | low-speed, as it is %.4f, 16 parts %.4f\n", n, a[1][1], r1.upper, r1.how_upper, b[1][1], c[1][1])
end
x, y, u = dump("n66a4"); S = vcat(0.0, cumsum(hypot.(diff(x), diff(y)))); k = findfirst(i -> u[i]*u[i+1] <= 0, 1:length(u)-1); println("n66a4, nodes around the stagnation point (x, y, speed):"); for i in k-2:k+9; @printf("  %.5f %+.5f  %+.4f\n", x[i], y[i], u[i]); end
