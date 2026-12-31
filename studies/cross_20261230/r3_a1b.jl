# r3_a1b.jl : R3 step 1, A1: the older reader and the low-speed rule with every panel cut into m parts (edge speed linear between the nodes)
include("r3_read.jl")
cut(x, y, u, m) = ([x[1]; [(1-j/m)*x[k-1] + j/m*x[k] for k in 2:length(x) for j in 1:m]], [y[1]; [(1-j/m)*y[k-1] + j/m*y[k] for k in 2:length(x) for j in 1:m]], [u[1]; [(1-j/m)*u[k-1] + j/m*u[k] for k in 2:length(x) for j in 1:m]])
println("upper surface      XFOIL    older reader, panels in 1, 2, 4, 8, 16, 32 parts                low-speed rule, 1 and 8 parts")
for (n, t) in (("x00", .1476), ("x10", .2993), ("x15", .3076), ("n66a2", .6974), ("n66a4", .2368))
    M = startswith(n, "n") ? .02 : .15; x, y, u = dump(n); @printf("%-8s         %.4f   ", n, t)
    for m in (1, 2, 4, 8, 16, 32); q = cut(x, y, u, m); r = Old.en_transition(q[1], q[2], [cpof(abs(v), M) for v in q[3]]; mach=M, re=3e6, ncrit=9.0); @printf("%.4f%s ", r.upper, r.how_upper == "N" ? "" : "s"); end
    for m in (1, 8); @printf("  %.4f", low(cut(x, y, u, m)...; re=3e6)[1][1]); end; println()
end
