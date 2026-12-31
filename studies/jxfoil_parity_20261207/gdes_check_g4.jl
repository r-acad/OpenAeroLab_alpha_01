using JXfoil, Printf
g4 = naca4_airfoil(4412); a = set_te_gap(g4, 0.01; blend = 0.5)
for i in (1, 2, 41, 81, 121, 160, 161); @printf("%d %.8f %.8e\n", i, a.x[i], a.y[i]); end
@printf("gap %.8f\n", hypot(a.x[1] - a.x[end], a.y[1] - a.y[end]))
b = set_te_gap(a, 0.004; blend = 0.3); @printf("gap2 %.12f\n", hypot(b.x[1] - b.x[end], b.y[1] - b.y[end]))
@printf("4412 end points: %.10f %.10f | %.10f %.10f\n", g4.x[1], g4.y[1], g4.x[end], g4.y[end])
