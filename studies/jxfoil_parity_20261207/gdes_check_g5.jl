using JXfoil, Printf
g4 = naca4_airfoil(4412); gapof(b) = hypot(b.x[1] - b.x[end], b.y[1] - b.y[end])
z = set_te_gap(g4, 0.0); @printf("closed %.3e; reopened 0.01 -> %.8f; te angle %.3f deg\n", gapof(z), gapof(set_te_gap(z, 0.01)), geometry_parameters(z).te_angle * 180 / pi)
