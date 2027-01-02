# inviscid_same.jl : rule W3, second half: lift and moment without friction of closed and open sections, all digits.   julia --project=<JXfoil> inviscid_same.jl
using JXfoil, Printf
f0 = xfoil_naca4_airfoil(15; npan = 400); nose = argmin(f0.x); own = f0.y[1] - f0.y[end]
for gap in (0., 1e-4, own), np in (160, 320), a in (0., 4., 10.)
    s = Airfoil("s", f0.x, [y + (k < nose ? .5 : k > nose ? -.5 : 0.)*(gap - own)*x for (k, (x, y)) in enumerate(zip(f0.x, f0.y))]); r = JXfoil.solve_inviscid_case(repanel_airfoil(s; npan = np), a)
    @printf("gap %.5f panels %d angle %4.1f  lift %.17g moment %.17g  sum of speeds %.17g\n", gap, np, a, r.cl, r.cm_c4, sum(r.qnode)); end
