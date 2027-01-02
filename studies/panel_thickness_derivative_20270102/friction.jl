# friction.jl : references for the test of moment and state (review L, finding L2): derivative of the friction along the surface, the integral of c_f over the arc of both sides, by thickness, camber
# and incidence; in the copy wholly in double precision made from 8b8047f (twin.jl), beside central differences there, and in the package.   julia --project=<package> friction.jl
using JXfoil, Printf
along(s, c) = sum((s[i+1] - s[i])*(c[i+1] + c[i])/2 for i in 1:length(s)-1); friction(g) = sum(along(viscal_side_cf(g.state, k; flow = g.flow)...) for k in 1:2)
for (code, re, a, strips) in ((12, 6e6, 4., false), (4412, 3e6, 2., false), (12, 6e6, 10., true), (4412, 3e6, 8., true))
    f = naca4_airfoil(code); m = length(f.x); bow = .01 .* sin.(pi .* clamp.(f.x, 0, 1)); mean(x) = code == 12 ? 0. : x < .4 ? .04/.16*(.8x - x^2) : .04/.36*(.2 + .8x - x^2); thick = f.y .- mean.(f.x); kw = (; reynolds = re, ncrit = 9., (strips ? (xtr_top = .1, xtr_bot = .1) : (;))...)
    at(h) = (s = Airfoil(f.name, f.x, f.y .+ h[1] .* thick .+ h[2] .* bow); al = a + h[3]; viscal_derivatives(dual_airfoil(s, zeros(m, 2), hcat(thick, bow); extra = 1), dual_scalar(al, 3, 3), solve_coupled_case_viscal(s, al; kw...); kw...)); g = at((0., 0., 0.)); d = jx_gradient(friction(g)); dm = jx_gradient(g.cm)
    q(k, h) = (e = ntuple(i -> i == k ? h : 0., 3); p = at(e); n = at(map(-, e)); (jx_value(friction(p)) - jx_value(friction(n)))/2h); Q = "diff" in ARGS ? [q(k, h) for k in 1:3, h in (1e-4, 1e-5)] : zeros(3, 2)
    @printf("NACA %04d %g deg %s: friction %.8f by thickness, camber, incidence %.8f %.8f %.8f; moment %.6f %.6f %.6f; differences 1e-4: %.8f %.8f %.8f, 1e-5: %.8f %.8f %.8f\n", code, a, strips ? "strips" : "free", jx_value(friction(g)), d..., dm..., Q[:, 1]..., Q[:, 2]...); flush(stdout); end
