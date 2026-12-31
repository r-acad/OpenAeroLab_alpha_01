# prof.jl: where one JXfoil solve spends its time (NACA 4412, one thread): wall time, Newton iterations and the top functions
using JXfoil, Profile, Printf; include("cases.jl"); f = JXfoil.Airfoil("naca4412", pts(CASES["naca4412"][1])...)
go(a; k...) = JXfoil.solve_coupled_case_viscal(f, a; reynolds=3e6, ncrit=9., k...)
r = go(4.); for a in (4., 5., 6.); t = @elapsed q = go(a); u = @elapsed w = go(a; continuation_seed=r); s = @elapsed z = go(a; continuation_seed=r, transition_recheck=false, restart_on_nonconverged=false)
    @printf("%g deg: cold %.2f s (%d it), from the previous angle %.2f s (%d it), without re-checks %.2f s (%d it); cl %.5f %.5f %.5f\n", a, t, q.coupling_iterations, u, w.coupling_iterations, s, z.coupling_iterations, q.cl, w.cl, z.cl); println("   ", w.provenance); end
i = @elapsed JXfoil.solve_inviscid_case(f, 5.); @printf("inviscid %.3f s\n", i)
Profile.clear(); Profile.init(n=10^7, delay=0.002); @profile go(5.; continuation_seed=r); io = IOBuffer(); Profile.print(IOContext(io, :displaysize => (200, 170)); format=:flat, sortedby=:count, mincount=60, noisefloor=0); L = split(String(take!(io)), "\n"); foreach(println, L[max(1, end-45):end])
