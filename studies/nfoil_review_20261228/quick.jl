# quick.jl <case> <form>: the free polar without the audit of converged solutions (converged_branch_verify=false), against results/free_<case>_<form>.csv: same answers, how much faster?
using JXfoil, Printf; include("cases.jl"); const c, form = ARGS[1], ARGS[2]; file, re, xu, xl = CASES[c][1:4]; ga, gb, k = FORMS[form]; JXfoil.RF.ga = ga; JXfoil.RF.gb = gb; JXfoil.RF.klag = k
f = JXfoil.Airfoil(c, pts(file)...); B = [parse.(Float64, split(l, ",")) for l in readlines("results/free_$(c)_$form.csv")[2:end]]; const M = JXfoil.BLModelParams(); const FL = JXfoil._viscal_trip_flow(nothing, re, M, min(xu, 1.), min(xl, 1.), 0.)   # as the public function does
go(a, S) = JXfoil._viscal_speed_limit_check(JXfoil._solve_coupled_case_viscal_impl(f, a; reynolds=re, ncrit=9., model=M, flow=FL, converged_branch_verify=false, continuation_seed=S)[1], FL)
go(0., nothing); o = open("results/quick_$(c)_$form.csv", "w"); println(o, "alpha,cl,cd,conv,seconds,cl_full,cd_full,conv_full,seconds_full")
let S = nothing; for b in B; t = time(); r = try go(b[1], S) catch e; nothing end; dt = time() - t; r === nothing && (println(o, "$(b[1]),NaN,NaN,0,$dt,$(b[2]),$(b[3]),$(b[7]),$(b[8])"); continue)
    @printf(o, "%.2f,%.5f,%.6f,%d,%.3f,%.5f,%.6f,%d,%.1f\n", b[1], r.cl, r.cd, r.provenance.converged, dt, b[2], b[3], b[7], b[8]); r.provenance.converged && (S = r); end; end; close(o)
