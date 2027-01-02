# starts410.jl : the four re-solves of viscal_derivatives one by one: lift, transition stations and transition, against the plain answer; the derivative of each.   julia --project=<JXfoil> starts410.jl [lifts]
include(joinpath(@__DIR__, "..", "..", "TEMP_DELETEABLE", "ld1", "solvers", "low_speed_design", "section.jl"))
include(joinpath(@__DIR__, "..", "..", "memory", "project_docs", "_records", "2027-01-01_reviews", "L", "cases.jl"))
const J = JXfoil; const f0 = section(zeros(NV)); const n0 = length(f0.x); const dT, dB = directions(f0)
function starts(r, a)
    af = Airfoil("s", f0.x, f0.y); m = JX_MODEL; inv = J.solve_inviscid_case(af, a; mach=0.); fl = J._viscal_trip_flow(J._xfoil_bl_flow_params(float(RE); minf=0., model=m, hvrat=m.hvrat), float(RE), m, 1., 1.)
    topo = J._xfoil_bl_topology_f32(inv); u, l, w, tr = J._mrchue_initial_march_with_wake(inv, topo; flow=fl, model=m, ncrit=NCRIT); dij = J._qdcalc_full(inv, tr)
    sc = J._validated_continuation_seed(r, J.SurfaceStations(:upper, u.x, u.xc, u.ue), J.SurfaceStations(:lower, l.x, l.xc, l.ue)); su, sl = J._continuation_seed_pair(sc, u, l; flow=fl, model=m)
    mar(s) = J._march_surface(J._surface_stations(s); flow=fl, model=m, ncrit=NCRIT, tol=1e-6, max_iter=20, seed=s, preserve_seed_transition=true, solve_similarity_station=true)
    for (rest, re) in ((false, false), (false, true), (true, false), (true, true)), tol in (1e-4, 1e-6)
        o = Ref{Any}(nothing); v = J._viscal_solve(inv, topo, dij, rest ? u : mar(su), rest ? l : mar(sl); flow=fl, model=m, ncrit=NCRIT, max_iter=tol < 1e-5 ? 300 : 80, tol=tol, wake_trace=tr, wake_march=w, transition_recheck=re, state_ref=o)
        o[] === nothing && (println("   rest $rest recheck $re tol $tol: nothing"); continue); s = o[]
        where_(is) = (x = J._viscal_transition_xsi(s, is; flow=fl, ncrit=float(NCRIT)); k = s.itran[is]; @sprintf("station %d of %d, transition %.6f in %.6f to %.6f%s", k, s.iblte[is], x, s.xssi[max(k-1, 1), is], s.xssi[min(k, size(s.xssi, 1)), is], s.xssi[k-1, is] <= x <= s.xssi[k, is] ? "" : " OUTSIDE"))
        @printf("   rest %-5s recheck %-5s tol %.0e  %-9s lift %.8f  (%+.1e)  upper %s | lower %s\n", rest, re, tol, v.converged ? "converged" : "NOT", v.cl, v.cl - r.cl, where_(1), where_(2))
    end
end
for cl in (isempty(ARGS) ? (.410, .398, .402) : parse.(Float64, ARGS))
    q = jx(zeros(NV), cl); r = q.r; @printf("lift %.3f: angle %.8f lift %.8f transition %.6f %.6f stations %s, x of the upper ones about it %s\n", cl, q.a, r.cl, r.top_xtr, r.bot_xtr, stations(r), join([@sprintf("%.6f", x) for x in r.upper.x[stations(r)[2].+(-1:2)]], " ")); starts(r, q.a); flush(stdout)
end
