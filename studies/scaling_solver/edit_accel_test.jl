include(joinpath(@__DIR__,"..","steady_solver","crlf_rep.jl"));rep(joinpath(ARGS[1],"tools","tests","pbcav_steady_march.jl"),
"@testset \"a stop in the acceleration, the checkpoint and the continued run\" begin\n"=>
"@testset \"the accelerated sweeps of the k and omega solves\" begin
    a = case(; drop=0); steady(a; max_steps=12); T = a.w.turb; m = a.m
    for (sys, fj, fi, xin) in ((T.ksys, T.fjk, T.fik, T.kin), (T.wsys, T.fjw, T.fiw, T.win))
        P.line_tridiag!(fj, sys, m); P.line_tridiag!(fi, sys, m); sweep!(x) = (P.line_gs_sweep!(x, sys, m, fj, T.rw, T.zw); P.line_gs_sweep!(x, sys, m, fi, T.rw, T.zw))
        x = fill(xin, m.nc); y = copy(x); r0 = P._relres(sys, x, m, T.res, xin); n = 0
        while P._relres(sys, x, m, T.res, xin) > 1e-10*r0 && n < 5000; sweep!(x); n += 1; end
        s, ok, rr = P._kw_accelerated!(y, sys, m, T, xin, a.cfg, sweep!, 1e-10*r0, 5000); println(\"sweeps to 1e-10: \$n plain, \$s accelerated\")
        @test ok && rr <= 1e-10*r0 && rr == P._relres(sys, y, m, T.res, xin) && s < n && isapprox(x, y; rtol=1e-7)
        z = copy(y); s, ok, rr = P._kw_accelerated!(z, sys, m, T, xin, a.cfg, sweep!, 0.0, 3); @test s <= 3 && !ok && isapprox(z, y; rtol=1e-7)            # from the solution: it stays there
    end
    # inside the solve: the same goal, and the plain sweeps below the first budget
    x = fill(T.kin, m.nc); u = copy(x); v = copy(x); c(; kw...) = P.with_config(a.cfg; turb_lin_rtol=1e-9, turb_tol=1e-14, turb_step_tol=1e-14, kw...)
    p = P._kw_line_solve!(x, T.ksys, T.fjk, T.fik, m, T, T.kin, c(; turb_sweeps_max=2000)); q = P._kw_line_solve!(u, T.ksys, T.fjk, T.fik, m, T, T.kin, c(; turb_sweeps_max=2000, turb_accel=true))
    @test p == q && x == u && p[2] && !p[4]
    b = max(1, p[1] ÷ 6); q = P._kw_line_solve!(v, T.ksys, T.fjk, T.fik, m, T, T.kin, c(; turb_sweeps_max=b, turb_accel=true)); @test q[2] && q[4] && b < q[1] < p[1] && isapprox(v, x; rtol=1e-6)
    @test !P.PBConfig(; mu=1.0, dt=1.0).turb_accel
end

@testset \"a stop in the acceleration, the checkpoint and the continued run\" begin\n")
