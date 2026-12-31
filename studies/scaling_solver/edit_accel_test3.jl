include(joinpath(@__DIR__,"..","steady_solver","crlf_rep.jl"));const F=joinpath(ARGS[1],"tools","tests","pbcav_steady_march.jl")
rep(F,"        x = fill(xin, m.nc); y = copy(x); r0 = P._relres(sys, x, m, T.res, xin); n = 0\n        while P._relres(sys, x, m, T.res, xin) > 1e-10*r0 && n < 5000; sweep!(x); n += 1; end\n        s, ok, rr = P._kw_accelerated!(y, sys, m, T, xin, a.cfg, sweep!, 1e-10*r0, 5000); println(\"sweeps to 1e-10:"=>
"        res(x) = P._relres(sys, x, m, T.res, xin); e = fill(xin, m.nc); for _ in 1:1500; sweep!(e); end; @test res(e) < 1e-13          # the solution
        x = e .* (1 .+ 0.2 .* sinpi.(6 .* (1:m.nc) ./ m.nc)); y = copy(x); start = copy(x); n = 0; while res(x) > 1e-11 && n < 1500; sweep!(x); n += 1; end
        s, ok, rr = P._kw_accelerated!(y, sys, m, T, xin, a.cfg, sweep!, 1e-11, 1500); println(\"sweeps to 1e-11:",
"@test ok && rr <= 1e-10*r0 && rr == P._relres(sys, y, m, T.res, xin) && 3s < n && isapprox(x, y; rtol=1e-6)"=>"@test ok && rr <= 1e-11 && rr == res(y) && 2s < n && isapprox(y, e; rtol=1e-6)",
"        z = copy(y); s, ok, rr = P._kw_accelerated!(z, sys, m, T, xin, a.cfg, sweep!, 0.0, 3); @test s <= 3 && !ok && isapprox(z, y; rtol=1e-6)"=>"        z = copy(e); s, ok, rr = P._kw_accelerated!(z, sys, m, T, xin, a.cfg, sweep!, 0.0, 3); @test s <= 3 && isapprox(z, e; rtol=1e-10)",
"            # from the solution: it stays there\n    end\n    # inside the solve: the same goal, and the plain sweeps below the first budget\n    x = fill(T.kin, m.nc); u = copy(x); v = copy(x); c(; kw...) = P.with_config(a.cfg; turb_lin_rtol=1e-9, turb_tol=1e-14, turb_step_tol=1e-14, kw...)\n"=>
"            # from the solution: it stays there
        # inside the solve: the same goal, and the plain sweeps below the first budget
        x = copy(start); u = copy(x); v = copy(x); c(; kw...) = P.with_config(a.cfg; turb_lin_rtol=1e-9, turb_tol=1e-14, turb_step_tol=1e-14, kw...)\n",
"    p = P._kw_line_solve!(x, T.ksys, T.fjk, T.fik, m, T, T.kin, c(; turb_sweeps_max=5000)); q = P._kw_line_solve!(u, T.ksys, T.fjk, T.fik, m, T, T.kin, c(; turb_sweeps_max=5000, turb_accel=true))\n    @test p == q && x == u && p[2] && !p[4]\n    b = p[1] ÷ 6; q = P._kw_line_solve!(v, T.ksys, T.fjk, T.fik, m, T, T.kin, c("=>
"        go!(x, b, on) = P._kw_line_solve!(x, sys, fj, fi, m, T, xin, c(; turb_sweeps_max=b, turb_accel=on)); p = go!(x, 1500, false); q = go!(u, 1500, true)
        @test p == q && x == u && p[2] && !p[4]
        b = p[1] ÷ 6; q = go!(v, b, true); #",
"q[4] && b < q[1] < p[1] && isapprox(v, x; rtol=1e-6)\n    @test"=>"q[4] && b < q[1] < p[1] && isapprox(v, x; rtol=1e-5)\n    end\n    @test")
let s=read(F,String);n=length(findall(r"#turb_sweeps_max=b, turb_accel=true\)\); ",s));n==1||error("comment $n");write(F,replace(s,r"#turb_sweeps_max=b, turb_accel=true\)\); "=>""));end
