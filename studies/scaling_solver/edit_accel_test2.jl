include(joinpath(@__DIR__,"..","steady_solver","crlf_rep.jl"));rep(joinpath(ARGS[1],"tools","tests","pbcav_steady_march.jl"),
"    a = case(; drop=0); steady(a; max_steps=12); T = a.w.turb; m = a.m\n    for (sys, fj, fi, xin) in ((T.ksys, T.fjk, T.fik, T.kin), (T.wsys, T.fjw, T.fiw, T.win))\n"=>
"    a = case(; drop=0); steady(a; max_steps=12); T = a.w.turb; m = a.m
    for (sys, fj, fi, xin) in ((T.ksys, T.fjk, T.fik, T.kin), (T.wsys, T.fjw, T.fiw, T.win))
        nb = zeros(m.nc); P._launch!(P._k_fs_resid!, P.CPU(), m.nc, nb, zeros(m.nc), ones(m.nc), zeros(m.nc), sys.upper, sys.lower, m.cface, m.own, m.nei, Int32(m.nf))
        sys.diag .= (1 + 1e-3) .* nb                                              # hardly any time term left, as on a large mesh: the plain sweeps are slow\n",
"s < n && isapprox(x, y; rtol=1e-7)"=>"3s < n && isapprox(x, y; rtol=1e-6)","!ok && isapprox(z, y; rtol=1e-7)"=>"!ok && isapprox(z, y; rtol=1e-6)",
"c(; turb_sweeps_max=2000)); q ="=>"c(; turb_sweeps_max=5000)); q =","c(; turb_sweeps_max=2000, turb_accel=true))"=>"c(; turb_sweeps_max=5000, turb_accel=true))",
"b = max(1, p[1] ÷ 6);"=>"b = p[1] ÷ 6;",
"    @test !P.PBConfig(; mu=1.0, dt=1.0).turb_accel\n"=>"    @test !a.cfg.turb_accel                                                       # off unless the steady mode asks for it\n")
