include(joinpath(@__DIR__,"..","steady_solver","crlf_rep.jl"));rep(joinpath(ARGS[1],"tools","tests","pbcav_steady_march.jl"),
"    # not used: nothing touched\n    c = case(; drop=0); x = fields(c)"=>
"    # a coarsened mesh above nest_cells starts from its own coarsening: the same settled loads, fewer steps on it; below, nothing changes
    n = case(; drop=0); qn = P.steady_coarse_start!(n.st, n.m, n.b, n.bc, n.cfg, n.fs, n.pv; work=n.w, wall_cap=120.0, turb_steady_tol=1e-7, min_cells=0, nest_cells=q.cells - 1)
    println(\"nested: \", P.coarse_start_line(qn)); println(\"single: \", P.coarse_start_line(q))
    @test q.nested == 0 && qn.used && qn.cells == q.cells && qn.nested == q.cells ÷ 4 && occursin(\"(these from \$(qn.nested))\", P.coarse_start_line(qn))
    @test isapprox(qn.CL, q.CL; rtol=5e-3) && isapprox(qn.CD, q.CD; rtol=2e-2)
    rn = steady(n); @test rn.outcome === :STEADY && isapprox(ra.loads.CL, rn.loads.CL; rtol=1e-6) && isapprox(ra.loads.CD, rn.loads.CD; rtol=1e-5)
    # not used: nothing touched\n    c = case(; drop=0); x = fields(c)")
