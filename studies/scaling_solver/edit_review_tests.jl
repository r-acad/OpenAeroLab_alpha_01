include(joinpath(@__DIR__,"..","steady_solver","crlf_rep.jl"))
const T=joinpath(ARGS[1],"tools","tests")
rep(joinpath(T,"pbcav_steady_march.jl"),
"        @test occursin(\"on the full mesh\", P.coarse_start_line(q))\n    end\n"=>
"        @test occursin(\"on the full mesh\", P.coarse_start_line(q))\n    end\n" *
"    # the limits and a stop count for the whole start, the coarser mesh's own start included: refused, never an error, nothing touched\n" *
"    slow = Ref(true); nap(a...; kw...) = (slow[] && (slow[] = false; sleep(1.5)); nothing); asked = Ref(0); stop(_) = (asked[] += 1; true)\n" *
"    for (kw, why, most) in ((; max_steps=5) => (\"used up\", 5), (; wall_cap=1.0, on_step=nap) => (\"used up\", typemax(Int)), (; stop_requested=stop) => (\"stopped\", 1)) .|> (p -> (p[1], p[2]...))\n" *
"        q = P.steady_coarse_start!(c.st, c.m, c.b, c.bc, c.cfg, c.fs, c.pv; work=c.w, wall_cap=120.0, turb_steady_tol=1e-7, min_cells=0, nest_cells=1000, kw...)\n" *
"        @test !q.used && occursin(why, q.why) && q.steps <= most && q.nested == 0 && !isempty(q.nested_why)\n" *
"        @test fields(c) == x && far(c) == f && c.pv.G == G && isempty(c.pv.hist)\n" *
"    end\n" *
"    @test occursin(\"was not used: why not\", P.coarse_start_line((; qn..., nested=0, nested_why=\"why not\")))\n" *
"    @test P._mg_refusal(ArgumentError(\"mg_refresh!: the coarsest operator (9 cells) is not positive definite (refused)\")) && !P._mg_refusal(ArgumentError(\"refused\"))\n")
rep(joinpath(T,"lowspeed_sweep.jl"),
"# a stopped or crashed process cannot give the GPU back itself\n"=>
"# the lock: a second request of one process waits, as the workbench server's runs do; only a process that says once is refused at once\n" *
"lk = B.AirfoilGPULock.acquire!(\"one\"; io=devnull); t0 = time(); @test_throws \"waited\" B.AirfoilGPULock.acquire!(\"two\"; io=devnull, poll=0.5, max_wait=1.0); @test time() - t0 >= 1\n" *
"t0 = time(); @test_throws \"already holds\" B.AirfoilGPULock.acquire!(\"two\"; io=devnull, poll=5.0, once=true); @test time() - t0 < 4 && ispath(LOCK) && B.AirfoilGPULock.release!(lk) && !ispath(LOCK)\n" *
"# a stopped or crashed process cannot give the GPU back itself\n")
