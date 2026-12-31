include(joinpath(@__DIR__,"..","steady_solver","crlf_rep.jl"));const R=ARGS[1];const T=joinpath(R,"tools","tests")
rep(joinpath(R,"solvers","pbcav_s1030","src","pbcav","src","gpu_precompile_workload.jl"),"\no = PBCav.SteadyOptions("=>"\n    o = PBCav.SteadyOptions(","\nPBCav.freeair_steady!(st, m, bc, cfg, fs; opt=o"=>"\n    PBCav.freeair_steady!(st, m, bc, cfg, fs; opt=o",
    "\n_gpu_line_sizes(be)\nPBCav.loads"=>"\n    _gpu_line_sizes(be)\n    PBCav.loads")
rep(joinpath(T,"lowspeed_sweep.jl"),
"get!(ENV, \"AIRFOIL_LOWSPEED_THREADS\", \"4\")\n"=>"get!(ENV, \"AIRFOIL_LOWSPEED_THREADS\", \"4\")\nconst LOCK = ENV[\"AIRFOIL_GPU_LOCK_DIR\"] = joinpath(mktempdir(), \"lock\")          # this test's own GPU lock\n",
"            occursin(\"slow\", input) && sleep(60)\n"=>"            if occursin(\"locks\", input); mkpath(ENV[\"AIRFOIL_GPU_LOCK_DIR\"]); write(joinpath(ENV[\"AIRFOIL_GPU_LOCK_DIR\"], \"owner.txt\"), \"Airfoil Lab low-speed CFD worker: test; pid \$(getpid()); started now\"); end\n            occursin(\"slow\", input) && sleep(60)\n",
"        polite = J.CancellationToken("=>"""
        # a stopped or crashed process cannot give the GPU back itself
        token = J.CancellationToken(); held = Ref(false); @async (timedwait(() -> ispath(LOCK), 30.0); held[] = ispath(LOCK); J.cancel!(token))
        @test_throws J.JobCancelled J.with_token(() -> point("slow_locks"), token); @test held[] && !ispath(LOCK)
        k, _ = point("dies_locks"); @test !k && !ispath(LOCK)
        polite = J.CancellationToken(""")
