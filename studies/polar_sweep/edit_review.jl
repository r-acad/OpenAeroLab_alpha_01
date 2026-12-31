include(joinpath(@__DIR__,"..","steady_solver","crlf_rep.jl"));const W=joinpath(ARGS[1],"apps","airfoil_web");const T=joinpath(ARGS[1],"tools","tests")
rep(joinpath(T,"fixtures","lowspeed_native_cache_probe.jl"),
"    Base.include_string(Main,beginline*block*\"flush(stdout)\",path)\n"=>"    Core.eval(Main,:(const HOST=nothing))            # the workers define it above this block: a process of their own\n    Base.include_string(Main,beginline*block*\"flush(stdout)\",path)\n")
rep(joinpath(W,"static","scripts","app.js"),
"        const prior = rows.findIndex(x => x.iteration === row.iteration);\n        if (prior >= 0) rows[prior] = mergeHistoryRows"=>
"        if (backend === \"lowspeed\" && rows.length && row.iteration < rows[rows.length-1].iteration) rows.length = 0;   // this angle is computed again from a fresh start\n        const prior = rows.findIndex(x => x.iteration === row.iteration);\n        if (prior >= 0) rows[prior] = mergeHistoryRows")
rep(joinpath(W,"src","server.jl"),
"                    elseif event == \"lbm_lattice\" && angle isa Real &&"=>"""
                    elseif event == "fresh_start" && angle isa Real          # a sweep's angle is computed again: the first attempt's fields are not its own
                        filter!(e -> !(e["backend"] == backend && e["alpha_deg"] == angle), saved_snapshots)
                        delete!(live_fields, "\$(backend):\$(@sprintf("%.6f",Float64(angle)))")
                        publish_results!()
                    elseif event == "lbm_lattice" && angle isa Real &&""",
"\"Worker process started for alpha=\$angle deg (PID \$(get(ev,\"pid\",\"?\"))).\""=>"\"Worker process (PID \$(get(ev,\"pid\",\"?\"))) runs alpha=\$angle deg.\"")
rep(joinpath(W,"src","backends","cfd_backend.jl"),
"\"Starts from the trend of the last two angles\" : \"Fresh start\""=>"\"Trend of the last two angles offered, subject to worker checks\" : \"Fresh start\"",
"&& (host.started = time())      # its turn on the GPU counts from here"=>"&& (host.gpu = true; host.started = time())      # its turn on the GPU counts from here")
rep(joinpath(W,"src","lowspeed","lowspeed_backend.jl"),
"LOWSPEED_HOST_HOLD seconds, because it keeps the shared GPU lock. A test's"=>"LOWSPEED_HOST_HOLD seconds, because it keeps the shared GPU lock; after a turn on the GPU the next process waits `pause` seconds, longer than
the interval at which other GPU jobs look for the lock. A test's",
"snapshot::String; started::Float64; trend::Vector{String}\n    LowspeedSweep() = new(nothing, nothing, nothing, nothing, \"\", 0.0, String[])"=>
"snapshot::String; started::Float64; trend::Vector{String}; gpu::Bool; pause::Float64\n    LowspeedSweep() = new(nothing, nothing, nothing, nothing, \"\", 0.0, String[], false, 90.0)",
"    s.process !== nothing && (!process_running(s.process) || s.snapshot != snap || time() - s.started > LOWSPEED_HOST_HOLD) && close_sweep!(s)\n"=>"""
    if s.process !== nothing && (!process_running(s.process) || s.snapshot != snap || time() - s.started > LOWSPEED_HOST_HOLD)
        gpu = s.gpu; close_sweep!(s)
        gpu && (t = time(); while time() - t < s.pause; AirfoilJobControl.check_cancelled(); sleep(0.2); end)
    end
""",
"    AirfoilJobControl.finish!(s.owned); wait(p); wait(drain)\n    pid > 0 && AirfoilGPULock.release_if_pid!(pid)\n    s.process = nothing\n"=>
"    s.owned === nothing || AirfoilJobControl.finish!(s.owned)\n    wait(p); wait(drain)\n    pid > 0 && AirfoilGPULock.release_if_pid!(pid)\n    s.process = s.owned = nothing; s.gpu = false\n",
"            mv(solverlog, joinpath(dir, \"solver_trend_start.log\"); force=true)\n            for f in (\"result.toml\", \"state_checkpoint.jls\", \"state_checkpoint.pbrestart\"); rm(joinpath(dir, f); force=true); end\n            p = point(; sweep)\n"=>"""
            first_try = mkpath(joinpath(dir, "trend_start"))                       # all its files: none may pass for the second run's
            for f in readdir(dir); f == "trend_start" || mv(joinpath(dir, f), joinpath(first_try, f); force=true); end
            progress(Dict("event"=>"fresh_start", "backend"=>"lowspeed", "alpha_deg"=>Float64(alpha)))
            p = point(; sweep)
""")
rep(joinpath(W,"README.md"),
"angle without a steady solution. The loads are those of single runs. In the\ntime march an angle"=>"angle without a steady solution; the first attempt's files are then in the\nangle's folder `trend_start`. The loads are those of single runs as long as\nthe steady flow is unique. Close to the stall there can be more than one, and\na sweep then follows the angles before. After 20 minutes on the GPU a sweep\npauses 90 seconds, so that other GPU jobs get a turn. In the time march an angle")
rep(joinpath(T,"lowspeed_sweep.jl"),
"            occursin(\"slow\", input) && sleep(60)\n"=>"            occursin(\"slow\", input) && sleep(60)\n            occursin(\"gpu\", input) && println(\"GPU_ACQUIRED,this test\")\n            if occursin(\"polite\", input); while !isfile(ENV[\"AIRFOIL_CANCEL_FILE\"]); sleep(0.1); end; println(\"stopped at its next step\"); end\n",
"        @test time() - t0 < 40 && s.process === nothing && isempty(token.children)\n"=>"""
        @test time() - t0 < 40 && s.process === nothing && isempty(token.children)
        polite = J.CancellationToken(; marker=joinpath(SCRATCH, "cancel"), grace_seconds=30.0); @async (sleep(6); J.cancel!(polite))      # the stop the app asks for first
        h, lh = J.with_token(() -> point("polite"), polite); @test h && occursin("stopped at its next step", read(lh, String)); B.close_sweep!(s); @test isempty(polite.children)
        s.pause = 3.0; _, l1 = point("gpu1"); @test s.gpu; s.started -= B.LOWSPEED_HOST_HOLD; t0 = time(); _, l2 = point("i"); @test time() - t0 > 3 && pid(l1) != pid(l2) && !s.gpu
        B.close_sweep!(s)
""",
"    @test isfile(joinpath(SCRATCH, \"angle\", \"3\", \"solver_trend_start.log\"))"=>"    @test isfile(joinpath(SCRATCH, \"angle\", \"3\", \"trend_start\", \"solver.log\")) && isfile(joinpath(SCRATCH, \"angle\", \"3\", \"trend_start\", \"result.toml\"))",
"    angles(name, c, sweep) = [B._lowspeed_point(c, c[\"airfoil\"][\"path\"], c[\"flow\"], a, mkpath(joinpath(SCRATCH, name, string(a))), identity, identity; sweep) for a in alphas]\n"=>"""
    pids = Dict{String,Vector{Int}}(); seen(name) = (e -> (get(e, "event", "") == "started" && push!(get!(pids, name, Int[]), e["pid"]); nothing))
    angles(name, c, sweep) = [B._lowspeed_point(c, c["airfoil"]["path"], c["flow"], a, mkpath(joinpath(SCRATCH, name, string(a))), seen(name), identity; sweep) for a in alphas]
""",
"joinpath(SCRATCH, name); log=l -> push!(logs, l)); @test"=>"joinpath(SCRATCH, name); progress=seen(name), log=l -> push!(logs, l)); @test",
"    raw(p) = B.TOML"=>"    @test all(n -> length(pids[n]) == 3 && allunique(pids[n]) == startswith(n, \"each\") && length(unique(pids[n])) in (1, 3), (\"one\", \"each\", \"trend\", \"trend_ch\", \"each_ch\"))      # one process, or one per angle\n    @test all(p -> occursin(\"PB FREEAIR START: the trend of the angles\", read(p[\"artifacts\"][\"log\"], String)), (trend[3], trend_ch[3]))      # what lowspeed_angle looks for\n    raw(p) = B.TOML",
"== \"Starts from the trend of the last two angles\""=>"== \"Trend of the last two angles offered, subject to worker checks\"")
