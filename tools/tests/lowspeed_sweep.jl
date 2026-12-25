# One process for the angles of a low-speed sweep (apps/airfoil_web/src/workers/lowspeed_host.jl): the app's side of it, with a stand-in
# for the solver's process, then the real one on the smoke mesh against a process per angle. CPU, about four minutes.
#   julia --startup-file=no --threads=2 --project=third_party/JXfoil tools/tests/lowspeed_sweep.jl
using Test, TOML, Serialization, Printf
const ROOT = normpath(joinpath(@__DIR__, "..", ".."))
get!(ENV, "AIRFOIL_LOWSPEED_THREADS", "4")
const LOCK = ENV["AIRFOIL_GPU_LOCK_DIR"] = joinpath(mktempdir(), "lock")          # this test's own GPU lock
include(joinpath(ROOT, "apps", "airfoil_web", "src", "backends", "cfd_backend.jl")); const B = CFDBackend; const J = B.AirfoilJobControl
const SCRATCH = mktempdir(mkpath(joinpath(get(ENV, "LUDWIG_PRIVATE_ROOT", normpath(joinpath(ROOT, "..", "02_PRIVATE_PROJECT_DEVELOPMENT"))), "TEMP_DELETEABLE", "lowspeed_sweep_tests")))

@testset "requests, answers, a failed angle and a stop" begin
    host = joinpath(SCRATCH, "host.jl")
    write(host, """
        println("HOST_READY"); flush(stdout)
        for line in eachline(stdin)
            _, worker, input = split(line, '\\t'); println("pid ", getpid(), " ", basename(input)); flush(stdout)
            if occursin("locks", input); mkpath(ENV["AIRFOIL_GPU_LOCK_DIR"]); write(joinpath(ENV["AIRFOIL_GPU_LOCK_DIR"], "owner.txt"), "Airfoil Lab low-speed CFD worker: test; pid \$(getpid()); started now"); end
            occursin("slow", input) && sleep(60)
            occursin("gpu", input) && println("GPU_ACQUIRED,this test")
            if occursin("polite", input); while !isfile(ENV["AIRFOIL_CANCEL_FILE"]); sleep(0.1); end; println("stopped at its next step"); end
            occursin("dies", input) && exit(7)
            bad = occursin("bad", input); bad && println("ERROR: a refused angle")
            println("POINT_DONE,", bad ? 1 : 0); flush(stdout); bad && break
        end
        """)
    withenv("AIRFOIL_LOWSPEED_HOST" => host) do
        s = B._lowspeed_sweep("lowspeed", [0.0, 2.0]); @test s isa B.LowspeedSweep
        @test B._lowspeed_sweep("lowspeed", [0.0]) === nothing && B._lowspeed_sweep("transonic", [0.0, 2.0]) === nothing
        @test withenv(() -> B._lowspeed_sweep("lowspeed", [0.0, 2.0]), "AIRFOIL_LOWSPEED_WORKER" => "x.jl") === nothing
        snap = first(B._lowspeed_snapshot_check()); events = Dict[]; pid(log) = parse(Int, split(read(log, String))[2])
        point(name) = (log = joinpath(SCRATCH, name * ".log"); (B._log_process(B._lowspeed_cmd(snap, name * ".toml"), log, e -> push!(events, e), _ -> nothing, "lowspeed", 0.0; sweep=(s, snap)), log))
        a, la = point("a"); b, lb = point("b"); @test a && b && pid(la) == pid(lb)                    # one process, a log per angle
        @test read(lb, String) == "pid $(pid(lb)) b.toml\n"
        c, lc = point("bad"); @test !c && pid(lc) == pid(la) && s.process === nothing                 # a failed angle ends the process
        @test B._solver_failure_summary(lc) == "a refused angle"
        d, ld = point("d"); @test d && pid(ld) != pid(la)                                              # the next one starts another
        e, _ = point("dies"); @test !e && s.process === nothing
        f, lf = point("f"); s.started -= B.LOWSPEED_HOST_HOLD; g, lg = point("g"); @test f && g && pid(lf) != pid(lg)       # the GPU's turn for others
        B.close_sweep!(s); @test s.process === nothing; B.close_sweep!(s)
        token = J.CancellationToken(); t0 = time(); @async (sleep(6); J.cancel!(token))
        @test_throws J.JobCancelled J.with_token(() -> point("slow"), token)
        @test time() - t0 < 40 && s.process === nothing && isempty(token.children)
# the lock: a second request of one process waits, as the workbench server's runs do; only a process that says once is refused at once
lk = B.AirfoilGPULock.acquire!("one"; io=devnull); t0 = time(); @test_throws "waited" B.AirfoilGPULock.acquire!("two"; io=devnull, poll=0.5, max_wait=1.0); @test time() - t0 >= 1
t0 = time(); @test_throws "already holds" B.AirfoilGPULock.acquire!("two"; io=devnull, poll=5.0, once=true); @test time() - t0 < 4 && ispath(LOCK) && B.AirfoilGPULock.release!(lk) && !ispath(LOCK)
# a stopped or crashed process cannot give the GPU back itself
token = J.CancellationToken(); held = Ref(false); @async (timedwait(() -> ispath(LOCK), 30.0); held[] = ispath(LOCK); J.cancel!(token))
@test_throws J.JobCancelled J.with_token(() -> point("slow_locks"), token); @test held[] && !ispath(LOCK)
k, _ = point("dies_locks"); @test !k && !ispath(LOCK)
polite = J.CancellationToken(; marker=joinpath(SCRATCH, "cancel"), grace_seconds=30.0); @async (sleep(6); J.cancel!(polite))      # the stop the app asks for first
        h, lh = J.with_token(() -> point("polite"), polite); @test h && occursin("stopped at its next step", read(lh, String)); B.close_sweep!(s); @test isempty(polite.children)
        s.pause = 3.0; _, l1 = point("gpu1"); @test s.gpu; s.started -= B.LOWSPEED_HOST_HOLD; t0 = time(); _, l2 = point("i"); @test time() - t0 > 3 && pid(l1) != pid(l2) && !s.gpu
        B.close_sweep!(s)
    end
end

include(joinpath(ROOT, "apps", "airfoil_web", "src", "workers", "lowspeed_trend.jl"))
@testset "the line through two states" begin
    mutable struct Probe; rho; ux; t; nstep; end
    fields = (:rho, :ux); file(name, a, r, u; same="this case") = (p = joinpath(SCRATCH, name * ".jls"); open(io -> serialize(io, Dict{String,Any}("alpha_deg" => a, "gamma" => 0.1a, "case" => same, "rho" => r, "ux" => u)), p, "w"); p)
    same(s) = s["case"] == "this case" || error("another case"); blank() = Probe(zeros(3), zeros(3), 5.0, 7)
    go(files, a) = (st = blank(); q = LowspeedTrend.trend_state!(st, files, a, fields, same); (st, q))
    a = file("t2", 2.0, [1.0, 2.0, 1e-8], [1.0, 0.0, -1.0]); b = file("t0", 0.0, [2.0, 1.0, 1e-6], [0.0, 0.5, -3.0])
    st, q = go([a, b], 4.0)
    @test st.rho ≈ [0.5, 4.0, 1e-10] && st.ux ≈ [2.0, -0.5, 1.0] && q.gamma ≈ 0.4 && q.from == [0.0, 2.0] && st.t == 0 && st.nstep == 0        # positive fields stay positive
    @test go([a, b], 3.0)[1].ux ≈ [1.5, -0.25, 0.0]                                                                                              # unequal steps
    for bad in (() -> go([a, b], 6.0), () -> go([a, b], 1.0), () -> go([a, a], 4.0), () -> go([a], 4.0), () -> go([a, file("other", 0.0, [2.0, 1.0, 1.0], zeros(3); same="another")], 4.0),
                () -> go([a, file("size", 0.0, ones(2), zeros(3))], 4.0), () -> go([a, file("nan", 0.0, ones(3), [NaN, 0.0, 0.0])], 4.0))
        @test_throws Exception bad()
    end
end

@testset "when an angle starts from the trend, and what follows a trend that does not converge" begin
    steady, time_march = Dict("march" => "steady"), Dict{String,Any}(); s = B.LowspeedSweep(); d(i) = (p = mkpath(joinpath(SCRATCH, "start", string(i))); write(joinpath(p, "state_checkpoint.jls"), "x"); p)
    @test B._lowspeed_start(steady, d(1), false, s) == (nothing, String[]) && B._lowspeed_start(steady, d(1), false, nothing) == (nothing, String[])  # the neighbour alone: a fresh start
    @test B._lowspeed_start(time_march, d(1), false, s) == (joinpath(d(1), "state_checkpoint.jls"), String[])                                       # the time march as before
    s.trend = [d(2), d(1)]; @test basename.(dirname.(B._lowspeed_start(steady, d(2), false, s)[2])) == ["2", "1"]
    @test B._lowspeed_start(steady, d(1), true, s)[1] !== nothing; @test_throws ArgumentError B._lowspeed_start(steady, joinpath(SCRATCH, "none"), true, s)
    M = Module(:Stub); Core.eval(M, :(using TOML, Printf))                                    # lowspeed_angle's own text around a stand-in for the solve
    src = read(joinpath(ROOT, "apps", "airfoil_web", "src", "lowspeed", "lowspeed_backend.jl"), String); i = first(findfirst("function lowspeed_angle(", src)); j = last(findnext("\nend", src, i))
    Core.eval(M, :(CALLS = []; PLAN = Dict(); AirfoilJobControl = $(B.AirfoilJobControl); _deliver_log(log, t) = log(t); _next_warm_start = $(B._next_warm_start)))
    Core.eval(M, quote
        function _lowspeed_point(case, path, flow, alpha, dir, progress, log, warmdir=nothing; warm_required=false, sweep=nothing)
            from = length(sweep.trend) == 2 ? [0.0, 1.0] : Float64[]; push!(CALLS, (alpha, !isempty(from))); get(PLAN, alpha, :good) === :no_gpu && error("no GPU"); how = isempty(from) ? :good : get(PLAN, alpha, :good)
            write(joinpath(dir, "solver.log"), isempty(from) ? "" : "PB FREEAIR START: the trend of the angles 0 and 1 deg\n", string(how)); how === :crash && error("crashed")
            open(io -> TOML.print(io, Dict("trend_from" => from, "outcome" => how === :late ? "INCOMPLETE" : how === :good ? "STEADY" : "NOT_REACHED")), joinpath(dir, "result.toml"), "w")
            write(joinpath(dir, "state_checkpoint.jls"), "x")
            Dict{String,Any}("status" => how === :good ? "completed" : "not_converged", "cl" => 1.0, "cd" => 0.01, "cm" => 0.0, "diagnostics" => Dict{String,Any}("time_mode" => "steady",
                "convergence_guard" => Dict("status" => how === :good ? "solver_steady_stop" : "failed"), "steady_assessment" => Dict("converged" => how === :good)))
        end
    end)
    Base.include_string(M, replace(src[i:j], "\r\n" => "\n"))
    merge!(M.PLAN, Dict(3.0 => :bad, 6.0 => :crash, 9.0 => :late)); s = B.LowspeedSweep(); logs = String[]
    pts = [Base.invokelatest(M.lowspeed_angle, Dict(), "", Dict(), Float64(a), mkpath(joinpath(SCRATCH, "angle", string(a))), identity, l -> push!(logs, l); sweep=s) for a in 0:10]
    # fresh, fresh, trend, trend that fails and again fresh, one more fresh, trend, ...; a run that used up its time is not repeated
    @test M.CALLS == [(0.0, false), (1.0, false), (2.0, true), (3.0, true), (3.0, false), (4.0, false), (5.0, true), (6.0, true), (6.0, false), (7.0, false), (8.0, true), (9.0, true), (10.0, false)]
    @test [p["status"] for p in pts] == [i == 9 ? "not_converged" : "completed" for i in 0:10] && length(logs) == 2
    @test isfile(joinpath(SCRATCH, "angle", "3", "trend_start", "solver.log")) && isfile(joinpath(SCRATCH, "angle", "3", "trend_start", "result.toml")) && read(joinpath(SCRATCH, "angle", "3", "solver.log"), String) == "good"
    # an angle that fails without having started from the trend (the time march, a refused flap, the GPU not free) is reported, not repeated
    merge!(M.PLAN, Dict(11.0 => :no_gpu)); s.trend = [d(2), d(1)]; empty!(M.CALLS)
    @test_throws "no GPU" Base.invokelatest(M.lowspeed_angle, Dict(), "", Dict(), 11.0, mkpath(joinpath(SCRATCH, "angle", "11")), identity, identity; sweep=s)
    @test length(M.CALLS) == 1 && isempty(s.trend)
end

@testset "the solver: the same digits as with a process per angle, the same loads from the trend" begin
    sharp = joinpath(ROOT, "solvers", "pbcav_s1030", "tools", "naca0012_tmr_sharp_app1201.dat"); xs = [0.5*(1 - cospi(i/200)) for i in 0:200]
    y(x) = 0.6*(0.2969*sqrt(x) - 0.1260x - 0.3516x^2 + 0.2843x^3 - 0.1036x^4) + 0.005x; blunt = joinpath(SCRATCH, "blunt.dat")        # NACA 0012 opened to a 1 % base
    open(io -> (println(io, "opened NACA 0012"); foreach(x -> println(io, x, " ", y(x)), reverse(xs)); foreach(x -> println(io, x, " ", -y(x)), xs[2:end])), blunt, "w")
    alphas = [0.0, 2.0, 4.0]
    case(foil, topology) = Dict("airfoil" => Dict("path" => foil), "sweep" => Dict("enabled" => true, "start" => 0.0, "stop" => 4.0, "step" => 2.0),
        "flow" => Dict{String,Any}("reynolds" => 3e6, "lowspeed_resolution" => "smoke", "lowspeed_topology" => topology, "lowspeed_transition" => "turbulent"))      # a predicted transition starts every angle fresh
    pids = Dict{String,Vector{Int}}(); seen(name) = (e -> (get(e, "event", "") == "started" && push!(get!(pids, name, Int[]), e["pid"]); nothing))
    angles(name, c, sweep) = [B._lowspeed_point(c, c["airfoil"]["path"], c["flow"], a, mkpath(joinpath(SCRATCH, name, string(a))), seen(name), identity; sweep) for a in alphas]
    function whole(name, c)                                                              # as the app runs it
        logs = String[]; r = B.run_case(c, "lowspeed", joinpath(SCRATCH, name); progress=seen(name), log=l -> push!(logs, l)); @test r["status"] == "completed"
        r["points"]
    end
    c = case(sharp, "sharp"); h = case(blunt, "ch_native"); s = B._lowspeed_sweep("lowspeed", alphas)
    jobs = [@async(try angles("one", c, s) finally B.close_sweep!(s) end), @async(angles("each", c, nothing)), @async(whole("trend", c)), @async(whole("trend_ch", h)), @async(angles("each_ch", h, nothing))]
    one, each, trend, trend_ch, each_ch = fetch.(jobs)
    @test all(n -> length(pids[n]) == 3 && allunique(pids[n]) == startswith(n, "each") && length(unique(pids[n])) in (1, 3), ("one", "each", "trend", "trend_ch", "each_ch"))      # one process, or one per angle
    @test all(p -> occursin("PB FREEAIR START: the trend of the angles", read(p["artifacts"]["log"], String)), (trend[3], trend_ch[3]))      # what lowspeed_angle looks for
    raw(p) = B.TOML.parsefile(p["artifacts"]["result_toml"])
    for i in eachindex(alphas)
        @test all(k -> one[i][k] === each[i][k], ("cl", "cd", "cm")) && raw(one[i])["steps"] == raw(each[i])["steps"]
        for (t, e) in ((trend, each), (trend_ch, each_ch))
            @test t[i]["status"] == e[i]["status"] == "completed" && isapprox(t[i]["cl"], e[i]["cl"]; atol=2e-6) && isapprox(t[i]["cd"], e[i]["cd"]; atol=2e-7)
            @test raw(t[i])["trend_from"] == (i == 3 ? [0.0, 2.0] : []) && raw(t[i])["coarse_start_used"] == raw(e[i])["coarse_start_used"] == false        # (the smoke mesh is too small to coarsen)
            println(@sprintf("%4.1f deg: fresh %d steps, sweep %d steps, dCL %.1e, dCD %.1e", alphas[i], raw(e[i])["steps"], raw(t[i])["steps"], t[i]["cl"] - e[i]["cl"], t[i]["cd"] - e[i]["cd"]))
        end
    end
    @test trend[2]["continuation"] == trend_ch[2]["continuation"] == "Trend of the last two angles offered, subject to worker checks" && trend[1]["continuation"] == "Fresh start"
    @test any(n -> occursin("trend of the angles 0 and 2 degrees", n), trend[3]["notes"]) && any(n -> occursin("trend of the angles 0 and 2 degrees", n), trend_ch[3]["notes"])
end
