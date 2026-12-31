include(joinpath(@__DIR__,"..","steady_solver","crlf_rep.jl"));const W=joinpath(ARGS[1],"apps","airfoil_web")
rep(joinpath(W,"static","scripts","app.js"),
"  el[\"guarded-start-line\"].classList.toggle(\"hidden\",!sweep||!(backends.includes(\"lowspeed\")||"=>
"  el[\"guarded-start-line\"].classList.toggle(\"hidden\",!sweep||!((backends.includes(\"lowspeed\")&&el[\"lowspeed-march\"].value!==\"steady\")||")
rep(joinpath(W,"src","backends","cfd_backend.jl"),
"                point[\"continuation\"]=warmdir===nothing ? \"Reset to cold\" : \"Offered subject to worker checks\"\n"=>
"""                point["continuation"]=get(get(point,"diagnostics",Dict()),"march","")=="steady" ?
                    (sweep!==nothing && length(sweep.trend)==2 ? "Starts from the trend of the last two angles" : "Fresh start") :
                    warmdir===nothing ? "Reset to cold" : "Offered subject to worker checks"
""")
rep(joinpath(ARGS[1],"tools","tests","lowspeed_initial_flow.jl"),
"progress,log,warmdir=nothing;warm_required::Bool=false)\n            push!(INITIAL_TEST_WARMS"=>"progress,log,warmdir=nothing;warm_required::Bool=false,sweep=nothing)\n            push!(INITIAL_TEST_WARMS")
f=joinpath(ARGS[1],"tools","tests","lowspeed_sweep.jl");s=read(f,String);i=first(findfirst("@testset \"the solver: the same digits",s))
write(f,s[1:i-1]*"""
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
    src = read(joinpath(ROOT, "apps", "airfoil_web", "src", "lowspeed", "lowspeed_backend.jl"), String); i = first(findfirst("function lowspeed_angle(", src)); j = last(findnext("\\nend", src, i))
    Core.eval(M, :(CALLS = []; PLAN = Dict(); AirfoilJobControl = \$(B.AirfoilJobControl); _deliver_log(log, t) = log(t); _next_warm_start = \$(B._next_warm_start)))
    Core.eval(M, quote
        function _lowspeed_point(case, path, flow, alpha, dir, progress, log, warmdir=nothing; warm_required=false, sweep=nothing)
            from = length(sweep.trend) == 2 ? [0.0, 1.0] : Float64[]; push!(CALLS, (alpha, !isempty(from))); how = isempty(from) ? :good : get(PLAN, alpha, :good)
            write(joinpath(dir, "solver.log"), string(how)); how === :crash && error("crashed")
            open(io -> TOML.print(io, Dict("trend_from" => from, "outcome" => how === :late ? "INCOMPLETE" : how === :good ? "STEADY" : "NOT_REACHED")), joinpath(dir, "result.toml"), "w")
            write(joinpath(dir, "state_checkpoint.jls"), "x")
            Dict{String,Any}("status" => how === :good ? "completed" : "not_converged", "cl" => 1.0, "cd" => 0.01, "cm" => 0.0, "diagnostics" => Dict{String,Any}("time_mode" => "steady",
                "convergence_guard" => Dict("status" => how === :good ? "solver_steady_stop" : "failed"), "steady_assessment" => Dict("converged" => how === :good)))
        end
    end)
    Base.include_string(M, replace(src[i:j], "\\r\\n" => "\\n"))
    merge!(M.PLAN, Dict(3.0 => :bad, 6.0 => :crash, 9.0 => :late)); s = B.LowspeedSweep(); logs = String[]
    pts = [Base.invokelatest(M.lowspeed_angle, Dict(), "", Dict(), Float64(a), mkpath(joinpath(SCRATCH, "angle", string(a))), identity, l -> push!(logs, l); sweep=s) for a in 0:10]
    # fresh, fresh, trend, trend that fails and again fresh, one more fresh, trend, ...; a run that used up its time is not repeated
    @test M.CALLS == [(0.0, false), (1.0, false), (2.0, true), (3.0, true), (3.0, false), (4.0, false), (5.0, true), (6.0, true), (6.0, false), (7.0, false), (8.0, true), (9.0, true), (10.0, false)]
    @test [p["status"] for p in pts] == [i == 9 ? "not_converged" : "completed" for i in 0:10] && length(logs) == 2
    @test isfile(joinpath(SCRATCH, "angle", "3", "solver_trend_start.log")) && read(joinpath(SCRATCH, "angle", "3", "solver.log"), String) == "good"
end

"""*s[i:end])
