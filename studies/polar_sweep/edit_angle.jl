include(joinpath(@__DIR__,"..","steady_solver","crlf_rep.jl"));const A=joinpath(ARGS[1],"apps","airfoil_web","src")
f=joinpath(A,"lowspeed","lowspeed_backend.jl");s=replace(read(f,String),"\r\n"=>"\n");i=first(findfirst("\"\"\"\nOne angle of a low-speed job.",s));j=last(findnext("\nend\n",s,first(findfirst("function lowspeed_angle(",s))))
s=s[1:i-1]*"""
\"\"\"
One angle of a low-speed job. In the steady mode an angle with two solved angles before it starts from their trend. If that does not end in a
steady, qualified solution, the angle is computed again from a fresh start, so a trend never costs a result; a run that used up its time, or was
stopped, is not repeated. The solver's log tells whether the trend was used.
\"\"\"
function lowspeed_angle(case, path, flow, alpha, dir, progress, log, warmdir=nothing; warm_required::Bool=false, sweep=nothing)
    point(; kw...) = _lowspeed_point(case, path, flow, alpha, dir, progress, log, warmdir; warm_required, kw...)
    sweep === nothing && return point()
    good(p) = _next_warm_start("lowspeed", p, dir, nothing, true) !== nothing
    solverlog = joinpath(dir, "solver.log"); result = joinpath(dir, "result.toml"); failure = nothing
    p = try point(; sweep) catch err; failure = err; nothing end
    if !good(p)
        empty!(sweep.trend)
        from_trend = isfile(solverlog) && occursin("PB FREEAIR START: the trend of the angles", read(solverlog, String))
        late = isfile(result) && get(TOML.parsefile(result), "outcome", "") == "INCOMPLETE"
        if from_trend && !late && !AirfoilJobControl.requested()
            _deliver_log(log, @sprintf("Alpha %.3f deg did not reach a steady solution from the trend of the angles before it; computing it again from a fresh start.", alpha))
            mv(solverlog, joinpath(dir, "solver_trend_start.log"); force=true)
            for f in ("result.toml", "state_checkpoint.jls", "state_checkpoint.pbrestart"); rm(joinpath(dir, f); force=true); end
            p = point(; sweep)
        elseif failure !== nothing
            throw(failure)
        end
    end
    good(p) && (pushfirst!(sweep.trend, dir); length(sweep.trend) > 2 && pop!(sweep.trend))
    p
end
"""*s[j+1:end];write(f,replace(s,"\n"=>"\r\n"))
g=joinpath(A,"workers","lowspeed_trend.jl");t=read(g,String)
a="# the step, and the march has to carry that change of circulation through the whole field. Three angles gain nothing over two.\n";@assert occursin(a,t)
t=replace(t,a=>"# the step, and the march has to carry that change of circulation through the whole field. Three angles save another tenth, mostly near the stall;\n# two are kept because their line amplifies less. At steps of 4 degrees the line saves a tenth.\n")
write(g*".new",t);mv(g*".new",g;force=true)
rep(joinpath(ARGS[1],"tools","tests","lowspeed_sweep.jl"),
"write(joinpath(dir, \"solver.log\"), string(how));"=>"write(joinpath(dir, \"solver.log\"), isempty(from) ? \"\" : \"PB FREEAIR START: the trend of the angles 0 and 1 deg\\n\", string(how));",
"\"solver.log\"), String) == \"good\"\n"=>"\"solver.log\"), String) == \"good\"
    # an angle that fails without having started from the trend (the time march, a refused flap, the GPU not free) is reported, not repeated
    merge!(M.PLAN, Dict(11.0 => :good)); s.trend = [d(2), d(1)]; empty!(M.CALLS); Core.eval(M, :(_lowspeed_point(a...; kw...) = (push!(CALLS, 1); error(\"no GPU\"))))
    @test_throws \"no GPU\" Base.invokelatest(M.lowspeed_angle, Dict(), \"\", Dict(), 11.0, mkpath(joinpath(SCRATCH, \"angle\", \"11\")), identity, identity; sweep=s)
    @test length(M.CALLS) == 1 && isempty(s.trend)
")
