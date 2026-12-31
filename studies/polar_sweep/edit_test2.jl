include(joinpath(@__DIR__,"..","steady_solver","crlf_rep.jl"))
rep(joinpath(ARGS[1],"tools","tests","lowspeed_sweep.jl"),
"how = isempty(from) ? :good : get(PLAN, alpha, :good)\n"=>"get(PLAN, alpha, :good) === :no_gpu && error(\"no GPU\"); how = isempty(from) ? :good : get(PLAN, alpha, :good)\n",
"    merge!(M.PLAN, Dict(11.0 => :good)); s.trend = [d(2), d(1)]; empty!(M.CALLS); Core.eval(M, :(_lowspeed_point(a...; kw...) = (push!(CALLS, 1); error(\"no GPU\"))))\n"=>
"    merge!(M.PLAN, Dict(11.0 => :no_gpu)); s.trend = [d(2), d(1)]; empty!(M.CALLS)\n")
