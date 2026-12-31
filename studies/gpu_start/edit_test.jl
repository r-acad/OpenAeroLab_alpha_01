include(joinpath(@__DIR__,"..","steady_solver","crlf_rep.jl"));const T=joinpath(ARGS[1],"tools","tests")
rep(joinpath(T,"fixtures","lowspeed_native_cache_probe.jl"),"    Core.eval(Main,:(const HOST=nothing))            # the workers define it above this block: a process of their own\n"=>
"    Core.eval(Main,:(const HOST=nothing;const GPU_RUN=false))            # the workers define them above this block: a process of their own, on the CPU\n")
