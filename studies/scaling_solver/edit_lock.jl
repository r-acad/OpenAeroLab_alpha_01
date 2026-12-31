include(joinpath(@__DIR__,"..","steady_solver","crlf_rep.jl"))
rep(joinpath(ARGS[1],"apps","airfoil_web","src","gpu_lock.jl"),
"        h = holder(dir)\n        if h != last_holder"=>"        h = holder(dir)\n        occursin(\"; pid \$(getpid());\", h) && error(\"this process already holds the GPU lock, and would wait for itself\")\n        if h != last_holder")
