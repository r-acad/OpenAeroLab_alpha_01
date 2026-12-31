include(joinpath(@__DIR__,"..","steady_solver","crlf_rep.jl"))
rep(joinpath(ARGS[1],"apps","airfoil_web","src","lowspeed","lowspeed_backend.jl"),
"lowspeed_host_path() = normpath(joinpath(@__DIR__, \"..\", \"workers\", \"lowspeed_host.jl\"))"=>"lowspeed_host_path() = get(ENV, \"AIRFOIL_LOWSPEED_HOST\", normpath(joinpath(@__DIR__, \"..\", \"workers\", \"lowspeed_host.jl\")))      # the override is for tests")
