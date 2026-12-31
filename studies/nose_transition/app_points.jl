# The stations that Airfoil Lab's lowspeed_transition = predicted gives (transition, laminar separation or 0.9 chord, whichever is first), as nose_runs.jl's list.
#   app_points.jl <repo> <foil> <Re:alpha,alpha;...> [ncrit]        julia --project=<repo>/third_party/JXfoil
include(joinpath(ARGS[1],"apps","airfoil_web","src","server.jl"));using Printf;const B=AirfoilWeb.CFDBackend;nc=length(ARGS)>3 ? parse(Float64,ARGS[4]) : 9.0
for q in split(ARGS[3],';');re,as=split(q,':');out=String[]
    for a in split(as,',');ls=Dict{String,Any}("transition"=>"predicted","ncrit"=>nc,"reynolds"=>parse(Float64,re))
        try;push!(out,"$a:"*replace(B.lowspeed_laminar_nose!(ls,ARGS[2],parse(Float64,a),l->println(re," ",a," ",l)),","=>"/"));catch e;println(re," ",a," ",first(sprint(showerror,e),200));end;end
    println("LIST ",re," ",join(out,','));flush(stdout)
end
