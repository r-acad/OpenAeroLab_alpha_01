# Thick blunt edges for the steady mode: the NACA 0012 equation opened linearly to a base of 1 and 2 % of the chord, with the app's own C+H settings (make_ch_cases.jl).
#   julia --startup-file=no --project=<repo>/apps/airfoil_web make_thick_cases.jl <repo>
using TOML,Printf
include(joinpath(ARGS[1],"apps","airfoil_web","src","backends","cfd_backend.jl"));const B=CFDBackend
for (name,h) in (("b1",0.01),("b2",0.02))
    dir=mkpath(joinpath(@__DIR__,"ch_cases",name));src=joinpath(dir,"source.dat");xs=[0.5*(1-cospi(i/400)) for i in 0:400]
    y(x)=0.6*(0.2969*sqrt(x)-0.1260x-0.3516x^2+0.2843x^3-0.1036x^4)+0.5h*x
    open(src,"w") do io;println(io,"NACA 0012 opened to a base of $h c");for x in reverse(xs);@printf(io,"%.12f %.12f\n",x,y(x));end;for x in xs[2:end];@printf(io,"%.12f %.12f\n",x,-y(x));end;end
    flow=Dict{String,Any}("reynolds"=>3e6,"lowspeed_topology"=>"ch_native","lowspeed_resolution"=>"standard","lowspeed_march"=>"time")
    foil,geo,gap=B._lowspeed_ch_geometry(Dict("airfoil"=>Dict("kind"=>"dat","id"=>name)),src,dir,flow);ls=B.lowspeed_ch_configuration(flow);kn=B._lowspeed_ch_knobs(ls,gap)
    open(io->TOML.print(io,Dict("foil"=>basename(foil),"reynolds"=>3e6,"knobs"=>kn);sorted=true),joinpath(dir,"case.toml"),"w");println(name," gap ",gap," base cells per half ",kn["PB_MESH_TE_BASE"])
end
