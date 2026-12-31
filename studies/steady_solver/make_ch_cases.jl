# C+H cases for the steady mode, with the app's own geometry and knobs (lowspeed_ch_backend.jl), written as knob tables for bench_ch.jl.
#   julia --startup-file=no --project=<repo>/apps/airfoil_web make_ch_cases.jl <repo>
using TOML
include(joinpath(ARGS[1],"apps","airfoil_web","src","backends","cfd_backend.jl"));const B=CFDBackend
for (name,id,re,extra) in (("n0012","0012",6e6,Dict()),("n4412","4412",3e6,Dict()),("n4412f","4412",3e6,Dict("lowspeed_resolution"=>"fine")),("g4412","4412",3e6,Dict("gurney_height"=>0.01,"gurney_mode"=>"lower")))
    flow=merge(Dict{String,Any}("reynolds"=>re,"lowspeed_topology"=>"ch_native","lowspeed_resolution"=>"standard"),Dict{String,Any}(extra))
    dir=mkpath(joinpath(@__DIR__,"ch_cases",name));case=Dict("airfoil"=>Dict("kind"=>"naca4","id"=>id))
    foil,geo,gap=B._lowspeed_ch_geometry(case,"",dir,flow);ls=B.lowspeed_ch_configuration(flow);kn=B._lowspeed_ch_knobs(ls,gap)
    cfg=B._lowspeed_ch_input("solver","commit",foil,ls,kn,0.,dir)
    open(io->TOML.print(io,Dict("foil"=>basename(foil),"reynolds"=>re,"knobs"=>cfg["knobs"]);sorted=true),joinpath(dir,"case.toml"),"w");println(name," gap ",gap," ",kn["PB_MESH"]," ",get(kn,"PB_BAFFLE",""))
end
