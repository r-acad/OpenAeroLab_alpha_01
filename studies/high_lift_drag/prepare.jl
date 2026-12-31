include("files.jl")
include(joinpath(labroot,"src/server.jl"))
const CF=AirfoilWeb.CFDBackend
snap,rev=CF._lowspeed_snapshot_check()
@assert samefile(snap,pbsnap) && samefile(AirfoilWeb.AirfoilXfoilBackend.executable(),exehl)
@assert digesthl(hlfoil)=="fb333bf10a5e6528857659922f6d6075e8604a007d7d0086f7799049bc956cb0"
@assert digesthl(ladfile)=="78cd2f6aa4968e80f44cbf6c96f699bd9c6e45681d958ec528a10cf72ed23357"
@assert digesthl(published)=="c5e15934d8867dd8438d5e23ceb33a32807aabd3f5682a6842dfcba82dce4b6f"
@assert digesthl(published)*" *"*basename(published) in readlines(joinpath(dirname(published),"SHA256SUMS"))
flow=CF._lowspeed_resolve_flow(Dict("kind"=>"dat"),hlfoil,
    Dict{String,Any}("lowspeed_resolution"=>"fine","lowspeed_gpu"=>true,"reynolds"=>6e6,
        "lowspeed_wall_cap_s"=>7200.,"lowspeed_max_steps"=>3500))
@assert flow["lowspeed_topology"]=="sharp"
for g in grids, mesh in (true,false)
    name=mesh ? g*"_mesh" : g
    cfg=CF._lowspeed_input(snap,rev,hlfoil,CF.lowspeed_configuration(flow),14.,here(name);mesh_only=mesh)
    @assert (cfg["tu"],cfg["mut_ratio"],cfg["reynolds"],cfg["dt"],cfg["steady_tol"],cfg["turb_steady_tol"],cfg["max_steps"],cfg["wall_cap"])==(.01,10.,6e6,.25,1e-6,1e-7,3500,7200.)
    @assert !haskey(cfg,"warm_start") && !cfg["rans_acceleration"] && cfg["knobs"]["PB_BACKEND"]=="cuda"
    @assert cfg["mesh"]=="384,128,7e-6,1.18,80,96"
    if g=="dense"
        cfg["resolution"]="HL1_A2M_star"
        cfg["mesh"]="640,134,1e-6,1.20,80,128"
        cfg["le_ds"]=1.e-4
        merge!(cfg["knobs"],Dict("PB_MESH_TE_DS"=>"5e-4","PB_MESH_WAKE_NEAR"=>"","PB_MESH_REMAP_LAW"=>"142,0,0"))
    end
    file=here(name*".toml")
    @assert !ispath(here(name))
    if ARGS==["input"]
        @assert !ispath(file)
        open(io->TOML.print(io,cfg;sorted=true),file,"w")
    end
    @assert TOML.parsefile(file)==cfg
    println(name," ",digesthl(file))
end
println("Installed source ",rev)
ARGS==["input"] && exit()
@assert ARGS==["register"]
include("register.jl")
