using SHA,TOML
const here=@__DIR__
const priv=realpath(joinpath(here,"../.."))
const pub=realpath(joinpath(priv,"../01_PUBLIC_PROJECT_REPOSITORY"))
const web=joinpath(pub,"apps/airfoil_web")
include(joinpath(web,"src/server.jl"))
const B=AirfoilWeb.CFDBackend
const out=joinpath(here,"gregory10")
const input=joinpath(here,"pressure.toml")
const ref=joinpath(priv,"apps/airfoil_web/validation/references/naca0012_gregory")
const snap,rev=B._lowspeed_snapshot_check()
@assert samefile(snap,joinpath(pub,"solvers/pbcav_s1030"))
const foil=joinpath(snap,"tools/naca0012_tmr_sharp_app1201.dat")
const flow=B._lowspeed_resolve_flow(Dict("kind"=>"dat"),foil,
    Dict{String,Any}("lowspeed_resolution"=>"fine","lowspeed_gpu"=>true,"reynolds"=>2.88e6))
@assert flow["lowspeed_topology"]=="sharp"
const cfg=B._lowspeed_input(snap,rev,foil,B.lowspeed_configuration(flow),10.,out)
@assert cfg["steady_tol"]==1e-6 && cfg["turb_steady_tol"]==1e-7 && cfg["wall_cap"]==3600 && cfg["max_steps"]==2000
@assert cfg["tu"]==.01 && cfg["mut_ratio"]==10 && cfg["knobs"]["PB_BACKEND"]=="cuda"
digest(p)=bytes2hex(sha256(read(p)))
@assert digest(joinpath(ref,"CP_Gregory_expdata.dat"))=="38d8474bc67661c3cef5e4cd9eeddb95d4a436d06abc1f58a8518066f510647c"
@assert digest(joinpath(ref,"CL_Gregory_expdata.dat"))=="0b7381a45412de50fcf0e0dddf67f1e8e35ba1a278bd4734fb7f16ad08df1f74"
if ARGS==["input"]
    @assert !ispath(input) && !ispath(out)
    open(io->TOML.print(io,cfg;sorted=true),input,"w")
    println("Prepared ",digest(input)," ",rev)
    exit()
end
@assert TOML.parsefile(input)==cfg && !ispath(out)
@assert occursin("Accepted",read(joinpath(here,"PRESSURE_REVIEW.md"),String))
const files=[input,foil,joinpath.(here,["prepare.jl","pressure.jl","PRESSURE.md","PRESSURE_REVIEW.md","check.sh"])...,
             joinpath.(ref,["CP_Gregory_expdata.dat","CL_Gregory_expdata.dat","provenance.json"])...]
for root in (joinpath(web,"src"),joinpath(snap,"src"),joinpath(snap,"tools"))
    for (d,_,names) in walkdir(root),n in names
        endswith(n,".jl") || endswith(n,".toml") || continue
        push!(files,joinpath(d,n))
    end
end
const receipt=joinpath(here,"pressure.sha256")
@assert !ispath(receipt) && ARGS==["register"]
open(receipt,"w") do io
    for p in sort(unique(files))
        println(io,digest(p)," *",relpath(p,here))
    end
end
println("Registered ",digest(receipt))
