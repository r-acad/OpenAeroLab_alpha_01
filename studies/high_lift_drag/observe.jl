include("files.jl")
using JSON3
verifyhl("registered",only(ARGS))
include(joinpath(labroot,"src/server.jl"))
const XA=AirfoilWeb.AirfoilXfoilBackend
@assert samefile(XA.executable(),exehl)
coords=[parse.(Float64,split(line)) for line in readlines(hlfoil)[2:end] if !isempty(strip(line))]
@assert length(coords)==1201 && argmin(first.(coords))==601 && first(coords)==last(coords)
sharp=(name="TMR sharp 0012",x=first.(coords[1:3:end]),y=last.(coords[1:3:end]))
override=(geometry=sharp,method="Every third DAT point, 401 with both ends and nose",scope="same sharp source, repanelled",
    pairing="HL1",paired_sha256=digesthl(hlfoil))
@assert length(sharp.x)==401
arms=[("s01m0",0.,.01),("s05m0",0.,.05),("s01m15",.15,.01),("s05m15",.15,.05),
      ("snatm15",.15,1.),("f05m15",.15,.05)]
mkdir(here("panel"))
for a in angles,(label,m,tr) in arms
    finite=startswith(label,"f")
    work=here("panel",label*"_$a")
    mkdir(work)
    flow=Dict{String,Any}("alpha_deg"=>a,"reynolds"=>6e6,"mach"=>m,"trip_upper"=>tr,"trip_lower"=>tr,"ncrit"=>9.)
    request=Dict{String,Any}("airfoil"=>Dict("kind"=>"naca4","id"=>"0012"),"alphas"=>[Float64(a)],"flow"=>flow)
    point=only(XA.run_case(request,nothing,work;geometry_override=finite ? nothing : override,
        timeout=45.,maxiter=500)["results"])
    write(joinpath(work,"observation.json"),JSON3.write((;label,a,flow,point)))
    println(basename(work)," recorded, attempts ",length(point["provenance"]["attempts"]))
    flush(stdout)
end
