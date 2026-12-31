# page_case.jl <repository> <name:section:angle:alpha:resolution:transition:separation> ... : one low-speed point as Airfoil Lab itself makes it (outline, nose, mesh, settings). Takes the place of page_auto.jl, page_2412.jl and page_point_sep.jl.
# section: 2412 (NACA 2412, control hinged at 0.75 midway, Re 3e6) or 65415 (NACA 65(2)-415, hinged at 0.75 on the lower side, Re 2.2e6); transition: the page's own word, or - for its default (predicted); separation: corrected, or - for the page's default (off).
# Env: LUDWIG_PRIVATE_ROOT a scratch folder (backslashes), AIRFOIL_GPU_LOCK_DIR the shared lock, AIRFOIL_GPU_LOCK_MAX_WAIT seconds. FRICTION=on: the predicted transition (N = 9) reads the wall friction from the first step; the page itself takes it up only when it finds no rest.
include(joinpath(ARGS[1],"apps","airfoil_web","src","server.jl")); using Printf
const A=AirfoilWeb; const B=A.CFDBackend; haskey(ENV,"FRICTION") && @eval B lowspeed_transition_knob!(knobs::AbstractDict,ls)=(knobs["PB_SST_NCRIT"]="9";knobs["PB_SST_NCRIT_FRICTION"]=$(ENV["FRICTION"]);knobs)
const V=@__DIR__; const O=joinpath(V,"results","page_points"); mkpath(O)
r=[parse.(Float64,split(l)) for l in readlines(joinpath(V,"sections","n65415_d0.dat"))[2:end] if !isempty(strip(l))]
const S=Dict("2412"=>(Dict{String,Any}("kind"=>"naca4","id"=>"2412"),.5,3e6),"65415"=>(Dict{String,Any}("kind"=>"dat","id"=>"n65415.dat","coordinates"=>Dict("x"=>first.(r),"y"=>last.(r))),0.,2.2e6))
for job in ARGS[2:end]
    name,sec,d,a,res,tr,sep=split(job,':'); d=parse(Float64,d); own,h,re=S[sec]; foil=d==0 ? own : merge(own,Dict("control"=>Dict("hinge"=>.75,"angle_deg"=>d,"height"=>h)))
    flow=Dict{String,Any}("reynolds"=>re,"alpha_deg"=>parse(Float64,a),"lowspeed_resolution"=>String(res),"lowspeed_gpu"=>true); tr=="-" || (flow["lowspeed_transition"]=String(tr)); sep=="-" || (flow["lowspeed_separation"]=String(sep))
    c=A._validated_case(Dict("airfoil"=>foil,"backends"=>["lowspeed"],"flow"=>flow))
    out=joinpath(O,name); mkpath(out); c["airfoil"]["path"]=joinpath(out,"airfoil.dat"); x,y=c["airfoil"]["coordinates"]["x"],c["airfoil"]["coordinates"]["y"]
    open(io->(println(io,c["airfoil"]["id"]);foreach((p,q)->println(io,p," ",q),x,y)),c["airfoil"]["path"],"w")
    t=time(); q=B.run_case(c,"lowspeed",out); p=only(q["points"]); @printf("POINT %s section %s angle %g alpha %s %s transition %s separation %s: %s cl %s cd %s cm %s; %.0f s %s\n",name,sec,d,a,res,tr,sep,q["status"],string(get(p,"cl","-")),string(get(p,"cd","-")),string(get(p,"cm","-")),time()-t,string(get(p,"error",""))); flush(stdout)
end
