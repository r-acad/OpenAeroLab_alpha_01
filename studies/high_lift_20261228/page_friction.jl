# page_friction.jl <repository> <name:angle:alpha:resolution:ncrit> ... : one low-speed point on the NACA 2412, control hinged at 0.75 midway, as Airfoil Lab itself makes it
# (outline, nose, mesh and settings of the page), Re 3e6: does it settle when the predicted transition also reads the separation from the wall friction (PB_SST_NCRIT_FRICTION=on)? Only this study passes it; the page does not yet.
# Env: LUDWIG_PRIVATE_ROOT a scratch folder (backslashes), AIRFOIL_GPU_LOCK_DIR the shared lock, AIRFOIL_GPU_LOCK_MAX_WAIT seconds. MESHONLY=1: only the case and its settings.
include(joinpath(ARGS[1],"apps","airfoil_web","src","server.jl")); using Printf,TOML
const A=AirfoilWeb; const B=A.CFDBackend; const GIVEN=Ref(""); @eval B lowspeed_transition_knob!(knobs::AbstractDict,ls)=(knobs["PB_SST_NCRIT"]=$GIVEN[];knobs["PB_SST_NCRIT_FRICTION"]="on";knobs)
const V=@__DIR__; const O=joinpath(V,"results","page_points"); mkpath(O)
own=Dict{String,Any}("kind"=>"naca4","id"=>"2412")
for job in ARGS[2:end]
    name,d,a,res,tr=split(job,':'); GIVEN[]=String(tr); d=parse(Float64,d); foil=d==0 ? own : merge(own,Dict("control"=>Dict("hinge"=>.75,"angle_deg"=>d,"height"=>0.5)))
    c=A._validated_case(Dict("airfoil"=>foil,"backends"=>["lowspeed"],"flow"=>Dict{String,Any}("reynolds"=>3e6,"alpha_deg"=>parse(Float64,a),"lowspeed_resolution"=>String(res),"lowspeed_transition"=>"turbulent","lowspeed_gpu"=>true)))
    out=joinpath(O,name); mkpath(out); c["airfoil"]["path"]=joinpath(out,"airfoil.dat"); x,y=c["airfoil"]["coordinates"]["x"],c["airfoil"]["coordinates"]["y"]
    open(io->(println(io,c["airfoil"]["id"]);foreach((p,q)->println(io,p," ",q),x,y)),c["airfoil"]["path"],"w")
    if get(ENV,"MESHONLY","")=="1"
        flow=B._lowspeed_resolve_flow(c["airfoil"],c["airfoil"]["path"],c["flow"]); ls=B.lowspeed_configuration(flow); g=hypot(x[1]-x[end],y[1]-y[end])
        kn=g>1e-6 ? B._lowspeed_ch_knobs(ls,g) : merge(B._lowspeed_input("","","",ls,0.,"")["knobs"],Dict("PB_MESH"=>ls["mesh"],"PB_MESH_LE_DS"=>string(ls["le_ds"])))
        open(io->TOML.print(io,Dict(k=>v for (k,v) in kn if startswith(k,"PB_MESH"));sorted=true),joinpath(out,"mesh.toml"),"w"); println(name," edge ",g," ",get(kn,"PB_MESH_HINGE","")); continue
    end
    t=time(); q=B.run_case(c,"lowspeed",out); p=only(q["points"]); @printf("POINT %s angle %g alpha %s %s: %s cl %s cd %s cm %s; %.0f s %s\n",name,d,a,res,q["status"],string(get(p,"cl","-")),string(get(p,"cd","-")),string(get(p,"cm","-")),time()-t,string(get(p,"error",""))); flush(stdout)
end
