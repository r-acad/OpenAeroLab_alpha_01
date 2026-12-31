# page_point_sep.jl <repository> <name:angle:alpha:resolution> ... : one low-speed point on the NACA 65(2)-415 with its control as Airfoil Lab itself makes it
# (outline, nose, mesh and settings of the page), flow turbulent from the nose, SST with the page's stall correction, Re 2.2e6; to compare with the sweeps n65n_*, which use the earlier mesh form.
# Env: LUDWIG_PRIVATE_ROOT a scratch folder (backslashes), AIRFOIL_GPU_LOCK_DIR the shared lock, AIRFOIL_GPU_LOCK_MAX_WAIT seconds. MESHONLY=1: only the case and its settings.
include(joinpath(ARGS[1],"apps","airfoil_web","src","server.jl")); using Printf,TOML
const A=AirfoilWeb; const B=A.CFDBackend; const V=@__DIR__; const O=joinpath(V,"results","page_points"); mkpath(O)
r=[parse.(Float64,split(l)) for l in readlines(joinpath(V,"sections","n65415_d0.dat"))[2:end] if !isempty(strip(l))]
own=Dict{String,Any}("kind"=>"dat","id"=>"n65415.dat","coordinates"=>Dict("x"=>first.(r),"y"=>last.(r)))
for job in ARGS[2:end]
    name,d,a,res=split(job,':'); d=parse(Float64,d); foil=d==0 ? own : merge(own,Dict("control"=>Dict("hinge"=>.75,"angle_deg"=>d,"height"=>0.0)))
    c=A._validated_case(Dict("airfoil"=>foil,"backends"=>["lowspeed"],"flow"=>Dict{String,Any}("reynolds"=>2.2e6,"alpha_deg"=>parse(Float64,a),"lowspeed_resolution"=>String(res),"lowspeed_transition"=>"turbulent","lowspeed_separation"=>"corrected","lowspeed_gpu"=>true)))
    out=joinpath(O,name); mkpath(out); c["airfoil"]["path"]=joinpath(out,"airfoil.dat"); x,y=c["airfoil"]["coordinates"]["x"],c["airfoil"]["coordinates"]["y"]
    open(io->(println(io,c["airfoil"]["id"]);foreach((p,q)->println(io,p," ",q),x,y)),c["airfoil"]["path"],"w")
    if get(ENV,"MESHONLY","")=="1"
        flow=B._lowspeed_resolve_flow(c["airfoil"],c["airfoil"]["path"],c["flow"]); ls=B.lowspeed_configuration(flow); g=hypot(x[1]-x[end],y[1]-y[end])
        kn=g>1e-6 ? B._lowspeed_ch_knobs(ls,g) : merge(B._lowspeed_input("","","",ls,0.,"")["knobs"],Dict("PB_MESH"=>ls["mesh"],"PB_MESH_LE_DS"=>string(ls["le_ds"])))
        open(io->TOML.print(io,Dict(k=>v for (k,v) in kn if startswith(k,"PB_MESH"));sorted=true),joinpath(out,"mesh.toml"),"w"); println(name," edge ",g," ",get(kn,"PB_MESH_HINGE","")); continue
    end
    t=time(); q=B.run_case(c,"lowspeed",out); p=only(q["points"]); @printf("POINT %s angle %g alpha %s %s: %s cl %s cd %s cm %s; %.0f s %s\n",name,d,a,res,q["status"],string(get(p,"cl","-")),string(get(p,"cd","-")),string(get(p,"cm","-")),time()-t,string(get(p,"error",""))); flush(stdout)
end
