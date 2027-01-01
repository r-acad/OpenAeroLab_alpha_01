# page_gaw1.jl <repository> <name:aileron:start:stop:step:separation> ... : the GA(W)-1 with its 20 % aileron (cases/gaw1_aileron20, gap sealed), angles swept by Airfoil Lab itself (outline, nose, mesh with the thick trailing edge,
# settings, each angle started from the trend of the two before), Re 2.2e6, turbulent from the nose (the tunnel had grit at 5 % chord), 1800 s an angle at most (GAW1_CAP; 900 s until 30 Dec 18:32: sweep g0w only). separation: corrected, or - for the page's default (off).
# The aileron turns about the centre of the circle inscribed at 0.80 chord (figure 1(a) of CR-2833: 0.0344 chord in radius, 0.0184 above the chord line): halfway up the section.
# Env: LUDWIG_PRIVATE_ROOT a scratch folder (backslashes), AIRFOIL_GPU_LOCK_DIR the shared lock, AIRFOIL_GPU_LOCK_MAX_WAIT seconds.
include(joinpath(ARGS[1],"apps","airfoil_web","src","server.jl")); using Printf
const A=AirfoilWeb; const B=A.CFDBackend; const V=@__DIR__; const O=joinpath(V,"results","page_points"); mkpath(O)
r=[parse.(Float64,split(l)) for l in readlines(joinpath(V,"sections","gaw1.dat"))[2:end] if !isempty(strip(l))]
const OWN=Dict{String,Any}("kind"=>"dat","id"=>"gaw1.dat","coordinates"=>Dict("x"=>first.(r),"y"=>last.(r)))
for job in ARGS[2:end]
    name,d,a,b,h,sep=split(job,':'); d,a,b,h=parse.(Float64,(d,a,b,h)); foil=d==0 ? OWN : merge(OWN,Dict("control"=>Dict("hinge"=>.80,"angle_deg"=>d,"height"=>0.5)))
    flow=Dict{String,Any}("reynolds"=>2.2e6,"alpha_deg"=>a,"lowspeed_resolution"=>"standard","lowspeed_gpu"=>true,"lowspeed_transition"=>"turbulent","lowspeed_wall_cap_s"=>parse(Float64,get(ENV,"GAW1_CAP","1800"))); sep=="-" || (flow["lowspeed_separation"]=String(sep))
    c=A._validated_case(Dict("airfoil"=>foil,"backends"=>["lowspeed"],"flow"=>flow,"sweep"=>Dict{String,Any}("enabled"=>true,"start"=>a,"stop"=>b,"step"=>h)))
    out=joinpath(O,name); mkpath(out); c["airfoil"]["path"]=joinpath(out,"airfoil.dat"); x,y=c["airfoil"]["coordinates"]["x"],c["airfoil"]["coordinates"]["y"]
    open(io->(println(io,c["airfoil"]["id"]);foreach((p,q)->println(io,p," ",q),x,y)),c["airfoil"]["path"],"w")
    t=time(); q=B.run_case(c,"lowspeed",out)
    for p in q["points"];@printf("POINT %s aileron %g separation %s alpha %s: %s cl %s cd %s cm %s %s\n",name,d,sep,string(p["alpha_deg"]),string(get(p,"status","-")),string(get(p,"cl","-")),string(get(p,"cd","-")),string(get(p,"cm","-")),string(get(p,"error","")));end
    @printf("SWEEP %s %s %.0f s\n",name,q["status"],time()-t); flush(stdout)
end
