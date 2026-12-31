# Jobs through the app's own route (POST /api/jobs, its queue and workers), one after another.
#   julia --startup-file=no --project=<repo>/third_party/JXfoil app_job.jl <repo> <new folder> <job>...
#   job = "<naca4 code | file.dat> <alpha[,alpha...]> [flow key=value ...]"   (backend=<name> chooses another backend than lowspeed)
using TOML,Printf
const REPO,OUT=ARGS[1:2];ispath(OUT) && error("$OUT exists");mkpath(OUT)
ENV["AIRFOIL_GPU_LOCK_DIR"]=get(ENV,"AIRFOIL_GPU_LOCK_DIR",normpath(joinpath(REPO,"..","02_PRIVATE_PROJECT_DEVELOPMENT","TEMP_DELETEABLE","GPU_LOCK.d")))
ENV["LUDWIG_PRIVATE_ROOT"]=OUT                                   # the jobs, records and previews of this run stay in its own folder
include(joinpath(REPO,"apps","airfoil_web","src","server.jl"));const A=AirfoilWeb
val(v)=v in ("true","false") ? v=="true" : something(tryparse(Int,v),tryparse(Float64,v),String(v))
function call(method,path,data=nothing)
    h=["Content-Type"=>"application/msgpack","Accept"=>"application/msgpack"]
    r=A.app_handler(A.HTTP.Request(method,path,h,data===nothing ? UInt8[] : A.AirfoilWire.encode(data,:msgpack)));(r.status,A.AirfoilWire.decode(r.body,:msgpack))
end
function submit(line)
    w=split(line);al=parse.(Float64,split(w[2],','));flow=Dict{String,Any}("reynolds"=>3e6,"mach"=>0.0,"alpha_deg"=>al[1]);backend="lowspeed"
    for a in w[3:end];k,v=split(a,'=';limit=2);k=="backend" ? (backend=String(v)) : (flow[k]=val(v));end
    foil=if occursin(r"^\d{4}$",w[1]);Dict{String,Any}("kind"=>"naca4","id"=>String(w[1]))
    else af=A.CFDBackend.CMeshGen.read_airfoil_dat(String(w[1]));Dict{String,Any}("kind"=>"dat","id"=>basename(w[1]),"coordinates"=>Dict("x"=>af.x,"y"=>af.y));end
    case=Dict{String,Any}("airfoil"=>foil,"flow"=>flow,"backends"=>[backend])
    length(al)>1 && (case["sweep"]=Dict{String,Any}("enabled"=>true,"start"=>al[1],"stop"=>al[end],"step"=>al[2]-al[1]))
    status,data=call("POST","/api/jobs",case);status==202 || (println("REFUSED ",status," ",data);return nothing);data["id"]
end
for line in ARGS[3:end]
    println("=== ",line);t0=time();id=submit(line);id===nothing && continue
    seen="";job=nothing
    while true
        _,job=call("GET","/api/jobs/$id");m=string(get(job,"message",""));m==seen || (seen=m;@printf("[%6.1f] %s\n",time()-t0,first(m,200));flush(stdout))
        get(job,"status","") in ("queued","running","cancelling") || break;sleep(2)
    end
    @printf("%s after %.1f s\n",job["status"],time()-t0)
    for p in get(something(get(job,"result",nothing),Dict()),"results",[])
        d=get(p,"diagnostics",Dict());println("  alpha ",p["alpha_deg"]," ",p["status"]," CL ",get(p,"cl","")," CD ",get(p,"cd","")," | ",join(("$k=$(d[k])" for k in ("solver_outcome","march","steps","wall_seconds","elapsed_seconds","gpu","warm_start_source","viscosity_model") if haskey(d,k)),' ')," ",get(p,"error",""))
    end
    flush(stdout)
end
