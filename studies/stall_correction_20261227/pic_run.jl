# pic_run.jl: one point as Airfoil Lab runs it (graphics card), with the turbulence model of choice; for the pictures and as the end-to-end check of the app's setting.
#   julia --project=<repo>/third_party/JXfoil pic_run.jl <repo> <private root> <section file> <name> <alpha> <Re> <predicted|turbulent> <standard|corrected> <out folder>
ENV["LUDWIG_PRIVATE_ROOT"]=ARGS[2];ENV["AIRFOIL_GPU_LOCK_DIR"]=normpath(joinpath(@__DIR__,"..","..","TEMP_DELETEABLE","GPU_LOCK.d"))
include(joinpath(ARGS[1],"apps","airfoil_web","src","server.jl"));using Printf;const B=AirfoilWeb.CFDBackend;const D=abspath(ARGS[9]);mkpath(D)
f=Dict{String,Any}("reynolds"=>parse(Float64,ARGS[6]),"lowspeed_gpu"=>true,"lowspeed_transition"=>ARGS[7],"ncrit"=>9.0,"lowspeed_separation"=>ARGS[8]);haskey(ENV,"RES") && (f["lowspeed_resolution"]=ENV["RES"])
t=time();r=B._lowspeed_point(Dict{String,Any}("airfoil"=>Dict{String,Any}("kind"=>"dat","id"=>ARGS[4])),ARGS[3],f,parse(Float64,ARGS[5]),D,x->nothing,l->println(l))
@printf("APP %s alpha %s Re %s %s %s: %s CL %.6f CD %.6f in %.0f s\n",ARGS[4:8]...,r["status"],r["cl"],r["cd"],time()-t);foreach(n->occursin("SST",n) && println(n),r["notes"])
