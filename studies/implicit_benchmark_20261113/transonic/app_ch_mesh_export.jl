# The app's own C+H mesh (Create Mesh, compressible backend) of a blunt section, written as plain node arrays for
# mesh_inspect.jl. Runs in the app's environment because the builder lives inside the app's CFD backend module.
#   julia --startup-file=no --project=<repo>/apps/airfoil_web app_ch_mesh_export.jl <airfoil .dat> <Re> <far-field angle deg> <resolution> <out .jls>
using Serialization
const REPO=normpath(joinpath(@__DIR__,"..","..","..","..","01_PUBLIC_PROJECT_REPOSITORY"))
include(joinpath(REPO,"apps","airfoil_web","src","backends","cfd_backend.jl"))
dat,re,angle,resolution,out=ARGS[1],parse(Float64,ARGS[2]),parse(Float64,ARGS[3]),ARGS[4],ARGS[5]
af=CFDBackend.CMeshGen.read_airfoil_dat(dat)
t=@elapsed built=CFDBackend._build_ch_mesh(af,Dict{String,Any}("reynolds"=>re,"cfd_farfield_angle_deg"=>angle);resolution)
m=built.mesh;s=m.strip
serialize(out,(X=Matrix(m.X),Y=Matrix(m.Y),NI=m.NI,NJ=m.NJ,NIW=m.NIW,NIF=m.NIF,
    strip=(X=Matrix(s.X),Y=Matrix(s.Y),NI=s.NI,NJ=s.NJ),generation_seconds=t,quality_passed=built.metadata["quality_passed"],
    quality_failures=built.metadata["quality_failures"]))
println("app C+H mesh: C ",m.NI," x ",m.NJ,", strip ",s.NI," x ",s.NJ,", ",round(t;digits=1)," s, air gates passed: ",built.metadata["quality_passed"])
