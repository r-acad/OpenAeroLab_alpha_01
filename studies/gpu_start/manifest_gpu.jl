# renews the solver's file list after the GPU variant of its package:  manifest_gpu.jl <repo>
using SHA,TOML
const R=ARGS[1];const D=joinpath(R,"solvers","pbcav_s1030");h(p)=bytes2hex(open(sha256,p));const W="src/pbcav/src/PBCavNativeCache.jl";const N="src/pbcav/src/gpu_precompile_workload.jl";const NEXT="src/pbcav/src/host_precompile_workload.jl"
man=joinpath(R,"apps","airfoil_web","manifests","lowspeed_snapshot_manifest_s1030.toml");old=TOML.parsefile(man)["sha256"];t=read(man,String);nl=occursin("\r\n",t) ? "\r\n" : "\n"
first_time=!haskey(old,N);first_time && (h(joinpath(@__DIR__,"before","PBCavNativeCache.jl"))==old[W] || error("the saved file is not the pinned one"))
t=replace(t,"\"$W\" = \"$(old[W])\""=>"\"$W\" = \"$(h(joinpath(D,W)))\"")
if first_time
    t=replace(t,"\"$NEXT\""=>"\"$N\" = \"$(h(joinpath(D,N)))\"$nl\"$NEXT\"";count=1)
    t=replace(t,r"(?m)^(revision = \"[^\"\r\n]*)\""=>s"\1+gpu-code-20261223\"")
    t=replace(t,r"(?m)^(local_changes = \"[^\"\r\n]*)\""=>s"\1 2026-12-23: opt-in GPU variant of the package, its GPU code compiled once; the plain package and the arithmetic are unchanged.\"")
else;t=replace(t,"\"$N\" = \"$(old[N])\""=>"\"$N\" = \"$(h(joinpath(D,N)))\"");end
write(man,t);n=TOML.parsefile(man);bad=[f for (f,x) in n["sha256"] if isfile(joinpath(D,f)) && h(joinpath(D,f))!=x];println(isempty(bad) ? "manifest matches every installed file" : bad);println(last(n["revision"],80))
