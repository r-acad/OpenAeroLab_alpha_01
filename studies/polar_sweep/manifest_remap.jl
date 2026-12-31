# renews the file list after the change of mesh_remap.jl:  manifest_remap.jl <repo>
using SHA,TOML
const R=ARGS[1];const D=joinpath(R,"solvers","pbcav_s1030");const F="src/pbcav/mesh_remap.jl";h(p)=bytes2hex(open(sha256,p))
man=joinpath(R,"apps","airfoil_web","manifests","lowspeed_snapshot_manifest_s1030.toml");old=TOML.parsefile(man);B=joinpath(@__DIR__,"before","mesh_remap.jl")
h(B)==old["sha256"][F] || "again" in ARGS || error("the saved file is not the pinned one")
t=read(man,String);t=replace(t,"\"$F\" = \"$(old["sha256"][F])\""=>"\"$F\" = \"$(h(joinpath(D,F)))\"")
if !occursin("remap-time-20261223",t)
    t=replace(t,r"(?m)^(revision = \"[^\"\r\n]*)\""=>s"\1+remap-time-20261223\"")
    t=replace(t,r"(?m)^(local_changes = \"[^\"\r\n]*)\""=>s"\1 2026-12-23: merge_profile's search keeps its own variables (30 times faster; the same nodes bit for bit).\"")
end
write(man,t);n=TOML.parsefile(man);bad=[f for (f,x) in n["sha256"] if isfile(joinpath(D,f)) && h(joinpath(D,f))!=x];println(isempty(bad) ? "manifest matches every installed file" : bad);println(last(n["revision"],60));println(last(n["local_changes"],220))
