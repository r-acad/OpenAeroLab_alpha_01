# Copies the candidate's changed files to the public solver and updates its manifest (hashes, revision, local changes). Usage: install_solver.jl <repo>
using SHA,TOML
const R=ARGS[1];const S=joinpath(@__DIR__,"pbcav");const D=joinpath(R,"solvers","pbcav_s1030");const B=joinpath(@__DIR__,"public_before","pbcav_s1030")
const FILES=["src/pbcav/"*f*".jl" for f in ("PBCav","assemble_momentum","freeair","freeair_output","knobs","linsolve_coupled","pimple","steady_march")];push!(FILES,"tools/pbcav_driver.jl")
h(p)=bytes2hex(open(sha256,p))
man=joinpath(R,"apps","airfoil_web","manifests","lowspeed_snapshot_manifest_s1030.toml");old=TOML.parsefile(man)
for f in FILES                       # the public file must still be the one the candidate was made from
    f=="src/pbcav/steady_march.jl" || (h(joinpath(D,f))==h(joinpath(B,f))==old["sha256"][f]) || "installed" in ARGS || error("$f is not the pinned public file")
end
for f in FILES
    s=replace(read(joinpath(S,f),String),"\r\n"=>"\n");write(joinpath(D,f),replace(s,"\n"=>"\r\n"))
end
t=read(man,String);crlf=occursin("\r\n",t);t=replace(t,"\r\n"=>"\n")
for f in FILES
    line="\"$f\" = \"$(h(joinpath(D,f)))\"";q=Regex("(?m)^\"\\Q$f\\E\" = \"[0-9a-f]{64}\"\$")
    if occursin(q,t);global t=replace(t,q=>line)
    else;global t=replace(t,r"(?m)^(\"src/pbcav/src/PBCavNativeCache\.jl\" = \"[0-9a-f]{64}\")$"=>SubstitutionString("\\1\n"*line));end
end
if !occursin("steady-march-20261223",t)
    t=replace(t,r"(?m)^(revision = \"[^\"]*)\"$"=>s"\1+steady-march-20261223\"")
    t=replace(t,r"(?m)^(local_changes = \"[^\"]*)\"$"=>s"\1 2026-12-23: opt-in steady mode of the free-air run (PB_MARCH=steady, steady_march.jl); the time march stays the default and is unchanged bit for bit.\"")
end
write(man,crlf ? replace(t,"\n"=>"\r\n") : t);n=TOML.parsefile(man)
bad=[f for (f,x) in n["sha256"] if isfile(joinpath(D,f)) && h(joinpath(D,f))!=x];println(isempty(bad) ? "manifest matches every installed file" : bad)
println(n["revision"]);println("files in the manifest: ",length(old["sha256"])," -> ",length(n["sha256"]));println(last(n["local_changes"],190))
