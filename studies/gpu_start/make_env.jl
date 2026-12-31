# The companion package's environment: the solver's own locked versions plus the solver itself by path.  make_env.jl <solver>/src/pbcav <package folder>
using TOML,UUIDs
const S=ARGS[1];const D=ARGS[2];proj=TOML.parsefile(joinpath(S,"Project.toml"));man=TOML.parsefile(joinpath(S,"Manifest.toml"))
f=joinpath(D,"Project.toml");id=isfile(f) ? TOML.parsefile(f)["uuid"] : string(uuid4());gc=only(man["deps"]["GPUCompiler"])["uuid"]
open(f,"w") do io
    println(io,"name = \"PBCavGPUCache\"\nuuid = \"$id\"\nversion = \"0.1.0\"\n\n[deps]")
    for n in ("CUDA","KernelAbstractions","PrecompileTools");println(io,n," = \"",proj["deps"][n],"\"");end
    println(io,"PBCavNativeCache = \"",proj["uuid"],"\"\n\n[extras]\nGPUCompiler = \"$gc\"")
end
man["deps"]["PBCavNativeCache"]=[Dict("path"=>replace(relpath(S,D),'\\'=>'/'),"uuid"=>proj["uuid"],"version"=>proj["version"],"deps"=>sort(collect(keys(proj["deps"]))))]
delete!(man,"project_hash");open(io->TOML.print(io,man;sorted=true),joinpath(D,"Manifest.toml"),"w")
write(joinpath(D,"LocalPreferences.toml"),"[GPUCompiler]\ndisk_cache = \"true\"\n");println(read(f,String))
