# what takes the time in remap_columns:  julia --threads=1 --project=<solver>/src/pbcav remap_profile.jl <solver> <input.toml>
using TOML,Profile,SHA,KernelAbstractions
filter!(p->p!="@v#.#",LOAD_PATH);include(joinpath(ARGS[1],"..","..","apps","airfoil_web","src","lowspeed_native_loader.jl"));const P=AirfoilLowSpeedNative.load_native(ARGS[1]).native
const C=TOML.parsefile(ARGS[2])
E=Dict{String,String}("PB_DOMAIN"=>"freeair","PB_STOP"=>"run","PB_FOIL"=>C["foil"],"PB_MESH"=>C["mesh"],"PB_MESH_LE_DS"=>string(C["le_ds"]),"PB_MESH_TE_BASE"=>"0","PB_START"=>"kutta","PB_VORTEX"=>"point","PB_RE"=>string(C["reynolds"]),"PB_ALPHA"=>"0")
for (a,b) in C["knobs"];startswith(a,"PB_MESH") && (E[a]=b);end
k,s=P.read_knobs(E);B=P.cblocks(P.generate_v1(P.mesh_call(k,s));label="pbcav");q=P.remap_spec(k)
r=P.remap_columns(B,q);t=@elapsed P.remap_columns(B,q);println("second call ",t," s; hash ",join(r.blocks.hashes," "))
Profile.init(n=10^7,delay=0.005);Profile.clear();@profile P.remap_columns(B,q);Profile.print(stdout;format=:tree,maxdepth=40,mincount=60,C=false,noisefloor=2.0)
println(@timed(P.remap_columns(B,q)).bytes/1e9," GB allocated")
