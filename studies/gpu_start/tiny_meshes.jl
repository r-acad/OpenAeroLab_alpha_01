# Which small meshes does the solver accept for the two preparation cases?   (CPU, meshes only)
using PBCavNativeCache;const P=PBCavNativeCache.PBCav
src0=read(joinpath(@__DIR__,"gpucache","src","PBCavGPUCache.jl"),String)
grab(a,b)=(i=findfirst(a,src0);j=findnext(b,src0,last(i));src0[first(i):last(j)])
eval(Meta.parse(grab("const COMMON",")\n")*""));eval(Meta.parse(grab("function section","\nend\n")))
d=mktempdir();S=section(joinpath(d,"s.dat"),0.0);B=section(joinpath(d,"b.dat"),0.01)
function mesh(own,foil)
    k,src=P.read_knobs(merge(COMMON,own,Dict("PB_FOIL"=>foil)));P.apply_speed_auto!(k,src)
    b=P.cblocks(P.generate_v1(P.mesh_call(k,src));label="tiny");q=P.remap_spec(k);q===nothing || (b=P.remap_columns(b,q).blocks)
    b=P.freeair_blocks(b);pl=nothing;haskey(own,"PB_BAFFLE") && ((b,pl)=P.apply_baffle(b,k))
    m=pl===nothing ? P.build_faces(b;backend=P.CPU()) : P.build_faces(b;backend=P.CPU(),baffle=pl)
    bk,ri,rj,rs=P.coarsen_blocks(b);mc=pl===nothing ? P.build_faces(bk;backend=P.CPU()) : P.build_faces(bk;backend=P.CPU(),baffle=P.coarsen_cuts(collect(P.BaffleCut,pl.cuts),ri,rj))
    (m.nc,mc.nc,b.NIW,b.NIF,b.NJ,b.NS)
end
row(tag,own,foil)=println(tag," -> ",try;mesh(own,foil);catch e;first(sprint(showerror,e),170);end)
for ms in ("96,48,1.5e-4,1.25,40,32","128,64,5e-5,1.25,40,32","128,64,2e-5,1.30,40,32","192,64,2e-5,1.25,40,48","192,96,7e-6,1.18,80,48"),le in ("0","1e-3")
    row("sharp $ms le=$le",Dict("PB_MESH"=>ms,"PB_MESH_LE_DS"=>le,"PB_MESH_TE_BASE"=>"0"),S);end
for ms in ("96,64,1.5e-4,1.20,40,32","128,64,1e-4,1.20,40,32","128,96,5e-5,1.15,60,48","192,128,3e-5,1.10,80,64"),nb in (16,24),h in ("0.01","0.02")
    dn=parse(Float64,split(ms,',')[3]);0.01/(2nb)>=dn || continue
    row("flap $ms nb=$nb h=$h",Dict("PB_MESH"=>ms,"PB_MESH_LE_DS"=>"0","PB_MESH_TE_BASE"=>"$nb","PB_MESH_TE_DS"=>string(1.01*0.01/(2nb)),"PB_MESH_TE_TOPOLOGY"=>"strip","PB_MESH_REMAP"=>"common","PB_MESH_REMAP_STRIP"=>"graded","PB_TURB_MUT_BASE"=>"committed","PB_BAFFLE"=>"gurney:side=lower,h=$h"),B);end
