# nose_normal.jl <repo> <private root> <section.dat> : cells above the nose of the app's Standard and Fine meshes: how long each cell is away from the wall and along it, at given heights
ENV["LUDWIG_PRIVATE_ROOT"]=ARGS[2];filter!(p->p!="@v#.#",LOAD_PATH);using TOML,Printf,KernelAbstractions
include(joinpath(ARGS[1],"apps","airfoil_web","src","lowspeed_native_loader.jl"));include("family.jl")
const L_=AirfoilLowSpeedNative.load_native(joinpath(ARGS[1],"solvers","pbcav_s1030");gpu=false);const P=L_.native;const C=TOML.parsefile(joinpath(@__DIR__,"fine.toml"))
const E0=merge(Dict{String,String}("PB_MESH"=>C["mesh"],"PB_MESH_LE_DS"=>string(C["le_ds"]),"PB_MESH_TE_BASE"=>"0","PB_TURBULENCE"=>"sst","PB_DOMAIN"=>"freeair","PB_FOIL"=>ARGS[3]),Dict{String,String}(k=>string(v) for (k,v) in C["knobs"] if startswith(k,"PB_MESH")))
const STD=Dict("PB_MESH"=>"384,128,7e-6,1.18,80,96","PB_MESH_LE_DS"=>"2e-4","PB_MESH_REMAP"=>"common","PB_MESH_REMAP_LAW"=>"128,1.12,5")
function main()
    for (l,e) in (("Standard",(d=merge(E0,STD);delete!(d,"PB_MESH_TE_DS");d)),("Fine",E0))
        k,src=P.read_knobs(e);b=P.cblocks(P.generate_v1(P.mesh_call(k,src));label="m");b=P.freeair_blocks(P.remap_columns(b,P.remap_spec(k)).blocks);lo,up=b.NIW+1,b.NIW+b.NIF+1;le=lo-1+argmin(b.X[lo:up,1])
        for x in (.0005,.003,.01,.05);i=le+argmin([abs(b.X[q,1]-x) for q in le:up])-1;@printf("%-8s upper side x %.4f (%d cells across)\n",l,b.X[i,1],b.NJ);println("   height      cell height   growth   cell length   off the normal")
            tx,ty=b.X[i+1,1]-b.X[i-1,1],b.Y[i+1,1]-b.Y[i-1,1];t=hypot(tx,ty);s=0.;nx=0;goal=[1e-5,3e-5,1e-4,3e-4,1e-3,3e-3,.01,.03,.1,.3,1.,3.,10.]
            for j in 1:b.NJ;dx,dy=b.X[i,j+1]-b.X[i,j],b.Y[i,j+1]-b.Y[i,j];h=hypot(dx,dy);s+=h;if !isempty(goal)&&s>=goal[1];popfirst!(goal);hp=hypot(b.X[i,j]-b.X[i,j-1],b.Y[i,j]-b.Y[i,j-1]);@printf("   %.2e   %.2e     %.3f    %.2e      %5.1f deg\n",s,h,h/hp,hypot(b.X[i+1,j]-b.X[i,j],b.Y[i+1,j]-b.Y[i,j]),asind(abs(dx*tx+dy*ty)/h/t));end;end
        end
    end
end
Base.invokelatest(main)
