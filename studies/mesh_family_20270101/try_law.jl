# try_law.jl <repo> <private root> <section.dat> <law> ... : Fine meshes with other laws of the cell heights (rows,growth,height up to which it holds), on the processor: cells, growth, height of the cells near the section, quality
ENV["LUDWIG_PRIVATE_ROOT"]=ARGS[2];filter!(p->p!="@v#.#",LOAD_PATH);using TOML,Printf,KernelAbstractions
include(joinpath(ARGS[1],"apps","airfoil_web","src","lowspeed_native_loader.jl"));include("family.jl")
const L_=AirfoilLowSpeedNative.load_native(joinpath(ARGS[1],"solvers","pbcav_s1030");gpu=false);const P=L_.native;const C=TOML.parsefile(joinpath(@__DIR__,"fine.toml"))
const E0=merge(Dict{String,String}("PB_MESH"=>C["mesh"],"PB_MESH_LE_DS"=>string(C["le_ds"]),"PB_MESH_TE_BASE"=>"0","PB_TURBULENCE"=>"sst","PB_DOMAIN"=>"freeair","PB_FOIL"=>ARGS[3]),Dict{String,String}(k=>string(v) for (k,v) in C["knobs"] if startswith(k,"PB_MESH")))
function main()
    p=nothing;for law in ARGS[4:end]
        e=merge(E0,Dict("PB_MESH_REMAP_LAW"=>law))
        try
            k,src=P.read_knobs(e);p===nothing && (p=P.cblocks(P.generate_v1(P.mesh_call(k,src));label="m"));b=P.freeair_blocks(P.remap_columns(p,P.remap_spec(k)).blocks);q=measures(b);lo,up=b.NIW+1,b.NIW+b.NIF+1;i=lo-1+argmin(b.X[lo:up,1])+20
            s=0.;h0=0.;gm=0.;o=String[];goal=[1e-4,1e-3,.01,.03,.1,.3,1.,10.];for j in 1:b.NJ;h=hypot(b.X[i,j+1]-b.X[i,j],b.Y[i,j+1]-b.Y[i,j]);s+=h;j>1 && (gm=max(gm,h/h0));h0=h;if !isempty(goal)&&s>=goal[1];popfirst!(goal);push!(o,@sprintf("%.2g:%.1e",s,h));end;end
            @printf("%-14s %d cells across, %d cells, first %.2e, growth median %.3f largest %.3f, corner %.1f deg, bad %d | height:cell %s\n",law,b.NJ,b.NI*b.NJ,q.h_med,q.g50,gm,q.corner,q.bad,join(o," "))
        catch err;@printf("%-14s not built: %s\n",law,first(sprint(showerror,err),200));end;flush(stdout)
    end
end
Base.invokelatest(main)
