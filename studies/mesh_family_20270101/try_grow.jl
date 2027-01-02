# try_grow.jl <repo> <private root> <section.dat> <name of candidates.jl> ... : those meshes on the processor: rows, cells, growth, quality, cell heights at the nose and at the end of the wake
ENV["LUDWIG_PRIVATE_ROOT"]=ARGS[2];filter!(p->p!="@v#.#",LOAD_PATH);using TOML,Printf,KernelAbstractions
include(joinpath(ARGS[1],"apps","airfoil_web","src","lowspeed_native_loader.jl"));include("family.jl");include("regrow.jl");include("candidates.jl")
const L_=AirfoilLowSpeedNative.load_native(joinpath(ARGS[1],"solvers","pbcav_s1030");gpu=false);const P=L_.native;const C=TOML.parsefile(joinpath(@__DIR__,"fine.toml"))
const E0=merge(Dict{String,String}("PB_MESH"=>C["mesh"],"PB_MESH_LE_DS"=>string(C["le_ds"]),"PB_MESH_TE_BASE"=>"0","PB_TURBULENCE"=>"sst","PB_DOMAIN"=>"freeair","PB_FOIL"=>ARGS[3]),Dict{String,String}(k=>string(v) for (k,v) in C["knobs"] if startswith(k,"PB_MESH")))
function main()
    k,src=P.read_knobs(E0);p=P.cblocks(P.generate_v1(P.mesh_call(k,src));label="m");b0=P.freeair_blocks(P.remap_columns(p,P.remap_spec(k)).blocks)
    for law in vcat("-",ARGS[4:end])
        b=law=="-" ? b0 : (y=resample(P,b0,P.section_curve(ARGS[3]),LEVELS[law]...);regrow(P,y isa Tuple ? y[1] : y;GROW[law]...)[1]);q=measures(b);lo,up=b.NIW+1,b.NIW+b.NIF+1
        for (nm,i) in (("nose",lo-1+argmin(b.X[lo:up,1])+20),("wake end",b.NI-3));s=0.;h0=0.;gm=0.;o=String[];goal=[1e-5,1e-4,1e-3,.01,.03,.1,.3,1.,10.];for j in 1:b.NJ;h=hypot(b.X[i,j+1]-b.X[i,j],b.Y[i,j+1]-b.Y[i,j]);s+=h;j>1 && (gm=max(gm,h/h0,h0/h));h0=h;if !isempty(goal)&&s>=goal[1];popfirst!(goal);push!(o,@sprintf("%.1g:%.1e",s,h));end;end
        @printf("%-24s %-8s %d rows, %d cells, first %.2e, largest growth %.3f, corner %.1f deg, bad %d | %s\n",law,nm,b.NJ,b.NI*b.NJ,q.h_med,gm,q.corner,q.bad,join(o," "));end;flush(stdout)
    end
end
Base.invokelatest(main)
