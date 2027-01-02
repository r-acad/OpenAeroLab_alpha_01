# check_family.jl <repo> <private root> <section.dat> [levels] : builds the family on the processor and prints what the standard compares
ENV["LUDWIG_PRIVATE_ROOT"]=ARGS[2];filter!(p->p!="@v#.#",LOAD_PATH);using TOML,Printf,KernelAbstractions
include(joinpath(ARGS[1],"apps","airfoil_web","src","lowspeed_native_loader.jl"));include("family.jl");merge!(LEVELS,Dict("t"=>(960,128,142),"n"=>(640,128,214),"k"=>(640,192,142)))
const L_=AirfoilLowSpeedNative.load_native(joinpath(ARGS[1],"solvers","pbcav_s1030");gpu=false);const P=L_.native;const C=TOML.parsefile(joinpath(@__DIR__,"fine.toml"))
const E=merge(Dict{String,String}("PB_MESH"=>C["mesh"],"PB_MESH_LE_DS"=>string(C["le_ds"]),"PB_MESH_TE_BASE"=>"0","PB_TURBULENCE"=>"sst","PB_DOMAIN"=>"freeair","PB_FOIL"=>ARGS[3]),Dict{String,String}(k=>string(v) for (k,v) in C["knobs"] if startswith(k,"PB_MESH")))
function main()
    k,src=P.read_knobs(E);call=P.mesh_call(k,src);b=P.cblocks(P.generate_v1(call);label="m");b=P.freeair_blocks(P.remap_columns(b,P.remap_spec(k)).blocks);cv=P.section_curve(P.foil_path(call));last=nothing
    for l in split(length(ARGS)>3 ? ARGS[4] : "c,m,f,x",',');n=LEVELS[l];t=time();y=resample(P,b,cv,n...);c,mv=y isa Tuple ? y : (y,0.);q=measures(c)
        @printf("%s %4dx%3dx%3d %7d cells  first cell %.3e  nose %.3e  edge %.3e  0.3-0.6 %.3e  largest %.3e  wake %.3e  growth %.4f/%.4f  neighbours %.3f  turn %.2f  corner %.1f  bad %d  moved %.1e  %.1f s\n",l,n...,q.cells,q.h_med,q.ds_le,q.ds_te,q.ds_mid,q.ds_max,q.wake1,q.g50,q.g95,q.ratio,q.turn,q.corner,q.bad,mv,time()-t)
        if last!==nothing;p,m=last;r=sqrt(q.cells/p.cells);@printf("    r %.4f: first cell %.3f nose %.3f edge %.3f 0.3-0.6 %.3f largest %.3f wake %.3f (each / r); growth^r / growth before %.4f\n",r,(getfield(p,f)/getfield(q,f)/r for f in (:h_med,:ds_le,:ds_te,:ds_mid,:ds_max,:wake1))...,q.g50^r/p.g50);end
        last=(q,n);flush(stdout);end
end
Base.invokelatest(main)
