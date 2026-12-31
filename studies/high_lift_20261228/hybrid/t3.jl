# t3.jl <repo> <private root> <input.toml> <section.dat> <angle>,... : the same section on today's C mesh and on the mixed mesh, same settings, both from the lifting start. BACKEND=cpu|cuda, KIND=c,mixed, NCRIT (0: turbulent from the nose), RE, WALL
const DEV=get(ENV,"BACKEND","cuda");ENV["AIRFOIL_GPU_LOCK_DIR"]=normpath(joinpath(@__DIR__,"..","..","..","TEMP_DELETEABLE","GPU_LOCK.d"));ENV["LUDWIG_PRIVATE_ROOT"]=ARGS[2];filter!(p->p!="@v#.#",LOAD_PATH);const A=joinpath(ARGS[1],"apps","airfoil_web","src")
include(joinpath(A,"gpu_lock.jl"));include(joinpath(A,"lowspeed_native_loader.jl"));using TOML,Printf,KernelAbstractions,Serialization
const L_=AirfoilLowSpeedNative.load_native(joinpath(ARGS[1],"solvers","pbcav_s1030");gpu=DEV=="cuda");const P=L_.native;const C=TOML.parsefile(ARGS[3]);DEV=="cuda" && @eval using CUDA
let s=read(joinpath(@__DIR__,"..","..","stall_correction_20261227","case_run.jl"),String);for l in split(s,'\n');(startswith(l,"const TOP=") || startswith(l,"const E=")) && include_string(Main,String(l));end;end
include("hybrid.jl");const BE=DEV=="cuda" ? CUDABackend() : CPU();const WALL=parse(Float64,get(ENV,"WALL","400"));const OUT=joinpath(@__DIR__,"..","results","hybrid");mkpath(OUT)
function knobs(al)
    n=get(ENV,"NCRIT","0");e=merge(E,Dict("PB_ALPHA"=>string(al),"PB_RE"=>get(ENV,"RE","3e6"),"PB_FOIL"=>ARGS[4],"PB_SST_SEPARATION"=>"off"),n=="0" ? Dict{String,String}() : Dict("PB_SST_NCRIT"=>n));DEV=="cuda" || (e["PB_BACKEND"]="cpu")
    for x in split(get(ENV,"XK",""),';');x=="" && continue;a,b=split(x,"=";limit=2);e[String(a)]=String(b);end;k,src=P.read_knobs(e);P.apply_speed_auto!(k,src);P.pb_cpu_launch!(k["PB_CPU_LAUNCH"]);k,src
end
function mixed(b)
    X,Y,nw=wall_block(b.X,b.Y,b.NIW,b.NIF;jm=parse(Int,get(ENV,"JM","65")));src=wake_sources(X[end,1],Y[end,1];h0=0.012,slope=0.06,L=20.,w0=0.03,spread=0.01);t0=time()
    xn,yn,c,far=fill_quads([(X,Y,nw)];sources=src,g=parse(Float64,get(ENV,"GROW","0.2")),R=parse(Float64,get(ENV,"RFAR","40")),nfar=parse(Int,get(ENV,"NFAR","48")));@printf("mixed mesh in %.1f s\n",time()-t0);P.HybridBlocks("mixed",[P.hybrid_cblock(X,Y,nw)],xn[length(X)+1:end],yn[length(X)+1:end],c,far)
end
function run_one(kind,b0,al)
    k,_=knobs(al);b=kind=="mixed" ? mixed(b0) : b0;mh=P.build_faces(b);m=P.to_backend(BE,mh);fs=P.FreeStream(;alpha=al);bc=P.freeair_bcset(m,fs;backend=BE);cfg=P.freeair_config(k;backend=BE);st=P.allocate_state(m;backend=BE);w=P.pbwork(m,bc,cfg);tol=(steady_tol=k["PB_STEADY_TOL"],turb_steady_tol=k["PB_TURB_STEADY_TOL"])
    t0=time();G=P.lifting_circulation(m,bc,cfg,fs;work=w);P.vortex_projection_start!(st,m,bc,cfg,fs,G;work=w);pv=P.PointVortex(;relax=k["PB_VORTEX_RELAX"],every=k["PB_VORTEX_EVERY"],G);@printf("  start: circulation %.4f, %.1f s\n",G,time()-t0);flush(stdout)
    it=Ref(0);on=(s,r,l)->(it[]+=r.linear_its;DEV=="cpu" && (@printf("  step %3d outer %d its %4d steady %.2e CL %.5f CD %.6f %.0f s\n",r.step,r.outer,r.linear_its,r.steady,r.CL,r.CD,time()-t0);flush(stdout)))
    r=P.freeair_steady!(st,m,bc,cfg,fs;wall_cap=WALL,vortex=pv,work=w,on_step=on,tol...);t=w.turb.tr
    @printf("CASE %-6s alpha %5.2f %6d cells %-11s %4d steps %6d linear %6.1f s  CL %.6f CD %.6f CDp %.6f CDf %.6f CM %.6f\n",kind,al,m.nc,r.outcome,r.nstep,it[],time()-t0,r.loads.CL,r.loads.CD,r.loads.CDp,r.loads.CDf,r.loads.CM);t===nothing || println("  ",P.transition_line(t));flush(stdout)
    f=joinpath(OUT,@sprintf("%s_%s_%05.2f",first(splitext(basename(ARGS[4]))),kind*get(ENV,"TAG",""),al));P.write_surface_csv(f*".surface.csv",P.surface_distribution(r.lw,m,fs));serialize(joinpath(@__DIR__,"..","..","..","TEMP_DELETEABLE","hl_meshes",basename(f)*".flow"),(;xn=Array(m.xn),yn=Array(m.yn),cnode=Array(m.cnode),u=Array(P.lev(st.ux,1)),v=Array(P.lev(st.uy,1)),alpha=al))
end
function main()
    DEV=="cuda" && AirfoilLowSpeedNative.attach_graphs!(L_,CUDA)
    k,src=knobs(0.);b=P.cblocks(P.generate_v1(P.mesh_call(k,src));label="m");q=P.remap_spec(k);q===nothing || (b=P.remap_columns(b,q).blocks);b=P.freeair_blocks(b)
    for al in parse.(Float64,split(ARGS[5],',')), kind in split(get(ENV,"KIND","c,mixed"),',');run_one(kind,b,al);end
end
if DEV=="cuda";const H=AirfoilLowSpeedNative.take_lock!(L_,"mixed mesh test");try;AirfoilGPULock.gate_wait(()->P.gpu_gate("mixed mesh test"));Base.invokelatest(main);finally;AirfoilGPULock.release!(H);end;else;Base.invokelatest(main);end
