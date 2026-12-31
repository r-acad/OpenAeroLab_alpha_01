# The time from a new process to a finished steady solution on the GPU, by stage.   first_solve.jl <solver> <depot> <none|cache> <input.toml> <foil.dat>
const T0=time();const MODE=ARGS[3];note(s)=(println("[",lpad(round(time()-T0;digits=1),6),"] ",s);flush(stdout))
filter!(p->p!="@v#.#",LOAD_PATH);filter!(p->normpath(p)!=normpath(ARGS[2]),DEPOT_PATH);mkpath(ARGS[2]);pushfirst!(DEPOT_PATH,ARGS[2]);ENV["JULIA_DEPOT_PATH"]=join(DEPOT_PATH,';')
MODE=="cache" && push!(LOAD_PATH,joinpath(@__DIR__,"gpucache"));MODE=="variant" && push!(LOAD_PATH,joinpath(@__DIR__,"prefs"))
using TOML,Printf,KernelAbstractions
const REPO=normpath(joinpath(@__DIR__,"..","..","..","01_PUBLIC_PROJECT_REPOSITORY"));include(joinpath(REPO,"apps","airfoil_web","src","gpu_lock.jl"))
const EARLY=MODE=="variant" ? AirfoilGPULock.acquire!("GPU start test, preparation") : nothing
const N=Base.require(Base.PkgId(Base.UUID("6f0a2905-8233-4ec0-9ceb-66eb6ae42f8a"),"PBCavNativeCache"));const P=N.PBCav;note("solver loaded")
const C=TOML.parsefile(ARGS[4])
const E=merge(Dict{String,String}("PB_DOMAIN"=>"freeair","PB_STOP"=>"run","PB_FOIL"=>abspath(ARGS[5]),"PB_MESH"=>C["mesh"],"PB_MESH_LE_DS"=>string(C["le_ds"]),"PB_MESH_TE_BASE"=>"0","PB_TURBULENCE"=>"sst",
    "PB_SST_TU_INF"=>string(C["tu"]),"PB_SST_MUT_RATIO"=>string(C["mut_ratio"]),"PB_DT"=>string(C["dt"]),"PB_STEADY_TOL"=>string(C["steady_tol"]),"PB_TURB_STEADY_TOL"=>string(C["turb_steady_tol"]),
    "PB_N_OUTER_MAX"=>string(C["n_outer_max"]),"PB_VORTEX"=>"point","PB_VORTEX_EVERY"=>string(C["vortex_every"]),"PB_VORTEX_RELAX"=>string(C["vortex_relax"]),"PB_START"=>"kutta","PB_RE"=>string(C["reynolds"]),"PB_ALPHA"=>"4"),
    Dict{String,String}(C["knobs"]))
function solve(BE,attach)
    k,src=P.read_knobs(E);P.apply_speed_auto!(k,src);P.pb_cpu_launch!(k["PB_CPU_LAUNCH"]);b=P.cblocks(P.generate_v1(P.mesh_call(k,src));label="pbcav");q=P.remap_spec(k);q===nothing || (b=P.remap_columns(b,q).blocks)
    b=P.freeair_blocks(P.subdivide(b,k["PB_MESH_LEVEL"]));m=P.to_backend(BE,P.build_faces(b;backend=CPU()));note("mesh on the GPU, $(m.nc) cells");attach()
    fs=P.FreeStream(;alpha=4.0);bc=P.freeair_bcset(m,fs;backend=BE);cfg=P.freeair_config(k;backend=BE);st=P.allocate_state(m;backend=BE);w=P.pbwork(m,bc,cfg);G=P.kutta_circulation(m,bc,cfg,fs;work=w)[1]
    P.vortex_projection_start!(st,m,bc,cfg,fs,G;work=w);note("started");pv=P.PointVortex(;relax=k["PB_VORTEX_RELAX"],every=k["PB_VORTEX_EVERY"],G);tol=(steady_tol=k["PB_STEADY_TOL"],turb_steady_tol=k["PB_TURB_STEADY_TOL"])
    P.steady_coarse_start!(st,m,b,bc,cfg,fs,pv;work=w,wall_cap=300.0,tol...);note("coarse mesh done")
    r=P.freeair_steady!(st,m,bc,cfg,fs;wall_cap=300.0,vortex=pv,max_steps=1000,work=w,tol...);note(@sprintf("%s after %d steps, CL %.16g CD %.16g",r.outcome,r.nstep,r.loads.CL,r.loads.CD))
end
const HELD=EARLY===nothing ? AirfoilGPULock.acquire!("GPU start test") : EARLY;note("GPU lock taken")
try
    AirfoilGPULock.gate_wait(()->P.gpu_gate("GPU start test"));@eval using CUDA;note("CUDA loaded")
    att=if MODE=="variant";()->Base.invokelatest(N.attach_graphs!) elseif MODE=="cache";g=Base.require(Base.PkgId(Base.UUID(TOML.parsefile(joinpath(@__DIR__,"gpucache","Project.toml"))["uuid"]),"PBCavGPUCache"));note("prepared GPU code loaded");()->Base.invokelatest(g.attach!)
        else ()->Base.invokelatest(P.pb_graph_backend!,f->Base.invokelatest(CUDA.capture,f),CUDA.instantiate,CUDA.launch) end
    for i in 1:2;Base.invokelatest(()->solve(CUDA.CUDABackend(),att));end
    cis=[k[1] for k in keys(Base.invokelatest(CUDA.compiler_cache,Base.invokelatest(CUDA.context))) if k[1] isa Core.CodeInstance];note(string(length(cis)," kernels, ",count(c->Base.object_build_id(c)!==nothing,cis)," stored with a package"))
    for c in cis;Base.object_build_id(c)===nothing && println("   not stored: ",first(string(c.def isa Core.MethodInstance ? c.def.specTypes : c.def.def.specTypes),230));end
finally
    AirfoilGPULock.release!(HELD);note("released")
end
