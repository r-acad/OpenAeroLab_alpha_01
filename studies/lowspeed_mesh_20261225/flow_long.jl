# flow_long.jl: flow.jl with the history of the run written to <output folder>/history_*.csv (26 Dec, for the run that the time limit stopped); otherwise the same
# flow.jl <repo> <private root> <output folder> <section:alpha:mesh:level,...>: steady runs on Airfoil Lab's blunt-edge mesh with the app's own settings, on the GPU
#   mesh old (straight refinement, the generator's nose) | new (smooth, nose interval 0.08 of the nose radius, at most 0.002) | smooth | nose (one of the two changes only); level 1 Standard, 2 Fine
const REPO=ARGS[1];ENV["AIRFOIL_GPU_LOCK_DIR"]=normpath(joinpath(@__DIR__,"..","..","TEMP_DELETEABLE","GPU_LOCK.d"));ENV["LUDWIG_PRIVATE_ROOT"]=ARGS[2];filter!(p->p!="@v#.#",LOAD_PATH)
const A=joinpath(REPO,"apps","airfoil_web","src");include(joinpath(A,"gpu_lock.jl"));include(joinpath(A,"lowspeed_native_loader.jl"));using Printf,KernelAbstractions
const L_=AirfoilLowSpeedNative.load_native(joinpath(REPO,"solvers","pbcav_s1030");gpu=true);const PBCav=L_.native;const P=PBCav;using CUDA
include("meshes.jl");include("nose.jl");include("direct.jl")
function run_one(c)
    sec,al,kind,lev=split(c,':');al=parse(Float64,al);lev=parse(Int,lev);BE=CUDABackend();AirfoilLowSpeedNative.attach_graphs!(L_,CUDA)
    b,k,call,src=new_or_old(String(sec),al,String(kind),lev;flow=Dict{String,Any}("lowspeed_march"=>"steady","lowspeed_gpu"=>true));P.apply_speed_auto!(k,src);P.pb_cpu_launch!(k["PB_CPU_LAUNCH"]);b=P.freeair_blocks(b)
    mc=P.build_faces(b;backend=CPU());m=P.to_backend(BE,mc);fs=P.FreeStream(;alpha=al);bc=P.freeair_bcset(m,fs;backend=BE);cfg=P.freeair_config(k;backend=BE)
    st=P.allocate_state(m;backend=BE);w=P.pbwork(m,bc,cfg);G=P.lifting_circulation(m,bc,cfg,fs;work=w);P.vortex_projection_start!(st,m,bc,cfg,fs,G;work=w);pv=P.PointVortex(;relax=k["PB_VORTEX_RELAX"],every=k["PB_VORTEX_EVERY"],G)
    cap=parse(Float64,get(ENV,"TR_WALL","1800"));tol=(steady_tol=k["PB_STEADY_TOL"],turb_steady_tol=k["PB_TURB_STEADY_TOL"]);t0=time();q=P.steady_coarse_start!(st,m,b,bc,cfg,fs,pv;work=w,wall_cap=0.4cap,tol...);println(P.coarse_start_line(q))
    tag=replace(basename(sec),".dat"=>"")*"_a$(al)_$(kind)_L$(lev)";hio=open(joinpath(ARGS[3],"history_$tag.csv"),"w");r=P.freeair_steady!(st,m,bc,cfg,fs;history=hio,opt=P.SteadyOptions(),wall_cap=cap,vortex=pv,work=w,tol...);close(hio);d=P.surface_distribution(r.lw,m,fs)
    tag=replace(basename(sec),".dat"=>"")*"_a$(al)_$(kind)_L$(lev)";P.write_surface_csv(joinpath(ARGS[3],"surface_$tag.csv"),d)
    cp=[parse(Float64,split(l,',')[findfirst(==("Cp"),split(readline(joinpath(ARGS[3],"surface_$tag.csv")),','))]) for l in readlines(joinpath(ARGS[3],"surface_$tag.csv"))[2:end] if !startswith(l,"#")]
    @printf("CASE %-6s alpha %5.2f %-6s level %d cells %6d %-10s %4d steps %6.1f s  CL %.6f CD %.6f CDp %.6f CDf %.6f CM %.6f  lowest Cp %.4f\n",basename(sec),al,kind,lev,m.nc,r.outcome,r.nstep,time()-t0,r.loads.CL,r.loads.CD,r.loads.CDp,r.loads.CDf,r.loads.CM,minimum(cp));flush(stdout)
end
mkpath(ARGS[3]);const H=AirfoilLowSpeedNative.take_lock!(L_,"low-speed mesh");try;AirfoilGPULock.gate_wait(()->P.gpu_gate("low-speed mesh"))
    for c in split(ARGS[4],',');try;Base.invokelatest(run_one,c);catch e;println("CASE ",c," FAILED ",first(sprint(showerror,e,catch_backtrace()),1500));flush(stdout);end;end
finally;AirfoilGPULock.release!(H);end
