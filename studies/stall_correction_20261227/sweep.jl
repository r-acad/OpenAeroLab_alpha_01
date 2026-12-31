# sweep.jl <repo> <private root> <input.toml> <name> <section> <Re> <ncrit; 0 = turbulent from the nose> <angle>:<plain|griffin|a number for a1 in place of 0.275> ...: legs one after another, each from the flow the leg before ended with (the first from the usual start):
# does the corrected model's answer depend on where the run comes from, and do angles past the top settle when they are approached step by step? results/sweep/<name>.csv
ENV["AIRFOIL_GPU_LOCK_DIR"]=normpath(joinpath(@__DIR__,"..","..","TEMP_DELETEABLE","GPU_LOCK.d"));ENV["LUDWIG_PRIVATE_ROOT"]=ARGS[2];filter!(p->p!="@v#.#",LOAD_PATH);const A=joinpath(ARGS[1],"apps","airfoil_web","src")
include(joinpath(A,"gpu_lock.jl"));include(joinpath(A,"lowspeed_native_loader.jl"));using TOML,Printf,KernelAbstractions;include("sep.jl")
const L_=AirfoilLowSpeedNative.load_native(joinpath(ARGS[1],"solvers","pbcav_s1030");gpu=true);const P=L_.native;const C=TOML.parsefile(ARGS[3]);using CUDA
let s=read(joinpath(@__DIR__,"..","laminar_design_20261226","judge_run.jl"),String);for l in split(s,'\n');(startswith(l,"const TOP=") || startswith(l,"const E=")) && include_string(Main,String(l));end;end
const LEGS=[(q=split(a,':');(parse(Float64,q[1]),String(q[2]))) for a in ARGS[8:end]];const OUT=joinpath(@__DIR__,"results","sweep",ARGS[4])
function sweep()
    BE=CUDABackend();AirfoilLowSpeedNative.attach_graphs!(L_,CUDA);st=nothing;G=0.;m=nothing;b=nothing
    open(OUT*".csv","w") do io;println(io,"leg,alpha,model,outcome,steps,seconds,CL,CD,separates")
    for (n,(al,model)) in enumerate(LEGS)
        e=merge(E,Dict("PB_ALPHA"=>string(al),"PB_RE"=>ARGS[6],"PB_SST_NCRIT"=>ARGS[7],"PB_FOIL"=>joinpath(@__DIR__,"sections",ARGS[5]*".dat"),"PB_SST_SEPARATION"=>model=="plain" ? "off" : model=="griffin" ? "griffin2026" : model*",-5e-4,0"),ARGS[7]=="0" ? Dict("PB_SST_LAMINAR"=>"0.01,0.01") : Dict{String,String}())
        k,src=P.read_knobs(e);P.apply_speed_auto!(k,src);P.pb_cpu_launch!(k["PB_CPU_LAUNCH"])
        if m===nothing;b=P.cblocks(P.generate_v1(P.mesh_call(k,src));label="m");q=P.remap_spec(k);q===nothing || (b=P.remap_columns(b,q).blocks);b=P.freeair_blocks(b);m=P.to_backend(BE,P.build_faces(b;backend=CPU()));end
        fs=P.FreeStream(;alpha=al);bc=P.freeair_bcset(m,fs;backend=BE);cfg=P.freeair_config(k;backend=BE);w=P.pbwork(m,bc,cfg);tol=(steady_tol=k["PB_STEADY_TOL"],turb_steady_tol=k["PB_TURB_STEADY_TOL"]);cap=parse(Float64,get(ENV,"TR_WALL","300"));t0=time()
        if st===nothing;st=P.allocate_state(m;backend=BE);G=P.lifting_circulation(m,bc,cfg,fs;work=w);P.vortex_projection_start!(st,m,bc,cfg,fs,G;work=w);pv=P.PointVortex(;relax=k["PB_VORTEX_RELAX"],every=k["PB_VORTEX_EVERY"],G);P.steady_coarse_start!(st,m,b,bc,cfg,fs,pv;work=w,wall_cap=.4cap,tol...)
        else;st.t=0.;st.nstep=0;st.dt=cfg.dt;P.set_farfield!(bc,m,fs,G;backend=BE);pv=P.PointVortex(;relax=k["PB_VORTEX_RELAX"],every=k["PB_VORTEX_EVERY"],G);end
        r=P.freeair_steady!(st,m,bc,cfg,fs;wall_cap=cap,vortex=pv,work=w,tol...);G=pv.G;f=@sprintf("%s_%02d_%05.2f_%s",OUT,n,al,model);P.write_surface_csv(f*".surface.csv",P.surface_distribution(r.lw,m,fs));c=[x for (x,q) in crossings(f*".surface.csv") if q]
        l=@sprintf("%d,%.2f,%s,%s,%d,%.0f,%.6f,%.6f,%s",n,al,model,r.outcome,r.nstep,time()-t0,r.loads.CL,r.loads.CD,isempty(c) ? "none" : @sprintf("%.3f",c[end]>.97 && length(c)>1 ? c[end-1] : c[1]));println(io,l);flush(io);println("LEG ",l);flush(stdout)
        r.outcome=="STEADY" || r.outcome==:STEADY || (println("a leg that does not settle ends the sweep");break)
    end;end
end
const H=AirfoilLowSpeedNative.take_lock!(L_,"stall correction, sweep "*ARGS[4]);try;AirfoilGPULock.gate_wait(()->P.gpu_gate("stall correction, sweep"));Base.invokelatest(sweep);finally;AirfoilGPULock.release!(H);end
