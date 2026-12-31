# start_gpu.jl <repo> <private root> <input.toml> <section> <Re> <ncrit> <angle>:<angle of the coarse start, or "same">[:<seconds>] ...: how does the coarse start end near the top, and does a start from the coarse flow at a lower angle settle?
# SEP = the correction (griffin2026 by default, off for the plain model); COARSE=off: the coarse start with the plain model, the correction only on the full mesh
ENV["AIRFOIL_GPU_LOCK_DIR"]=normpath(joinpath(@__DIR__,"..","..","TEMP_DELETEABLE","GPU_LOCK.d"));ENV["LUDWIG_PRIVATE_ROOT"]=ARGS[2];filter!(p->p!="@v#.#",LOAD_PATH);const A=joinpath(ARGS[1],"apps","airfoil_web","src")
include(joinpath(A,"gpu_lock.jl"));include(joinpath(A,"lowspeed_native_loader.jl"));using TOML,Printf,KernelAbstractions
const L_=AirfoilLowSpeedNative.load_native(joinpath(ARGS[1],"solvers","pbcav_s1030");gpu=true);const P=L_.native;const C=TOML.parsefile(ARGS[3]);using CUDA
let s=read(joinpath(@__DIR__,"case_run.jl"),String);for l in split(s,'\n');(startswith(l,"const TOP=") || startswith(l,"const E=")) && include_string(Main,String(l));end;end
show_hist(h,n)=for i in unique(clamp.(vcat(1:max(1,length(h)÷n):length(h),length(h)),1,length(h)));x=h[i];@printf("   %5d R %.2e k %.2e w %.2e CL %.6f CD %.6f\n",x.step,x.steady,x.steady_k,x.steady_w,x.CL,x.CD);end
function one(al,from,cap)
    BE=CUDABackend();AirfoilLowSpeedNative.attach_graphs!(L_,CUDA)
    e=merge(E,Dict("PB_ALPHA"=>string(al),"PB_RE"=>ARGS[5],"PB_SST_NCRIT"=>ARGS[6],"PB_FOIL"=>joinpath(@__DIR__,"sections",ARGS[4]*".dat"),"PB_SST_SEPARATION"=>get(ENV,"SEP","griffin2026")))
    k,src=P.read_knobs(e);P.apply_speed_auto!(k,src);P.pb_cpu_launch!(k["PB_CPU_LAUNCH"]);b=P.cblocks(P.generate_v1(P.mesh_call(k,src));label="m");q=P.remap_spec(k);q===nothing || (b=P.remap_columns(b,q).blocks);b=P.freeair_blocks(b)
    m=P.to_backend(BE,P.build_faces(b;backend=CPU()));fs=P.FreeStream(;alpha=al);f0=P.FreeStream(;alpha=from);bc=P.freeair_bcset(m,f0;backend=BE);cfg=P.freeair_config(k;backend=BE)
    st=P.allocate_state(m;backend=BE);w=P.pbwork(m,bc,cfg);G=P.lifting_circulation(m,bc,cfg,f0;work=w);P.vortex_projection_start!(st,m,bc,cfg,f0,G;work=w);pv=P.PointVortex(;relax=k["PB_VORTEX_RELAX"],every=k["PB_VORTEX_EVERY"],G)
    tol=(steady_tol=k["PB_STEADY_TOL"],turb_steady_tol=k["PB_TURB_STEADY_TOL"]);H=[];plain=get(ENV,"COARSE","")=="off";cs=cfg;ws=w;if plain;kp,sp=P.read_knobs(merge(e,Dict("PB_SST_SEPARATION"=>"off")));P.apply_speed_auto!(kp,sp);cs=P.freeair_config(kp;backend=BE);ws=P.pbwork(m,bc,cs);end
    q=P.steady_coarse_start!(st,m,b,bc,cs,f0,pv;work=ws,wall_cap=120.,on_step=(s,r,l)->push!(H,r),tol...)
    plain && q.used && w.turb.tr!==nothing && P.restart_transition!(w.turb.tr,ws.turb.tr.up.s,ws.turb.tr.lo.s;handed=true)
    @printf("RUN %s alpha %.2f, coarse start at %.2f%s\n",ARGS[4],al,from,plain ? " with the plain model" : "");println(P.coarse_start_line(q));show_hist(H,14);from==al || P.set_farfield!(bc,m,fs,pv.G;backend=BE);t0=time()
    way=NTuple{3,Float64}[];on=(s,r,l)->(t=w.turb.tr;t===nothing || (isempty(way) || way[end][2:3]!=P.transition_stations(t)) && push!(way,(Float64(r.step),P.transition_stations(t)...)))
    r=P.freeair_steady!(st,m,bc,cfg,fs;wall_cap=cap,vortex=pv,work=w,on_step=on,tol...)
    @printf("  %s %d steps %.0f s CL %.6f CD %.6f restarts %d held from %d misfits %s\n",r.outcome,r.nstep,time()-t0,r.loads.CL,r.loads.CD,r.steady.restarts,r.steady.held,r.steady.misfits);show_hist(r.hist,14)
    w.turb.tr===nothing || (println("  ",P.transition_line(w.turb.tr));println("  way ",join([@sprintf("%d:%.4f/%.4f",x...) for x in way],' ')));flush(stdout)
end
const HL=AirfoilLowSpeedNative.take_lock!(L_,"stall correction, start test");try;AirfoilGPULock.gate_wait(()->P.gpu_gate("stall correction, start test"))
    for a in ARGS[7:end];q=split(a,':');al=parse(Float64,q[1]);try;Base.invokelatest(one,al,q[2]=="same" ? al : parse(Float64,q[2]),length(q)>2 ? parse(Float64,q[3]) : 240.);catch e;println("FAILED ",a," ",first(sprint(showerror,e),1200));flush(stdout);end;end
finally;AirfoilGPULock.release!(HL);end
