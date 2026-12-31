# cycle_gpu.jl <repo> <private root> <input.toml> <section> <Re> <ncrit> <angle>:<hold steps, 0 = never> ...: the correction as published on the card, from the usual start.
# Which cells change the limiter's constant from step to step over the last 60 steps, and does the run settle when the constants are held (SteadyOptions.sep_hold)?
ENV["AIRFOIL_GPU_LOCK_DIR"]=normpath(joinpath(@__DIR__,"..","..","TEMP_DELETEABLE","GPU_LOCK.d"));ENV["LUDWIG_PRIVATE_ROOT"]=ARGS[2];filter!(p->p!="@v#.#",LOAD_PATH);const A=joinpath(ARGS[1],"apps","airfoil_web","src")
include(joinpath(A,"gpu_lock.jl"));include(joinpath(A,"lowspeed_native_loader.jl"));using TOML,Printf,KernelAbstractions
const L_=AirfoilLowSpeedNative.load_native(joinpath(ARGS[1],"solvers","pbcav_s1030");gpu=true);const P=L_.native;const C=TOML.parsefile(ARGS[3]);using CUDA
let s=read(joinpath(@__DIR__,"case_run.jl"),String);for l in split(s,'\n');(startswith(l,"const TOP=") || startswith(l,"const E=")) && include_string(Main,String(l));end;end
function one(al,hold)
    BE=CUDABackend();AirfoilLowSpeedNative.attach_graphs!(L_,CUDA)
    e=merge(E,Dict("PB_ALPHA"=>string(al),"PB_RE"=>ARGS[5],"PB_SST_NCRIT"=>ARGS[6],"PB_FOIL"=>joinpath(@__DIR__,"sections",ARGS[4]*".dat"),"PB_SST_SEPARATION"=>get(ENV,"SEP","griffin2026")))
    k,src=P.read_knobs(e);P.apply_speed_auto!(k,src);P.pb_cpu_launch!(k["PB_CPU_LAUNCH"]);b=P.cblocks(P.generate_v1(P.mesh_call(k,src));label="m");q=P.remap_spec(k);q===nothing || (b=P.remap_columns(b,q).blocks);b=P.freeair_blocks(b)
    m=P.to_backend(BE,P.build_faces(b;backend=CPU()));fs=P.FreeStream(;alpha=al);bc=P.freeair_bcset(m,fs;backend=BE);cfg=P.freeair_config(k;backend=BE)
    st=P.allocate_state(m;backend=BE);w=P.pbwork(m,bc,cfg);G=P.lifting_circulation(m,bc,cfg,fs;work=w);P.vortex_projection_start!(st,m,bc,cfg,fs,G;work=w);pv=P.PointVortex(;relax=k["PB_VORTEX_RELAX"],every=k["PB_VORTEX_EVERY"],G)
    tol=(steady_tol=k["PB_STEADY_TOL"],turb_steady_tol=k["PB_TURB_STEADY_TOL"]);q=P.steady_coarse_start!(st,m,b,bc,cfg,fs,pv;work=w,wall_cap=120.,tol...);println(P.coarse_start_line(q))
    keep=NamedTuple[];T=w.turb;ro=cfg.rho_l
    on=(s,r,l)->(length(keep)>=60 && popfirst!(keep);g=map(Array,(w.gux,w.guy,w.gvx,w.gvy,T.F2,T.w,T.a1,T.k,P.lev(st.mut,1),T.kcut,T.wcut));ra=@.(sqrt(2*(g[1]^2+g[4]^2)+(g[2]+g[3])^2)*g[5]/g[6]);push!(keep,(;r=ra,w=g[6],a1=g[7],k=g[8],mut=g[9],kcut=g[10],wcut=g[11])));t0=time()
    r=P.freeair_steady!(st,m,bc,cfg,fs;opt=P.SteadyOptions(;sep_hold=hold),wall_cap=150.,max_steps=hold==0 ? 300 : typemax(Int),vortex=pv,work=w,on_step=on,tol...);h=r.hist
    @printf("RUN %s alpha %.2f hold after %d: %s %d steps %.0f s CL %.6f CD %.6f, held from step %d, misfits %s\n",ARGS[4],al,hold,r.outcome,r.nstep,time()-t0,r.loads.CL,r.loads.CD,r.steady.held,r.steady.misfits)
    for i in unique(clamp.(vcat(1:max(1,length(h)÷16):length(h),length(h)-5:length(h)),1,length(h)));x=h[i];@printf("   %5d R %.2e k %.2e w %.2e CL %.6f CD %.6f\n",x.step,x.steady,x.steady_k,x.steady_w,x.CL,x.CD);end
    N=length(keep);nc=m.nc;x=Array(m.xc);y=Array(m.yc);d=Array(T.wdist);ci=Array(m.ci);cj=Array(m.cj)
    acts=[(q.r.>=.31).&(abs.(q.a1).<.31) for q in keep];lim=[q.r.>=.31 for q in keep];fl=sum(acts[i].!=acts[i-1] for i in 2:N);fa=sum((keep[i].a1.<.31).!=(keep[i-1].a1.<.31) for i in 2:N);fm=sum(lim[i].!=lim[i-1] for i in 2:N)
    println("   over the last ",N-1," steps: cells where the correction starts or stops acting ",count(>(0),fl),", where the criterion changes ",count(>(0),fa),", where the limiter does ",count(>(0),fm),"; per step (last ten): ",[count(acts[i].!=acts[i-1]) for i in N-9:N])
    amp(f)=[(a=minimum(getfield(q,f)[c] for q in keep);b=maximum(getfield(q,f)[c] for q in keep);(b-a)/max(abs(b),1e-300)) for c in 1:nc]
    A=(k=amp(:k),w=amp(:w),mut=amp(:mut));show1(c)=@printf("     cell %6d (%4d,%3d) x %.5f y %+.6f d %.2e  swings k %.1e w %.1e mu_t %.1e  S F2/w %.4f to %.4f  a1 %.3f  acts changed %d times, bounds k %.1e w %.1e\n",c,ci[c],cj[c],x[c],y[c],d[c],A.k[c],A.w[c],A.mut[c],extrema(q.r[c] for q in keep)...,keep[end].a1[c],fl[c],maximum(q.kcut[c] for q in keep),maximum(q.wcut[c] for q in keep))
    for f in (:mut,:k,:w);println("   largest swings of ",f,"; cells above 1e-3: ",count(>(1e-3),getfield(A,f)));foreach(show1,partialsortperm(getfield(A,f),1:10;rev=true));end
    println("   cells that start or stop acting most often");foreach(show1,[c for c in partialsortperm(fl,1:15;rev=true) if fl[c]>0]);flush(stdout)
end
const HL=AirfoilLowSpeedNative.take_lock!(L_,"stall correction, hold test");try;AirfoilGPULock.gate_wait(()->P.gpu_gate("stall correction, hold test"))
    for a in ARGS[7:end];q=split(a,':');try;Base.invokelatest(one,parse(Float64,q[1]),parse(Int,q[2]));catch e;println("FAILED ",a," ",first(sprint(showerror,e),1200));flush(stdout);end;end
finally;AirfoilGPULock.release!(HL);end
