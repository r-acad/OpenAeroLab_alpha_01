# hold_gpu.jl <repo> <private root> <input.toml> <section> <Re> <ncrit> <angle>:<hold steps, 0 = never> ...: the correction as published on the card, from the usual start.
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
    H=Vector{Float64}[];on=(s,r,l)->(length(H)>=60 && popfirst!(H);push!(H,Array(w.turb.a1)));t0=time()
    r=P.freeair_steady!(st,m,bc,cfg,fs;opt=P.SteadyOptions(;sep_hold=hold),wall_cap=240.,max_steps=hold==0 ? 420 : typemax(Int),vortex=pv,work=w,on_step=on,tol...);h=r.hist
    @printf("RUN %s alpha %.2f hold after %d: %s %d steps %.0f s CL %.6f CD %.6f, held from step %d, misfits %s\n",ARGS[4],al,hold,r.outcome,r.nstep,time()-t0,r.loads.CL,r.loads.CD,r.steady.held,r.steady.misfits)
    for i in unique(clamp.(vcat(1:max(1,length(h)÷16):length(h),length(h)-3:length(h)),1,length(h)));x=h[i];@printf("   %5d R %.2e k %.2e w %.2e CL %.6f CD %.6f\n",x.step,x.steady,x.steady_k,x.steady_w,x.CL,x.CD);end
    n=zeros(Int,m.nc);for i in 2:length(H);n.+=H[i].!=H[i-1];end;c=sort(findall(>(0),n);by=i->-n[i]);x=Array(m.xc);y=Array(m.yc);T=w.turb;g=map(Array,(w.gux,w.guy,w.gvx,w.gvy,T.F2,T.w))
    act(i)=sqrt(2*(g[1][i]^2+g[4][i]^2)+(g[2][i]+g[3][i])^2)*g[5][i]/g[6][i];println("   cells whose constant changed in the last ",length(H)-1," steps: ",length(c),", with the limiter acting (S F2/w > 0.31): ",count(i->act(i)>.31,c))
    for i in c[1:min(end,25)];@printf("     x %.4f y %+.5f  %2d changes  S F2/w %.4f  constant now %.3f\n",x[i],y[i],n[i],act(i),Array(T.a1)[i]);end;flush(stdout)
end
const HL=AirfoilLowSpeedNative.take_lock!(L_,"stall correction, hold test");try;AirfoilGPULock.gate_wait(()->P.gpu_gate("stall correction, hold test"))
    for a in ARGS[7:end];q=split(a,':');try;Base.invokelatest(one,parse(Float64,q[1]),parse(Int,q[2]));catch e;println("FAILED ",a," ",first(sprint(showerror,e),1200));flush(stdout);end;end
finally;AirfoilGPULock.release!(HL);end
