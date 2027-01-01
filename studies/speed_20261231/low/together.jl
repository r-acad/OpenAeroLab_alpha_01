# together.jl <repo> <private root> <input.toml> <foil> <mesh level> <angles, comma separated> <steps>: 1. where the card's time goes in a step (kernels, gaps between them); 2. the same marches one after another and side by side in one process (one task and one stream each): seconds, and whether every number is the same
ENV["AIRFOIL_GPU_LOCK_DIR"]=normpath(joinpath(@__DIR__,"..","..","..","TEMP_DELETEABLE","GPU_LOCK.d"));ENV["LUDWIG_PRIVATE_ROOT"]=ARGS[2];filter!(p->p!="@v#.#",LOAD_PATH);const A=joinpath(ARGS[1],"apps","airfoil_web","src")
include(joinpath(A,"gpu_lock.jl"));include(joinpath(A,"lowspeed_native_loader.jl"));const T0=time()
using TOML,Printf,KernelAbstractions
const L_=AirfoilLowSpeedNative.load_native(joinpath(ARGS[1],"solvers","pbcav_s1030");gpu=true);const P=L_.native;const C=TOML.parsefile(ARGS[3]);using CUDA
say(t)=(println(@sprintf("[%6.1f s] ",time()-T0),t);flush(stdout));const NS=parse(Int,ARGS[7]);const AN=parse.(Float64,split(ARGS[6],','))
function setup(AL)
    E=merge(Dict{String,String}(k=>string(v) for (k,v) in C["knobs"]),Dict("PB_FOIL"=>ARGS[4],"PB_MESH_LEVEL"=>ARGS[5],"PB_DOMAIN"=>"freeair","PB_STOP"=>"run","PB_ALPHA"=>string(AL),"PB_RE"=>"3e6","PB_LINE_SOLVER"=>"pcr_split"))
    BE=CUDABackend();k,src=P.read_knobs(E);P.apply_speed_auto!(k,src);P.pb_cpu_launch!(k["PB_CPU_LAUNCH"]);b=P.cblocks(P.generate_v1(P.mesh_call(k,src));label="m");q=P.remap_spec(k)
    q===nothing || (b=P.remap_columns(b,q).blocks);b=P.freeair_blocks(P.subdivide(b,k["PB_MESH_LEVEL"]));b,plan=P.apply_baffle(b,k)
    m=P.to_backend(BE,P.build_faces(b;backend=CPU(),baffle=plan));fs=P.FreeStream(;alpha=AL);bc=P.freeair_bcset(m,fs;backend=BE);cfg=P.freeair_config(k;backend=BE)
    st=P.allocate_state(m;backend=BE);w=P.pbwork(m,bc,cfg);G=P.lifting_circulation(m,bc,cfg,fs;work=w);P.vortex_projection_start!(st,m,bc,cfg,fs,G;work=w)
    vortex(G)=P.PointVortex(;relax=k["PB_VORTEX_RELAX"],every=k["PB_VORTEX_EVERY"],G);tol=(steady_tol=k["PB_STEADY_TOL"],turb_steady_tol=k["PB_TURB_STEADY_TOL"])
    c=(;m,fs,bc,cfg,st,w,vortex,tol,AL);pv=vortex(G);P.freeair_steady!(st,m,bc,cfg,fs;wall_cap=300.0,vortex=pv,max_steps=4,work=w,tol...);x,g=P._steady_snapshot(st,pv.G);(;c...,x,g,BE)
end
function go(c,n)
    P._steady_restore!(c.st,c.x);P.set_farfield!(c.bc,c.m,c.fs,c.g;backend=c.BE);CUDA.synchronize();t=time();r=P.freeair_steady!(c.st,c.m,c.bc,c.cfg,c.fs;wall_cap=300.0,vortex=c.vortex(c.g),max_steps=n,work=c.w,c.tol...);CUDA.synchronize()
    (t=time()-t,cl=r.loads.CL,cd=r.loads.CD,k=r.steady.krylov,n=r.nstep)
end
function main()
    AirfoilLowSpeedNative.attach_graphs!(L_,CUDA);cs=[setup(a) for a in AN];say("$(length(cs)) cases of $(cs[1].m.nc) cells ready; card memory in use $(round((CUDA.total_memory()-CUDA.available_memory())/2^30,digits=2)) GB");go(cs[1],2)
    p=CUDA.@profile go(cs[1],3);d=p.device;tot=Dict{String,Tuple{Int,Float64}}();for r in 1:length(d.start);k=first(split(string(d.name[r]),'('));(n,t)=get(tot,k,(0,0.));tot[k]=(n+1,t+d.stop[r]-d.start[r]);end
    o=sortperm(d.start);busy=0.;e=-Inf;for i in o;a=max(d.start[i],e);d.stop[i]>a && (busy+=d.stop[i]-a);e=max(e,d.stop[i]);end;span=maximum(d.stop)-minimum(d.start)
    @printf("three steps: %d kernels and copies in %.3f s; the card works %.0f %% of that time; mean %.1f microseconds each\n",length(d.start),span,100busy/span,1e6*busy/length(d.start));for (k,(n,t)) in first(sort(collect(tot);by=x->-x[2][2]),22);@printf("   %-46s %6d times %8.2f ms, %6.1f microseconds each\n",first(k,46),n,1000t,1e6t/n);end;flush(stdout)
    one=[go(c,NS) for c in cs];for (c,r) in zip(cs,one);@printf("alone    alpha %5.1f: %.2f s, %d linear iterations, CL %.15g CD %.15g\n",c.AL,r.t,r.k,r.cl,r.cd);end;flush(stdout)
    for K in 2:length(cs)
        t=time();rs=fetch.([Threads.@spawn go($c,NS) for c in cs[1:K]]);t=time()-t;s=sum(r.t for r in one[1:K])
        @printf("%d side by side: %.2f s against %.2f s one after another: %.2f times faster; same numbers: %s\n",K,t,s,s/t,all(a.cl===b.cl && a.cd===b.cd && a.k==b.k for (a,b) in zip(rs,one)));flush(stdout)
    end
end
const H=AirfoilLowSpeedNative.take_lock!(L_,"speed study: several angles side by side");try;AirfoilGPULock.gate_wait(()->P.gpu_gate("several angles side by side"));Base.invokelatest(main);finally;AirfoilGPULock.release!(H);end
