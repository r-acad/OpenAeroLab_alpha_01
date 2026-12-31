# Iterations and time of a few pseudo-steps from one stored mid-run state, for different settings of the coupled linear solver.
#   prec_variants.jl <repo> <private root> <input.toml with C+H knobs> <foil> <mesh level> <steps before> <state file> <variants: restart/au/sweeps/vcycles, comma separated> <steps>
ENV["AIRFOIL_GPU_LOCK_DIR"]=normpath(joinpath(@__DIR__,"..","..","TEMP_DELETEABLE","GPU_LOCK.d"));ENV["LUDWIG_PRIVATE_ROOT"]=ARGS[2];filter!(p->p!="@v#.#",LOAD_PATH);const A=joinpath(ARGS[1],"apps","airfoil_web","src");include(joinpath(A,"gpu_lock.jl"));include(joinpath(A,"lowspeed_native_loader.jl"))
using TOML,Printf,KernelAbstractions,Serialization
const L_=AirfoilLowSpeedNative.load_native(joinpath(ARGS[1],"solvers","pbcav_s1030");gpu=true);const P=L_.native;const C=TOML.parsefile(ARGS[3]);using CUDA
const E=merge(Dict{String,String}(k=>string(v) for (k,v) in C["knobs"]),Dict("PB_FOIL"=>ARGS[4],"PB_MESH_LEVEL"=>ARGS[5],"PB_DOMAIN"=>"freeair","PB_STOP"=>"run","PB_ALPHA"=>"4","PB_RE"=>"3e6"));say(t)=(println(@sprintf("[%6.1f s] ",time()-T0),t);flush(stdout));const T0=time()
function main()
    BE=CUDABackend();AirfoilLowSpeedNative.attach_graphs!(L_,CUDA);k,src=P.read_knobs(E);P.apply_speed_auto!(k,src);P.pb_cpu_launch!(k["PB_CPU_LAUNCH"]);b=P.cblocks(P.generate_v1(P.mesh_call(k,src));label="m");q=P.remap_spec(k);q===nothing || (b=P.remap_columns(b,q).blocks)
    b=P.freeair_blocks(P.subdivide(b,k["PB_MESH_LEVEL"]));b,plan=P.apply_baffle(b,k);m=P.to_backend(BE,P.build_faces(b;backend=CPU(),baffle=plan));fs=P.FreeStream(;alpha=4.0);bc=P.freeair_bcset(m,fs;backend=BE);cfg=P.freeair_config(k;backend=BE)
    st=P.allocate_state(m;backend=BE);w=P.pbwork(m,bc,cfg);G=P.lifting_circulation(m,bc,cfg,fs;work=w);P.vortex_projection_start!(st,m,bc,cfg,fs,G;work=w);vortex(G)=P.PointVortex(;relax=k["PB_VORTEX_RELAX"],every=k["PB_VORTEX_EVERY"],G)
    tol=(steady_tol=k["PB_STEADY_TOL"],turb_steady_tol=k["PB_TURB_STEADY_TOL"]);say("$(m.nc) cells")
    if !isfile(ARGS[7])
        pv=vortex(G);q=P.steady_coarse_start!(st,m,b,bc,cfg,fs,pv;baffle=plan,work=w,wall_cap=600.0,tol...);say(P.coarse_start_line(q));r=P.freeair_steady!(st,m,bc,cfg,fs;wall_cap=500.0,vortex=pv,max_steps=parse(Int,ARGS[6]),work=w,tol...)
        x,g=P._steady_snapshot(st,pv.G);serialize(ARGS[7],(map(Array,x),g));say("state stored after $(r.nstep) steps, $(round(1000r.wall/r.steady.krylov;digits=2)) ms an iteration, steady residual $(r.hist[end].steady)")
    end
    x,g=deserialize(ARGS[7]);X=map(a->CuArray(a),x);w=nothing
    for v in split(ARGS[8],',')
        a=split(v,'/');c=P.with_config(cfg;cpl_restart=parse(Int,a[1]),cpl_au=parse(Float64,a[2]),cpl_sweeps=parse(Int,a[3]),cpl_vcycles=parse(Int,a[4]));GC.gc();CUDA.reclaim();w=P.pbwork(m,bc,c)
        go(n)=(P._steady_restore!(st,X);P.set_farfield!(bc,m,fs,g;backend=BE);P.freeair_steady!(st,m,bc,c,fs;opt=P.SteadyOptions(;ramp0=1.0,anderson_start=0.0),wall_cap=400.0,vortex=vortex(g),max_steps=n,work=w,tol...))
        go(1);r=go(parse(Int,ARGS[9]))
        @printf("restart %s, au %s, sweeps %s, cycles %s: %d iterations in %d steps (%s), %.2f s a step, %.1f ms an iteration, CL %.10f, residual %.3e, GPU %.1f GB\n",a...,r.steady.krylov,r.nstep,join((h.linear_its for h in r.hist)," "),r.wall/r.nstep,1000r.wall/r.steady.krylov,r.loads.CL,r.hist[end].steady,CUDA.used_memory()/1e9);flush(stdout);w=nothing
    end
end
const H=AirfoilLowSpeedNative.take_lock!(L_,"settings of the coupled linear solver");try;AirfoilGPULock.gate_wait(()->P.gpu_gate("linear solver settings"));Base.invokelatest(main);finally;AirfoilGPULock.release!(H);end
