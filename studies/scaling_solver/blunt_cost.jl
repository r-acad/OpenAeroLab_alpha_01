# Cost of an iteration on a blunt-edge mesh of the app with the old and the new line solver, from one start.
#   blunt_cost.jl <repo> <private root> <input.toml with C+H knobs> <foil> <mesh level> <steps> <line solvers> <steps on the coarsened mesh>
ENV["AIRFOIL_GPU_LOCK_DIR"]=normpath(joinpath(@__DIR__,"..","..","TEMP_DELETEABLE","GPU_LOCK.d"));ENV["LUDWIG_PRIVATE_ROOT"]=ARGS[2];filter!(p->p!="@v#.#",LOAD_PATH);const A=joinpath(ARGS[1],"apps","airfoil_web","src");include(joinpath(A,"gpu_lock.jl"));include(joinpath(A,"lowspeed_native_loader.jl"))
using TOML,Printf,KernelAbstractions
const L_=AirfoilLowSpeedNative.load_native(joinpath(ARGS[1],"solvers","pbcav_s1030");gpu=true);const P=L_.native;const C=TOML.parsefile(ARGS[3]);using CUDA
const E=merge(Dict{String,String}(k=>string(v) for (k,v) in C["knobs"]),Dict("PB_FOIL"=>ARGS[4],"PB_MESH_LEVEL"=>ARGS[5],"PB_DOMAIN"=>"freeair","PB_STOP"=>"run","PB_ALPHA"=>"4","PB_RE"=>"3e6"))
say(t)=(println(@sprintf("[%6.1f s] ",time()-T0),t);flush(stdout));const T0=time()
function main()
    BE=CUDABackend();AirfoilLowSpeedNative.attach_graphs!(L_,CUDA);knobs(s)=(q=P.read_knobs(merge(E,Dict("PB_LINE_SOLVER"=>s)));P.apply_speed_auto!(q...);q)
    names=split(ARGS[7],',');k,src=knobs(names[1]);P.pb_cpu_launch!(k["PB_CPU_LAUNCH"]);b=P.cblocks(P.generate_v1(P.mesh_call(k,src));label="m");q=P.remap_spec(k);q===nothing || (b=P.remap_columns(b,q).blocks)
    b=P.freeair_blocks(P.subdivide(b,k["PB_MESH_LEVEL"]));b,plan=P.apply_baffle(b,k);m=P.to_backend(BE,P.build_faces(b;backend=CPU(),baffle=plan));fs=P.FreeStream(;alpha=4.0);bc=P.freeair_bcset(m,fs;backend=BE);cfg=P.freeair_config(k;backend=BE)
    st=P.allocate_state(m;backend=BE);w=P.pbwork(m,bc,cfg);say("mesh and work arrays ready");G=P.lifting_circulation(m,bc,cfg,fs;work=w);P.vortex_projection_start!(st,m,bc,cfg,fs,G;work=w);pv=P.PointVortex(;relax=k["PB_VORTEX_RELAX"],every=k["PB_VORTEX_EVERY"],G)
    tol=(steady_tol=k["PB_STEADY_TOL"],turb_steady_tol=k["PB_TURB_STEADY_TOL"]);t0=time();P.steady_coarse_start!(st,m,b,bc,cfg,fs,pv;baffle=plan,work=w,wall_cap=600.0,max_steps=parse(Int,ARGS[8]),tol...);say("$(m.nc) cells; start from the coarsened mesh done")
    for s in names
        k2,_=knobs(s);c=P.freeair_config(k2;backend=BE);s==names[1] || (w=nothing;GC.gc();CUDA.reclaim();w=P.pbwork(m,bc,c));P.freeair_steady!(st,m,bc,c,fs;wall_cap=420.0,vortex=pv,max_steps=2,work=w,tol...);say("two steps with $s")
        r=P.freeair_steady!(st,m,bc,c,fs;wall_cap=420.0,vortex=pv,max_steps=parse(Int,ARGS[6]),work=w,tol...)
        @printf("%s: %d steps, %d linear iterations, %.1f s, %.2f ms an iteration in all; GPU memory %.1f GB\n",c.line_solver,r.nstep,r.steady.krylov,r.wall,1000r.wall/r.steady.krylov,CUDA.used_memory()/1e9);flush(stdout)
    end
end
const H=AirfoilLowSpeedNative.take_lock!(L_,"cost of an iteration, blunt edge");try;AirfoilGPULock.gate_wait(()->P.gpu_gate("blunt cost"));Base.invokelatest(main);finally;AirfoilGPULock.release!(H);end
