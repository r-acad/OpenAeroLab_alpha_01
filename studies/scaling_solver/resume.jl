# Goes on from the saved last state of an app job on a blunt-edge mesh to the steady state.   resume.jl <repo> <private root> <input.toml> <foil> <mesh level> <state_checkpoint.pbrestart> <G> <steps>
ENV["AIRFOIL_GPU_LOCK_DIR"]=normpath(joinpath(@__DIR__,"..","..","TEMP_DELETEABLE","GPU_LOCK.d"));ENV["LUDWIG_PRIVATE_ROOT"]=ARGS[2];filter!(p->p!="@v#.#",LOAD_PATH);const A=joinpath(ARGS[1],"apps","airfoil_web","src");include(joinpath(A,"gpu_lock.jl"));include(joinpath(A,"lowspeed_native_loader.jl"))
using TOML,Printf,KernelAbstractions
const L_=AirfoilLowSpeedNative.load_native(joinpath(ARGS[1],"solvers","pbcav_s1030");gpu=true);const P=L_.native;const C=TOML.parsefile(ARGS[3]);using CUDA
const E=merge(Dict{String,String}(k=>string(v) for (k,v) in C["knobs"]),Dict("PB_FOIL"=>ARGS[4],"PB_MESH_LEVEL"=>ARGS[5],"PB_DOMAIN"=>"freeair","PB_STOP"=>"run","PB_ALPHA"=>"4","PB_RE"=>"3e6"));say(t)=(println(@sprintf("[%6.1f s] ",time()-T0),t);flush(stdout));const T0=time()
function main()
    BE=CUDABackend();AirfoilLowSpeedNative.attach_graphs!(L_,CUDA);k,src=P.read_knobs(E);P.apply_speed_auto!(k,src);P.pb_cpu_launch!(k["PB_CPU_LAUNCH"]);b=P.cblocks(P.generate_v1(P.mesh_call(k,src));label="m");q=P.remap_spec(k);q===nothing || (b=P.remap_columns(b,q).blocks)
    b=P.freeair_blocks(P.subdivide(b,k["PB_MESH_LEVEL"]));b,plan=P.apply_baffle(b,k);m=P.to_backend(BE,P.build_faces(b;backend=CPU(),baffle=plan));fs=P.FreeStream(;alpha=4.0);bc=P.freeair_bcset(m,fs;backend=BE);cfg=P.freeair_config(k;backend=BE)
    st=P.allocate_state(m;backend=BE);w=P.pbwork(m,bc,cfg);_,a=P.PBRestartIO.read_pbrestart(ARGS[6]);a=Dict(a);for f in P.STATE_FIELDS;x=getfield(st,f);y=a[string(f)];size(x)==size(y) || error("$f: $(size(y)) for $(size(x))");copyto!(x,y);end
    G=parse(Float64,ARGS[7]);P.set_farfield!(bc,m,fs,G;backend=BE);pv=P.PointVortex(;relax=k["PB_VORTEX_RELAX"],every=k["PB_VORTEX_EVERY"],G);say("$(m.nc) cells, state read")
    show(s,r,led)=s%5==0 && say(@sprintf("step %d: CL %.6f CD %.7f, steady residual %.3e, %d iterations, turbulence sweeps %s, retries %d",s,r.CL,r.CD,r.steady,r.linear_its,string(last(w.turb.sweeps,2)),w.turb.retries))
    r=P.freeair_steady!(st,m,bc,cfg,fs;opt=P.SteadyOptions(;ramp0=1.0,ec0=20.0),wall_cap=1300.0,vortex=pv,max_steps=parse(Int,ARGS[8]),work=w,steady_tol=k["PB_STEADY_TOL"],turb_steady_tol=k["PB_TURB_STEADY_TOL"],on_step=show)
    say(@sprintf("%s after %d steps, %.0f s, %.1f ms an iteration: CL %.10f CD %.10f, rejections %s",r.outcome,r.nstep,r.wall,1000r.wall/r.steady.krylov,r.loads.CL,r.loads.CD,string(r.tally)))
end
const H=AirfoilLowSpeedNative.take_lock!(L_,"the Fine flap case to its steady state");try;AirfoilGPULock.gate_wait(()->P.gpu_gate("resume"));Base.invokelatest(main);finally;AirfoilGPULock.release!(H);end
