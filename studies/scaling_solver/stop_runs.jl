# Whole steady runs from one start with different settings of the steady mode: steps, iterations, time, loads.
#   stop_runs.jl <repo> <private root> <input.toml> <foil> <mesh level> <alpha> <variants "name=value;name=value", comma separated> [wall cap, s]
ENV["AIRFOIL_GPU_LOCK_DIR"]=normpath(joinpath(@__DIR__,"..","..","TEMP_DELETEABLE","GPU_LOCK.d"));ENV["LUDWIG_PRIVATE_ROOT"]=ARGS[2];filter!(p->p!="@v#.#",LOAD_PATH);const A=joinpath(ARGS[1],"apps","airfoil_web","src")
include(joinpath(A,"gpu_lock.jl"));include(joinpath(A,"lowspeed_native_loader.jl"));const T0=time()
using TOML,Printf,KernelAbstractions
const L_=AirfoilLowSpeedNative.load_native(joinpath(ARGS[1],"solvers","pbcav_s1030");gpu=true);const P=L_.native;const C=TOML.parsefile(ARGS[3]);using CUDA
const AL=parse(Float64,ARGS[6]);const CAP=length(ARGS)>7 ? parse(Float64,ARGS[8]) : 300.0
const E=merge(Dict{String,String}(k=>string(v) for (k,v) in C["knobs"]),Dict("PB_FOIL"=>ARGS[4],"PB_MESH_LEVEL"=>ARGS[5],"PB_DOMAIN"=>"freeair","PB_STOP"=>"run","PB_ALPHA"=>ARGS[6],"PB_RE"=>"3e6","PB_LINE_SOLVER"=>"pcr_split"))
say(t)=(println(@sprintf("[%6.1f s] ",time()-T0),t);flush(stdout))
function setup()
    BE=CUDABackend();AirfoilLowSpeedNative.attach_graphs!(L_,CUDA);k,src=P.read_knobs(E);P.apply_speed_auto!(k,src);P.pb_cpu_launch!(k["PB_CPU_LAUNCH"]);b=P.cblocks(P.generate_v1(P.mesh_call(k,src));label="m");q=P.remap_spec(k)
    q===nothing || (b=P.remap_columns(b,q).blocks);b=P.freeair_blocks(P.subdivide(b,k["PB_MESH_LEVEL"]));plan=nothing
    get(E,"PB_BAFFLE","")=="" && !any(startswith("PB_BAFFLE"),keys(E)) || ((b,plan)=P.apply_baffle(b,k))
    m=P.to_backend(BE,P.build_faces(b;backend=CPU(),baffle=plan));fs=P.FreeStream(;alpha=AL);bc=P.freeair_bcset(m,fs;backend=BE);cfg=P.freeair_config(k;backend=BE)
    st=P.allocate_state(m;backend=BE);w=P.pbwork(m,bc,cfg);G=P.lifting_circulation(m,bc,cfg,fs;work=w);P.vortex_projection_start!(st,m,bc,cfg,fs,G;work=w)
    vortex(G)=P.PointVortex(;relax=k["PB_VORTEX_RELAX"],every=k["PB_VORTEX_EVERY"],G);tol=(steady_tol=k["PB_STEADY_TOL"],turb_steady_tol=k["PB_TURB_STEADY_TOL"]);say("$(m.nc) cells, alpha $AL")
    (;BE,k,b,plan,m,fs,bc,cfg,st,w,G,vortex,tol)
end
function main()
    c=setup();pv=c.vortex(c.G);q=P.steady_coarse_start!(c.st,c.m,c.b,c.bc,c.cfg,c.fs,pv;baffle=c.plan,work=c.w,wall_cap=600.0,c.tol...);say(P.coarse_start_line(q));x,g=P._steady_snapshot(c.st,pv.G)
    for v in split(ARGS[7],',')
        kv=[Symbol(split(s,'=')[1])=>parse(Float64,split(s,'=')[2]) for s in split(v,';') if occursin('=',s)];T=Dict(zip(fieldnames(P.SteadyOptions),fieldtypes(P.SteadyOptions)));au=[b for (a,b) in kv if a===:au];cfg=isempty(au) ? c.cfg : P.with_config(c.cfg;cpl_au=au[1]);o=P.SteadyOptions(;(a=>T[a](b) for (a,b) in kv if a!==:au)...)
        P._steady_restore!(c.st,x);P.set_farfield!(c.bc,c.m,c.fs,g;backend=c.BE);r=P.freeair_steady!(c.st,c.m,c.bc,cfg,c.fs;opt=o,wall_cap=CAP,vortex=c.vortex(g),work=c.w,c.tol...);it=[h.linear_its for h in r.hist];nr=sum(values(r.tally);init=0)
        @printf("%-34s %-11s %4d steps %6d iterations (%3.0f a step, last ten %3.0f) %6.1f s, %d refused, CL %.8f CD %.9f, residual %.1e\n",v,r.outcome,r.nstep,r.steady.krylov,sum(it)/length(it),sum(last(it,10))/min(10,length(it)),r.wall,nr,r.loads.CL,r.loads.CD,r.hist[end].steady);flush(stdout)
    end
end
const H=AirfoilLowSpeedNative.take_lock!(L_,"stopping rules of the linear solver");try;AirfoilGPULock.gate_wait(()->P.gpu_gate("stopping rules"));Base.invokelatest(main);finally;AirfoilGPULock.release!(H);end
