# How should an angle of a sweep start? One mesh, one process, one hold of the GPU lock: cold (the app's start from the coarsened mesh), the
# previous angle's state, that state projected onto the new far field, and the line through the two previous angles' states.
#   julia --startup-file=no --threads=4 --project=<solver>/src/pbcav polar_probe.jl <input.toml> <foil.dat> <out.tsv> <step in degrees> <last angle> <starts, comma separated>
using TOML,Printf,KernelAbstractions
filter!(p->p!="@v#.#",LOAD_PATH);const T0=time()
const REPO=normpath(joinpath(@__DIR__,"..","..","..","01_PUBLIC_PROJECT_REPOSITORY"));const SV=joinpath(REPO,"solvers","pbcav_s1030")
include(joinpath(REPO,"apps","airfoil_web","src","lowspeed_native_loader.jl"));const P=AirfoilLowSpeedNative.load_native(SV).native
include(joinpath(REPO,"apps","airfoil_web","src","gpu_lock.jl"))
const CFG=TOML.parsefile(ARGS[1]);const FOIL=abspath(ARGS[2]);const OUTF=ARGS[3];const DA=parse(Float64,ARGS[4]);const LAST=parse(Float64,ARGS[5]);const STARTS=Symbol.(split(ARGS[6],','))
note(s)=(println(@sprintf("[%6.1f] ",time()-T0),s);flush(stdout))
const E=Dict{String,String}("PB_DOMAIN"=>"freeair","PB_STOP"=>"run","PB_FOIL"=>FOIL,"PB_MESH"=>CFG["mesh"],"PB_MESH_LE_DS"=>string(CFG["le_ds"]),"PB_MESH_TE_BASE"=>"0",
    "PB_TURBULENCE"=>"sst","PB_SST_TU_INF"=>string(CFG["tu"]),"PB_SST_MUT_RATIO"=>string(CFG["mut_ratio"]),"PB_DT"=>string(CFG["dt"]),"PB_STEADY_TOL"=>string(CFG["steady_tol"]),
    "PB_TURB_STEADY_TOL"=>string(CFG["turb_steady_tol"]),"PB_MAX_STEPS"=>"1000","PB_WALL_CAP"=>"200","PB_N_OUTER_MAX"=>string(CFG["n_outer_max"]),"PB_VORTEX"=>"point",
    "PB_VORTEX_EVERY"=>string(CFG["vortex_every"]),"PB_VORTEX_RELAX"=>string(CFG["vortex_relax"]),"PB_START"=>"kutta","PB_RE"=>string(CFG["reynolds"]))
for (a,b) in CFG["knobs"];E[a]=b;end
function setup(alpha)                                                                    # everything that depends on the angle but the mesh
    k,src=P.read_knobs(merge(E,Dict("PB_ALPHA"=>string(alpha))));P.apply_speed_auto!(k,src);k
end
function one(k,B,M,BE,alpha,start,S)
    fs=P.FreeStream(;alpha);bc=P.freeair_bcset(M,fs;backend=BE);cfg=P.freeair_config(k;backend=BE);st=P.allocate_state(M;backend=BE);w=P.pbwork(M,bc,cfg);t=time();cs=0
    if start===:cold
        G=P.kutta_circulation(M,bc,cfg,fs;work=w)[1];P.vortex_projection_start!(st,M,bc,cfg,fs,G;work=w);pv=P.PointVortex(;relax=k["PB_VORTEX_RELAX"],every=k["PB_VORTEX_EVERY"],G)
        q=P.steady_coarse_start!(st,M,B,bc,cfg,fs,pv;work=w,wall_cap=60.0,steady_tol=k["PB_STEADY_TOL"],turb_steady_tol=k["PB_TURB_STEADY_TOL"]);cs=q.steps
    else
        c=start in (:line,:linek) ? (2.0,-1.0) : start===:quad ? (3.0,-3.0,1.0) : (1.0,);A=[S[alpha-n*DA] for n in eachindex(c)]      # equal steps
        for f in P.STATE_FIELDS
            lg=f in (:rk,:rw,:mut) && all(a->all(>(0),a[f]),A)
            x=start===:linek && f in (:rk,:rw,:mut) ? A[1][f] : lg ? exp.(sum(c[n] .* log.(A[n][f]) for n in eachindex(c))) : sum(c[n] .* A[n][f] for n in eachindex(c));copyto!(getfield(st,f),x)
        end
        G=sum(c[n]*A[n][:G] for n in eachindex(c));P.set_farfield!(bc,M,fs,G;backend=BE);st.t=0.0;st.nstep=0;st.dt=2.5e-4
        start===:proj && P.project_start!(st,M,bc,cfg;work=w,bernoulli=false)
        pv=P.PointVortex(;relax=k["PB_VORTEX_RELAX"],every=k["PB_VORTEX_EVERY"],G)
    end
    r=P.freeair_steady!(st,M,bc,cfg,fs;wall_cap=150.0,vortex=pv,max_steps=1000,steady_tol=k["PB_STEADY_TOL"],turb_steady_tol=k["PB_TURB_STEADY_TOL"],work=w);wall=time()-t
    s=Dict{Symbol,Any}(f=>Array(getfield(st,f)) for f in P.STATE_FIELDS);s[:G]=pv.G
    mark(g,x)=something(findfirst(h->g(h)<x,r.hist),0)
    note("      steps to a flow residual of 1, 1e-1 .. 1e-6: "*join((mark(h->h.steady,10.0^-i) for i in 0:6),' ')*"; k and omega 1e-2 .. 1e-7: "*join((mark(h->max(h.steady_k,h.steady_w),10.0^-i) for i in 2:7),' ')*"; accelerated $(r.steady.accelerated), limiter $(r.steady.limiter_steps), first k, omega $(round(r.hist[1].steady_k;sigdigits=2)) $(round(r.hist[1].steady_w;sigdigits=2))")
    note(@sprintf("alpha %5.1f %-5s %s coarse %3d steps %3d krylov %5d wall %5.1f s CL %.8f CD %.8f first residual %.2e restarts %d",alpha,start,r.outcome,cs,r.nstep,r.steady.krylov,wall,r.loads.CL,r.loads.CD,r.hist[1].steady,r.steady.restarts))
    open(io->println(io,join((alpha,DA,start,r.outcome,cs,r.nstep,r.steady.krylov,round(wall;digits=2),r.loads.CL,r.loads.CD,r.steady.restarts),'\t')),OUTF,"a");s
end
function main(BE)
    k=setup(0.0);src=P.read_knobs(merge(E,Dict("PB_ALPHA"=>"0.0")))[2];call=P.mesh_call(k,src);B=P.cblocks(P.generate_v1(call);label="pbcav");q=P.remap_spec(k);q===nothing || (B=P.remap_columns(B,q).blocks)
    B=P.freeair_blocks(P.subdivide(B,k["PB_MESH_LEVEL"]));M=P.to_backend(BE,P.build_faces(B;backend=CPU()));note("cells $(M.nc)")
    S=Dict{Float64,Any}();note("warm-up");one(k,B,M,BE,0.0,:cold,S)
    for a in 0:DA:LAST
        ka=setup(a);S[a]=one(ka,B,M,BE,a,:cold,S)
        for s in STARTS;a<DA*(s===:quad ? 3 : s in (:line,:linek) ? 2 : 1) || one(ka,B,M,BE,a,s,S);end
        GC.gc(true);note(@sprintf("GPU memory free %.2f GB",CUDA.free_memory()/1e9))
    end
end
const HELD=AirfoilGPULock.acquire!("polar sweep probe")
try
    AirfoilGPULock.gate_wait(()->P.gpu_gate("polar sweep probe"));@eval using CUDA
    Base.invokelatest(P.pb_graph_backend!,f->Base.invokelatest(CUDA.capture,f),CUDA.instantiate,CUDA.launch);Base.invokelatest(()->main(CUDA.CUDABackend()))
finally
    AirfoilGPULock.release!(HELD);note("released")
end
