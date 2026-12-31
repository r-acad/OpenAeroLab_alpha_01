# Case set-up shared by bench.jl and probe.jl: arguments, the case's knobs, mesh levels, printing. See bench.jl for the arguments.
const T0=time()
using TOML,SHA,Printf,Serialization,Dates
const S=@__DIR__;const VAL=normpath(joinpath(S,".."));const PUB=normpath(joinpath(S,"..","..","..","01_PUBLIC_PROJECT_REPOSITORY"))
const SOLVER=get(ENV,"SOLVER",joinpath(S,"pbcav"))
filter!(p->p!="@v#.#",LOAD_PATH)
const TAG,CASE,MARCH=ARGS[1:3]
const OUT=joinpath(get(ENV,"OUTROOT",joinpath(S,"results")),TAG);ispath(OUT) && error("$OUT exists");mkpath(OUT)
const KV=Dict(String(a)=>String(b) for (a,b) in (split(x,'=';limit=2) for x in ARGS[4:end]))
take(k,d)=(v=pop!(KV,k,nothing);v===nothing ? d : d isa String ? v : parse(typeof(d),v))
const CH=startswith(CASE,"ch:")
const CONF=CH ? merge(TOML.parsefile(joinpath(S,"ch_cases",CASE[4:end],"case.toml")),Dict{String,Any}("alpha"=>4.0,"mesh"=>"")) :
    TOML.parsefile(joinpath(VAL,"high_lift_drag",CASE=="dense" ? "dense.toml" : "lab.toml"))
if CASE=="smoke"
    CONF["mesh"]="64,40,1e-3,1.30,40,16";CONF["le_ds"]=0.0;foreach(k->delete!(CONF["knobs"],k),("PB_MESH_REMAP","PB_MESH_REMAP_LAW"))
end
const BACK=take("backend","cpu");const CAP=take("cap",600.0);const STEPS=take("steps",typemax(Int));const LEVELS=take("levels",1);const CTOL=take("ctol",1e-3);const DROP=take("drop",0)
CONF["alpha"]=take("alpha",Float64(CONF["alpha"]));CONF["mesh"]=take("mesh",CONF["mesh"])
if !isdefined(@__MODULE__,:P)      # the warm worker defines P, the solver it has already compiled
    include(joinpath(SOLVER,"src","pbcav","PBCav.jl"));@eval const P=PBCav
end
using KernelAbstractions
const HOOK=take("hook","");HOOK=="" || Base.include(P,joinpath(S,HOOK))   # hook=<file>: code read into the solver (stays in a batch)
const ENVK=CH ? merge(Dict{String,String}(CONF["knobs"]),Dict("PB_DOMAIN"=>"freeair","PB_STOP"=>"run","PB_FOIL"=>joinpath(S,"ch_cases",CASE[4:end],CONF["foil"]),
    "PB_RE"=>string(CONF["reynolds"]),"PB_ALPHA"=>string(CONF["alpha"]))) : Dict("PB_DOMAIN"=>"freeair","PB_STOP"=>"run","PB_FOIL"=>CONF["foil"],"PB_MESH"=>CONF["mesh"],"PB_MESH_LE_DS"=>string(CONF["le_ds"]),
    "PB_MESH_TE_BASE"=>"0","PB_TURBULENCE"=>"sst","PB_SST_TU_INF"=>string(CONF["tu"]),"PB_SST_MUT_RATIO"=>string(CONF["mut_ratio"]),
    "PB_DT"=>string(CONF["dt"]),"PB_STEADY_TOL"=>string(CONF["steady_tol"]),"PB_TURB_STEADY_TOL"=>string(CONF["turb_steady_tol"]),
    "PB_N_OUTER_MAX"=>string(CONF["n_outer_max"]),"PB_VORTEX"=>"point","PB_VORTEX_EVERY"=>string(CONF["vortex_every"]),
    "PB_VORTEX_RELAX"=>string(CONF["vortex_relax"]),"PB_START"=>"kutta","PB_RE"=>string(CONF["reynolds"]),"PB_ALPHA"=>string(CONF["alpha"]))
merge!(ENVK,CONF["knobs"]);ENVK["PB_BACKEND"]=BACK
CH && BACK=="cuda" && (ENVK["PB_SPEED"]="auto")
CH && MARCH=="steady" && foreach(k->delete!(ENVK,k),("PB_START","PB_START_RAMP"))
BACK=="cpu" && (delete!(ENVK,"PB_SPEED");ENVK["PB_CPU_LAUNCH"]="balanced")
for k in collect(keys(KV));startswith(k,"PB_") && (ENVK[k]=pop!(KV,k));end
const G0V=take("g0",0.0);take_g0()=G0V;const FROM=take("from","")   # from=<state.jls>: start from a saved state
const OPTKW=Dict{Symbol,Any}()
for (k,v) in KV
    T=fieldtype(P.SteadyOptions,Symbol(k))
    OPTKW[Symbol(k)]=T<:Tuple ? Tuple(parse.(Int,split(v,':'))) : parse(T,v)
end
const K,SRC=P.read_knobs(ENVK)
BACK=="cuda" && P.apply_speed_auto!(K,SRC)
P.pb_cpu_launch!(K["PB_CPU_LAUNCH"])
const CALL=P.mesh_call(K,SRC);const RM=P.remap_spec(K)
const B0=P.cblocks(P.generate_v1(CALL);label="pbcav")
const BASE=P.freeair_blocks(P.subdivide(RM===nothing ? B0 : P.remap_columns(B0,RM).blocks,K["PB_MESH_LEVEL"]))
const BLB,PLAN=P.apply_baffle(BASE,K)
const BL=let b=BLB;for _ in 1:DROP;b=P.coarsen_blocks(b)[1];end;b;end       # drop=n: the case on its n-th coarsening
const LOCK=if BACK=="cuda" && isdefined(Main,:GPU_HELD)          # gpu_batch.jl holds the lock for all its cases
    @eval using CUDA;nothing
elseif BACK=="cuda"
    include(joinpath(PUB,"apps","airfoil_web","src","gpu_lock.jl"))
    l=AirfoilGPULock.acquire!("steady solver bench $TAG")
    AirfoilGPULock.gate_wait(()->P.gpu_gate("steady solver bench $TAG"));@eval using CUDA
    CUDA.functional() || error("no functional GPU");P.pb_graph_backend!(f->CUDA.capture(f),CUDA.instantiate,CUDA.launch);l
end
const BE=BACK=="cuda" ? CUDA.CUDABackend() : CPU()
const FS=P.FreeStream(;alpha=K["PB_ALPHA"])
struct Level;b;m;bc;cfg;st;w;ri;rj;end
"The levels, finest first: the mesh, then its coarsenings."
function build_levels(n)
    L=Level[];b=BL;ri=rj=1
    for q in 1:n
        m=P.to_backend(BE,P.build_faces(b;backend=CPU(),baffle=q==1 ? PLAN : nothing));bc=P.freeair_bcset(m,FS;backend=BE);cfg=P.freeair_config(K;backend=BE)
        push!(L,Level(b,m,bc,cfg,P.allocate_state(m;backend=BE),P.pbwork(m,bc,cfg),ri,rj));q==n && break
        b,ri,rj=P.coarsen_blocks(b)
    end
    L
end
note(s)=(@printf("[%7.1f] %s\n",time()-T0,s);flush(stdout))
const EVERY=Ref(25)
show_step(s,r,l)=r.step%EVERY[]==0 && note(@sprintf("step %d outer %d its %d CL %.6f CD %.7f mom %.3e k %.2e w %.2e dG %.1e",r.step,r.outer,r.linear_its,r.CL,r.CD,r.steady,r.steady_k,r.steady_w,r.Gamma_defect))
steady!(l,pv;opt,cap,io=nothing)=P.freeair_steady!(l.st,l.m,l.bc,l.cfg,FS;opt,wall_cap=cap,vortex=pv,max_steps=STEPS,steady_tol=K["PB_STEADY_TOL"],turb_steady_tol=K["PB_TURB_STEADY_TOL"],work=l.w,history=io,on_step=show_step,stop_requested=_->isfile(joinpath(OUT,"STOP")))      # a file STOP in the output folder ends the run
