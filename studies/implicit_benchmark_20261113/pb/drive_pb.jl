# Standalone cold job of the pressure-based steady prototype (private; the public PBCav source is loaded read-only).
#   julia --startup-file=no --threads=6 --project=<repo>/solvers/pbcav_s1030/src/pbcav drive_pb.jl
# Environment: JOB_START_EPOCH (launch time, s), JOB_TAG, JOB_BACKEND (cuda | cpu), JOB_ALPHA, JOB_RE, and the march
# settings JOB_EC, JOB_EV, JOB_FORCING, JOB_TOL0, JOB_TOL1. Sequence: level 0 (the generated mesh) from the impulsive
# projection start, then its subdivision (level 1) from the interpolated level-0 state. On cuda the shared GPU lock is taken
# before CUDA is loaded and released when the march ends.
const T0=parse(Float64,get(ENV,"JOB_START_EPOCH",string(time())))
const PBLAB=@__DIR__
const WS=normpath(joinpath(PBLAB,"..","..","..",".."))
const REPO=joinpath(WS,"01_PUBLIC_PROJECT_REPOSITORY")
const PRIVATE=joinpath(WS,"02_PRIVATE_PROJECT_DEVELOPMENT")
const SOLVER=joinpath(REPO,"solvers","pbcav_s1030")
include(joinpath(SOLVER,"tools","halt_guard.jl"))
filter!(p->p!="@v#.#",LOAD_PATH)
using Dates,Printf,Serialization,LinearAlgebra,Statistics,TOML
const PHASES=Pair{String,Float64}[]
stamp(s)=(push!(PHASES,s=>time()-T0);@printf("[%7.1f s] %s\n",time()-T0,s);flush(stdout))
stamp("julia started")
include(joinpath(SOLVER,"src","pbcav","PBCav.jl"));using .PBCav
using KernelAbstractions
const KA=KernelAbstractions;const P=PBCav
foreach(f->Base.include(PBCav,joinpath(PBLAB,"proto",f)),sort(filter(endswith(".jl"),readdir(joinpath(PBLAB,"proto")))))
include(joinpath(PBLAB,"common.jl"))
const TAG=get(ENV,"JOB_TAG","pb_job");const OUT=joinpath(PBLAB,"results",TAG);mkpath(OUT)
const GPU=get(ENV,"JOB_BACKEND","cuda")=="cuda"
envf(k,d)=parse(Float64,get(ENV,k,string(d)))
const ALPHA=envf("JOB_ALPHA",4.0);const RE=envf("JOB_RE",3e6)
const EC=envf("JOB_EC",5.0);const EV=envf("JOB_EV",1e3);const FORCING=envf("JOB_FORCING",0.3)
const TOL0=envf("JOB_TOL0",1e-3);const TOL1=envf("JOB_TOL1",1e-4)
const ACCEPT=envf("JOB_ACCEPT",30.0);const DTT=envf("JOB_DTT",2.5);const DTC=envf("JOB_DTC",2.5e-4);const POLISH=Int(envf("JOB_POLISH",2));const VEVERY=Int(envf("JOB_VEVERY",2));const LEVELS=get(ENV,"JOB_LEVELS","01");const START=get(ENV,"JOB_START","kutta")
const RRE=(q=Int(envf("JOB_RRE_Q",3));q>0 ? (q,Int(envf("JOB_RRE_EVERY",8))) : nothing)   # level 1 only
const KC=envf("JOB_KC",NaN)      # relaxation of convective cells in the preconditioner (NaN: the public factor)
const L0_FROM=get(ENV,"JOB_L0_FROM","")     # a results folder whose saved level-0 state replaces the level-0 march (development)
const EC1=envf("JOB_EC1",EC);const ARP1=envf("JOB_ARP1",envf("JOB_ARP",0.0));const NSTEPS1=Int(envf("JOB_NSTEPS1",400))
stamp("solver source loaded")

env=pb_knobs(;alpha=ALPHA,re=RE)
GPU&&(env["PB_BACKEND"]="cuda";env["PB_SPEED"]="auto";env["PB_CPU_LAUNCH"]="fixed")
# JOB_F32=1: the Float32 preconditioner on the GPU. The solver keeps this form behind its development acknowledgement
# (PB_SPEED_DEV=1, printed in the receipt): such a run is a development run, not a registered reading.
const F32=GPU&&get(ENV,"JOB_F32","0")=="1"
F32&&(env["PB_PREC_PRECISION"]="f32";env["PB_SPEED_DEV"]="1")
K,SRC=P.read_knobs(env)
P.apply_speed_auto!(K,SRC);P.pb_cpu_launch!(K["PB_CPU_LAUNCH"])
println(P.knob_receipt(K,SRC,env))
meshes=pb_meshes(K,SRC;levels=(0,1))
stamp("meshes built (cells $(meshes[1].nc), $(meshes[2].nc))")

lease=nothing
if GPU
    include(joinpath(REPO,"apps","airfoil_web","src","gpu_lock.jl"))
    global lease=AirfoilGPULock.acquire!("pressure-based steady prototype job $(TAG)")
    AirfoilGPULock.gate_wait(()->P.gpu_gate("pressure-based steady prototype job"))
    @eval using CUDA
    Base.invokelatest(()->CUDA.functional())||error("no functional GPU")
    Base.invokelatest(()->P.pb_graph_backend!(f->CUDA.capture(f),CUDA.instantiate,CUDA.launch))
    stamp("GPU lock held, CUDA loaded")
end
const BACKEND=GPU ? Base.invokelatest(()->CUDA.CUDABackend()) : KA.CPU()
const KW=(theta_tol=1e-7,extrapolate=false,n_outer_max=5,predict_reject=false,cpl_eta=1e-10,cpl_abs=0.3,cpl_maxit=400)
const PSEUDO=(Ec=EC,Ev=EV,dtmax=1e3,arp=envf("JOB_ARP",0.0),arcap=envf("JOB_ARCAP",1.0))
results=Dict{String,Any}()

function run_job!(results)
    m0=P.to_backend(BACKEND,meshes[1])
    c0=P.lab_case(m0,K;backend=BACKEND,start=:projection,KW...)
    if START=="kutta"
        ks=P.lab_kutta_start!(c0);stamp(@sprintf("level 0 lifting potential start: G %.5f, potential CL %.4f",ks.G,ks.CL))
    end
    stamp("level 0 case ready")
    if isempty(L0_FROM)
        o0=P.lab_march!(c0;forcing=FORCING,nsteps=400,dt0=DTC,dtmax=DTC,dt_turb=DTT,label="L0",every=10,pseudo=PSEUDO,vortex_every=VEVERY,accept=ACCEPT,kappa_conv=KC,load_tol=TOL0,window=15)
        stamp("level 0 march done: $(o0)")
        P.lab_write_hist(joinpath(OUT,"history_L0.csv"),c0)
        open(io->serialize(io,P.lab_snapshot(c0)),joinpath(OUT,"l0_state.jls"),"w")
    else
        P.lab_apply_combo!(c0,[open(deserialize,joinpath(PBLAB,"results",L0_FROM,"l0_state.jls"))],[1.0])||error("saved level-0 state refused")
        cp(joinpath(PBLAB,"results",L0_FROM,"history_L0.csv"),joinpath(OUT,"history_L0.csv");force=true)
        o0=(reason=:loaded,steps=0,rejected=0,seconds=0.0);P.lab_march!(c0;forcing=FORCING,nsteps=1,dt0=DTC,dtmax=DTC,dt_turb=DTT,label="L0 loaded",pseudo=PSEUDO,vortex_every=0,accept=ACCEPT,kappa_conv=KC,fac0=1.0)
        stamp("level 0 state loaded from $(L0_FROM) (development shortcut; the job time is not a cold time)")
    end
    if LEVELS=="0"
        h=c0.hist[end];merge!(results,Dict{String,Any}("CL_L0"=>h.CL,"CD_L0"=>h.CD,"steps_L0"=>o0.steps,"rejected_L0"=>o0.rejected,"seconds_L0"=>o0.seconds,"stop_L0"=>string(o0.reason),"krylov_L0"=>sum(r.lin for r in c0.hist)))
        return
    end
    m1=P.to_backend(BACKEND,meshes[2])
    c1=P.lab_case(m1,K;backend=BACKEND,start=:projection,KW...)
    P.lab_prolong!(c1,c0)
    stamp("level 1 case ready (interpolated start)")
    o1=P.lab_march!(c1;forcing=FORCING,nsteps=NSTEPS1,dt0=DTC,dtmax=DTC,dt_turb=DTT,label="L1",every=5,rre=RRE,pseudo=merge(PSEUDO,(Ec=EC1,arp=ARP1)),vortex_every=VEVERY,accept=ACCEPT,kappa_conv=KC,load_tol=TOL1,window=20,fac0=0.2)
    stamp("level 1 march done: $(o1)")
    if POLISH>0     # closing steps with the continuity step of the public march (0.25): the flux field closed to theta_tol at that step
        op=P.lab_march!(c1;forcing=FORCING,nsteps=POLISH,dt0=0.25,dtmax=0.25,dt_turb=DTT,label="L1 close",every=1,pseudo=merge(PSEUDO,(Ec=EC1,arp=ARP1)),vortex_every=0,accept=ACCEPT,kappa_conv=KC,fac0=1.0)
        stamp("level 1 closing steps done: $(op)")
    end
    P.lab_write_hist(joinpath(OUT,"history_L1.csv"),c1)
    for q in P.lab_residual_peaks(c1);@printf("RESIDUAL PEAK %.3e at x %.5f y %.5f (block %d, i %d, j %d)
",q.value,q.x,q.y,q.block,q.i,q.j);end
    sd=P.surface_distribution(c1.lw,c1.m,c1.fs)
    P.write_surface_csv(joinpath(OUT,"surface.csv"),sd)
    f=joinpath(OUT,"flow_fields.vtu");isfile(f)&&rm(f)
    P.write_freeair_vtu(f,c1.m,c1.st,c1.cfg,c1.fs)
    stamp("fields exported")
    h=c1.hist[end]
    merge!(results,Dict{String,Any}("CL"=>h.CL,"CD"=>h.CD,"CDp"=>h.CDp,"CDf"=>h.CDf,"CM"=>h.CM,"Gamma"=>h.G,"Gamma_defect"=>h.defect,
        "steady_momentum"=>h.steady,"steady_k"=>h.sk,"steady_w"=>h.sw,"steps_L0"=>o0.steps,"steps_L1"=>o1.steps,
        "rejected_L0"=>o0.rejected,"rejected_L1"=>o1.rejected,"seconds_L0"=>o0.seconds,"seconds_L1"=>o1.seconds,
        "stop_L0"=>string(o0.reason),"stop_L1"=>string(o1.reason),"krylov_L0"=>sum(r.lin for r in c0.hist),"krylov_L1"=>sum(r.lin for r in c1.hist),
        "CL_L0"=>c0.hist[end].CL,"CD_L0"=>c0.hist[end].CD))
end
try
    Base.invokelatest(run_job!,results)
finally
    lease===nothing||(AirfoilGPULock.release!(lease);stamp("GPU lock released"))
end
results["job_total_seconds"]=time()-T0
results["backend"]=GPU ? "cuda" : "cpu";results["threads"]=Threads.nthreads()
results["conditions"]=Dict{String,Any}("foil"=>"NACA 2412 (finite trailing edge, C+H mesh)","alpha_deg"=>ALPHA,"reynolds"=>RE,"turbulence"=>"SST, fully turbulent","cells_L0"=>meshes[1].nc,"cells_L1"=>meshes[2].nc)
results["settings"]=Dict{String,Any}("Ec"=>EC,"Ev"=>EV,"forcing"=>FORCING,"load_tol_L0"=>TOL0,"load_tol_L1"=>TOL1,"accept"=>ACCEPT,"dt_turbulence"=>DTT,"dt_continuity"=>DTC,"closing_steps"=>POLISH,"vortex_every"=>VEVERY,"start"=>START,"rre_level1"=>string(RRE),"Ec_level1"=>EC1,"level0_from"=>L0_FROM,"kappa_conv"=>string(KC),"float32_preconditioner"=>F32,"thin_cell_power"=>PSEUDO.arp,"thin_cell_cap"=>PSEUDO.arcap,"theta_tol"=>KW.theta_tol)
results["phases"]=Dict{String,Any}(k=>v for (k,v) in PHASES)
open(io->TOML.print(io,results),joinpath(OUT,"summary.toml"),"w")
@printf("JOB DONE in %.1f s: CL %.6f CD %.6f\n",time()-T0,get(results,"CL",NaN),get(results,"CD",NaN))
