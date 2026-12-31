# Persistent development worker for the implicit airfoil solver work (13 Nov 2026).
# Loads the public solver once, then executes experiment scripts dropped into inbox/.
# Each script runs with `include` in Main; its output goes to outbox/<name>.log and a
# <name>.done marker (first line OK or ERROR) is written when it finishes.
# Stop it by creating inbox/STOP. The GPU lease is taken per script, not while idle.
using Dates,Printf,Serialization,LinearAlgebra,Statistics,TOML
using KernelAbstractions,StaticArrays
const LBM_F=Float32
const LAB=@__DIR__
const WS=normpath(joinpath(LAB,"..","..",".."))
const REPO=joinpath(WS,"01_PUBLIC_PROJECT_REPOSITORY")
const PRIVATE=joinpath(WS,"02_PRIVATE_PROJECT_DEVELOPMENT")
const OLD=joinpath(PRIVATE,"validation","airfoil_mesh_solver_20261112","compressible")
# LAB_TAG selects a second, CPU-only worker with its own inbox/outbox (no GPU lease is taken).
const TAG=get(ENV,"LAB_TAG","")
const CPU_ONLY=!isempty(TAG)
const INBOX=joinpath(LAB,"inbox"*TAG);const OUTBOX=joinpath(LAB,"outbox"*TAG);const DONE=joinpath(LAB,"done")
foreach(mkpath,(INBOX,OUTBOX,DONE))
write(joinpath(LAB,"server"*TAG*".pid"),string(getpid()))
const T_LOAD=time()
include(joinpath(REPO,"apps","airfoil_web","src","gpu_lock.jl"))
include(joinpath(REPO,"src","collision","lattice.jl"))
include(joinpath(REPO,"src","cmesh","cmesh_gen.jl"))
include(joinpath(REPO,"src","cmesh","cmesh_metrics.jl"))
include(joinpath(REPO,"apps","airfoil_web","src","mesh","transonic_mesh.jl"))
include(joinpath(REPO,"src","compressible","cmesh_solver_ka.jl"))
using CUDA,SparseArrays
const M=CMeshSolverKA
"Venkatakrishnan smoothing coefficient of the airfoil MUSCL reconstruction (1000 = effectively unlimited)."
function lab_set_kappa!(s,kappa)
    w=M._AIRFOIL_MUSCL[s]
    M._AIRFOIL_MUSCL[s]=M.AirfoilMUSCLWorkspace(w.geometry,w.states,w.theta,w.status,w.limiter,Float32(kappa),w.previous_recon)
    nothing
end
const KA=KernelAbstractions
CUDA.allowscalar(false)
const LABSTATE=Dict{Symbol,Any}()
const FOILPATH=joinpath(OLD,"n2412_aplus_20261112_220739","naca2412_finite_te_401.dat")
const SAVED_MESH=joinpath(OLD,"accuracy_web_cold_20261113_051244","fresh_mesh.jls")
const SAVED_STATE=joinpath(OLD,"accuracy_web_cold_20261113_051244","final_state.jls")

"Fresh production mesh of the reference case (same call as the 515-step baseline)."
function lab_mesh(;re=3e6,alpha=4.,n_foil=384,n_wake=64,n_normal=112)
    dn1=.7/(re*sqrt((.026*re^(-1/7))/2))
    af=CMeshGen.read_airfoil_dat(FOILPATH)
    built=_build_transonic_mesh(af;n_foil,n_wake,n_normal,dn1,alpha_deg=alpha,trip_upper=0.,trip_lower=0.,
        n_base=2,farfield_angle_deg=alpha,mesh_refinement=:aplus_uniform_quality,normal_collar=false,shock_layer=false)
    m=built.mesh
    (X=m.X,Y=m.Y,NIW=m.NIW,NIF=m.NIF,NI=m.NI,NJ=m.NJ)
end

"Build a cold solver for the reference case. nodes: (X,Y,NIW,NIF,...)."
function lab_solver(nodes;backend=CUDA.CUDABackend(),T=Float64,mach=.3,alpha=4.,re=3e6,limiter=:venkat)
    met=CMeshMetrics.build_metrics(nodes.X,nodes.Y,nodes.NIW,nodes.NIF;trip_upper=0.,trip_lower=0.,scalar_type=T)
    cx,cy,cz,qw,_,_=build_d3q39_static(T)
    s=M.build_sol_ka(backend,met;drot=T(2),cxv=cx,cyv=cy,czv=cz,wv=qw,scalar_type=T)
    s.wall_flux=true;s.fullvisc=Int32(1)
    M.set_airfoil_muscl_ka!(s,nodes.X,nodes.Y;limiter)
    M.set_freestream_ka!(s,mach,alpha);s.nu_lam=hypot(s.uxi,s.uyi)/re
    M.set_sst_ka!(s);M.applyBC_ka!(s,Int32(2));M.prepare_dt_ka!(s,.45f0)
    M.sst_step_ka!(s;corrected_wall_metric=true)
    s
end

"Overwrite the evolved fields with a saved state (arrays include ghost cells)."
function lab_load_state!(s,path=SAVED_STATE)
    data=deserialize(path)
    for (name,a) in data.fields
        dst=getproperty(s,Symbol(name))
        copyto!(dst,KA.get_backend(dst) isa KA.CPU ? eltype(dst).(a) : CuArray(eltype(dst).(a)))
    end
    M.applyBC_ka!(s,Int32(2));M.prepare_dt_ka!(s,.45f0)
    s
end

lab_sync(s)=KA.synchronize(s.backend)
function lab_time(f,s;n=5)
    f();lab_sync(s)
    t=Float64[]
    for _ in 1:n
        t0=time_ns();f();lab_sync(s);push!(t,(time_ns()-t0)/1e9)
    end
    median(t)
end

println("LAB loaded in ",round(time()-T_LOAD;digits=1)," s, pid ",getpid());flush(stdout)

function lab_run_script(path)
    name=splitext(basename(path))[1]
    log=joinpath(OUTBOX,name*".log")
    status="OK"
    open(log,"w") do io
        redirect_stdio(stdout=io,stderr=io) do
            lease=nothing
            t0=time()
            try
                CPU_ONLY||(lease=AirfoilGPULock.acquire!("implicit benchmark lab: "*name;poll=10))
                Base.include(Main,path)
            catch err
                status="ERROR"
                showerror(stdout,err,catch_backtrace());println()
            finally
                lease===nothing||AirfoilGPULock.release!(lease)
                println("LAB script seconds ",round(time()-t0;digits=2))
                flush(stdout)
            end
        end
    end
    mv(path,joinpath(DONE,basename(path));force=true)
    write(joinpath(OUTBOX,name*".done"),status*"\n")
    println(now()," ",name," ",status);flush(stdout)
end

while true
    isfile(joinpath(INBOX,"STOP"))&&(rm(joinpath(INBOX,"STOP"));break)
    scripts=sort(filter(f->endswith(f,".jl"),readdir(INBOX)))
    if isempty(scripts)
        sleep(.3)
    else
        lab_run_script(joinpath(INBOX,first(scripts)))
    end
end
println("LAB stopped ",now())
