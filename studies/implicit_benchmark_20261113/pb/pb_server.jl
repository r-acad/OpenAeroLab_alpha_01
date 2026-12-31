# Persistent development worker for the pressure-based (PBCav) steady-mode work (13 Nov 2026).
# Loads the public PBCav source read-only, then executes experiment scripts dropped into inbox/.
# Output of each script: outbox/<name>.log and outbox/<name>.done (first line OK or ERROR).
# Stop it by creating inbox/STOP. PBLAB_TAG selects a second worker with its own inbox/outbox.
# Launch (PBCav's own environment):
#   julia --startup-file=no --threads=16 --project=<repo>/solvers/pbcav_s1030/src/pbcav pb_server.jl
const PBLAB=@__DIR__
const WS=normpath(joinpath(PBLAB,"..","..","..",".."))
const REPO=joinpath(WS,"01_PUBLIC_PROJECT_REPOSITORY")
const PRIVATE=joinpath(WS,"02_PRIVATE_PROJECT_DEVELOPMENT")
const SOLVER=joinpath(REPO,"solvers","pbcav_s1030")
include(joinpath(SOLVER,"tools","halt_guard.jl"))
filter!(p->p!="@v#.#",LOAD_PATH)
using Dates,Printf,Serialization,LinearAlgebra,Statistics,TOML
const TAG=get(ENV,"PBLAB_TAG","")
const INBOX=joinpath(PBLAB,"inbox"*TAG);const OUTBOX=joinpath(PBLAB,"outbox"*TAG);const DONE=joinpath(PBLAB,"done")
foreach(mkpath,(INBOX,OUTBOX,DONE,joinpath(PBLAB,"results")))
write(joinpath(PBLAB,"server"*TAG*".pid"),string(getpid()))
const T_LOAD=time()
include(joinpath(SOLVER,"src","pbcav","PBCav.jl"));using .PBCav
using KernelAbstractions
const KA=KernelAbstractions
const P=PBCav
const PROTO=joinpath(PBLAB,"proto")
"(Re)load the private prototype files into module PBCav."
pb_proto!()=foreach(f->Base.include(PBCav,joinpath(PROTO,f)),sort(filter(endswith(".jl"),readdir(PROTO))))
pb_proto!()
const FOIL=joinpath(PRIVATE,"validation","airfoil_mesh_solver_20261112","mesh","naca2412.dat")
const PBSTATE=Dict{Symbol,Any}()

"The knobs of the 12 Nov baseline (NACA 2412, finite trailing edge, C+H, Re 3e6, SST), CPU backend, as a Dict of strings."
function pb_knobs(;level=1,alpha=4.0,re=3e6,extra...)
    k=Dict{String,String}("PB_DOMAIN"=>"freeair","PB_STOP"=>"run","PB_FOIL"=>FOIL,"PB_ALPHA"=>string(alpha),"PB_RE"=>string(re),
        "PB_MESH"=>"192,128,3e-5,1.10,80,64","PB_MESH_LEVEL"=>string(level),"PB_MESH_LE_DS"=>"0","PB_MESH_REMAP"=>"common",
        "PB_MESH_REMAP_KEEP"=>"2,24","PB_MESH_REMAP_LAW"=>"128,1.10,5","PB_MESH_REMAP_STRIP"=>"graded","PB_MESH_REMAP_WAKE"=>"300,500",
        "PB_MESH_TE_BASE"=>"22","PB_MESH_TE_DS"=>"5.7845454545454545e-5","PB_MESH_TE_TOPOLOGY"=>"strip",
        "PB_TURBULENCE"=>"sst","PB_SST_MUT_RATIO"=>"10.0","PB_SST_TU_INF"=>"0.01","PB_TURB_MUT_BASE"=>"committed",
        "PB_TURB_OMEGA_BOUND"=>"0.2","PB_TURB_STEP_RELAX"=>"0.5","PB_START"=>"ramp","PB_START_RAMP"=>"2,0.05",
        "PB_CPL_AU"=>"0.95","PB_CPL_MAXIT"=>"300","PB_CPL_RESTART"=>"60","PB_CPL_VISC_NONORTH"=>"jacobian",
        "PB_DT"=>"0.25","PB_MAX_STEPS"=>"10000","PB_N_OUTER_MAX"=>"40","PB_STEADY_TOL"=>"1.0e-6","PB_TURB_STEADY_TOL"=>"1.0e-7",
        "PB_VORTEX"=>"point","PB_VORTEX_EVERY"=>"10","PB_VORTEX_RELAX"=>"0.5","PB_WALL_CAP"=>"240.0","PB_CPU_LAUNCH"=>"balanced")
    for (a,b) in extra;k[String(a)]=string(b);end
    k
end

"Build the mesh of a knob set on the CPU (the driver's construction, in its order). Returns (mesh, blocks, knobs, source)."
function pb_mesh(env::Dict{String,String};quiet=true)
    K,SRC=P.read_knobs(env)
    P.pb_cpu_launch!(K["PB_CPU_LAUNCH"])
    call=P.mesh_call(K,SRC);remap=P.remap_spec(K)
    gen=P.generate_v1(call)
    bg=P.cblocks(gen;label="pbcav")
    br=remap===nothing ? bg : P.remap_columns(bg,remap).blocks
    b0=P.subdivide(br,K["PB_MESH_LEVEL"])
    b1=K["PB_DOMAIN"]===:freeair ? P.freeair_blocks(b0) : b0
    blocks,plan=P.apply_baffle(b1,K)
    mesh=P.build_faces(blocks;backend=KA.CPU(),baffle=plan)
    quiet||println(P.face_census_line(mesh))
    (mesh=mesh,blocks=blocks,K=K,SRC=SRC)
end

println("PBLAB loaded in ",round(time()-T_LOAD;digits=1)," s, pid ",getpid(),", threads ",Threads.nthreads());flush(stdout)

function pb_run_script(path)
    name=splitext(basename(path))[1]
    log=joinpath(OUTBOX,name*".log")
    status="OK"
    open(log,"w") do io
        redirect_stdio(stdout=io,stderr=io) do
            t0=time()
            try
                Base.include(Main,path)
            catch err
                status="ERROR"
                showerror(stdout,err,catch_backtrace());println()
            finally
                println("PBLAB script seconds ",round(time()-t0;digits=2))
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
        pb_run_script(joinpath(INBOX,first(scripts)))
    end
end
println("PBLAB stopped ",now())
