# The GPU variant of the solver package in Airfoil Lab: loader, workers, sweep process.   edit_app.jl <repo>
include(joinpath(@__DIR__,"..","steady_solver","crlf_rep.jl"));const R=ARGS[1];const W=joinpath(R,"apps","airfoil_web","src")
rep(joinpath(W,"lowspeed_native_loader.jl"),
"\"Load the checked named host package, or a legacy snapshot without that package.\"\nfunction load_native(snapshot::AbstractString)\n"=>"""
\"\"\"
The environment that selects the solver package's GPU variant and GPUCompiler's disk cache (gpu_code/Project.toml). It is
added only to processes that will use the GPU: every other one keeps the plain package, which never loads CUDA.
\"\"\"
const GPU_CODE_ENV=normpath(joinpath(@__DIR__,"..","gpu_code"))

\"\"\"
The solver package with its GPU code compiled. Julia compiles this variant once for each version of the solver, on this
machine; that runs two tiny cases on the GPU, hence under the shared lock (gpu_lock.jl, loaded by the caller). If it cannot
be prepared, the run goes on with the plain package and compiles its GPU code as it goes, which costs about a minute.
\"\"\"
function _load_gpu_variant(id::Base.PkgId)
    push!(LOAD_PATH,GPU_CODE_ENV)
    lock=Base.isprecompiled(id) ? nothing : Main.AirfoilGPULock.acquire!("the solver's GPU code; compiled once for this version")
    try
        lock===nothing || (println("PB GPU CODE: compiling the solver for the GPU, once for this version of it; about two minutes"); flush(stdout))
        return Base.require(id)
    catch err
        err isa InterruptException && rethrow()
        filter!(!=(GPU_CODE_ENV),LOAD_PATH)
        println("PB GPU CODE: not prepared (",first(split(sprint(showerror,err),'\\n')),"); this run compiles it as it goes"); flush(stdout)
        return Base.require(id)
    finally
        lock===nothing || Main.AirfoilGPULock.release!(lock)
    end
end

"The solver's hook for recorded GPU launches: the compiled one of the GPU variant, or one made from the loaded CUDA."
function attach_graphs!(load,CUDA)
    hook=get(load,:attach_graphs,nothing)
    hook===nothing ? load.native.pb_graph_backend!(f->CUDA.capture(f),CUDA.instantiate,CUDA.launch) : hook()
end

"Load the checked named host package (`gpu`: its GPU variant), or a legacy snapshot without that package."
function load_native(snapshot::AbstractString; gpu::Bool=false)
""",
"        package=Base.require(Base.PkgId(Base.UUID(PACKAGE_UUID),PACKAGE_NAME))\n"=>"""
        id=Base.PkgId(Base.UUID(PACKAGE_UUID),PACKAGE_NAME)
        # a snapshot from before the GPU variant has no such workload
        gpu=gpu && isfile(joinpath(native_dir,"src","gpu_precompile_workload.jl"))
        package=gpu ? _load_gpu_variant(id) : Base.require(id)
""",
"            (native=package.PBCav,mode=\"named_package\",provenance=provenance,cache_depot=depot)\n"=>"""
            attach=isdefined(package,:attach_graphs!) ? package.attach_graphs! : nothing
            (native=package.PBCav,mode="named_package",provenance=provenance,cache_depot=depot,attach_graphs=attach)
""")
for (f,what) in (("lowspeed_worker.jl","a"),("lowspeed_ch_worker.jl","b"))
    p=joinpath(W,"workers",f)
    rep(p,"HOST === nothing && include(joinpath(@__DIR__, \"..\", \"lowspeed_native_loader.jl\"))\n"=>
"""# A GPU run loads the solver with its GPU code compiled; Create mesh and CPU runs load the plain package.
const GPU_RUN = get(get(CFG, "knobs", Dict()), "PB_BACKEND", "cpu") == "cuda" && get(CFG, "mesh_only", false) !== true
HOST === nothing && include(joinpath(@__DIR__, "..", "gpu_lock.jl"))
HOST === nothing && include(joinpath(@__DIR__, "..", "lowspeed_native_loader.jl"))
""",
    "AirfoilLowSpeedNative.load_native(SNAP) : HOST.native_load"=>"AirfoilLowSpeedNative.load_native(SNAP; gpu=GPU_RUN) : HOST.native_load",
    "HOST === nothing && include(joinpath(@__DIR__, \"..\", \"gpu_lock.jl\"))\nconst AirfoilGPULock"=>"const AirfoilGPULock",
    "GPU_REQUESTED && HOST === nothing && PBCav.pb_graph_backend!(f -> CUDA.capture(f), CUDA.instantiate, CUDA.launch)"=>
    "GPU_REQUESTED && HOST === nothing && AirfoilLowSpeedNative.attach_graphs!(NATIVE_LOAD, CUDA)")
end
rep(joinpath(W,"workers","lowspeed_host.jl"),
"lowspeed_host.jl <snapshot>\n"=>"lowspeed_host.jl <snapshot> [gpu]\n",
"# once. It reads requests"=>"# once; with `gpu` it loads the solver with its GPU code compiled (lowspeed_native_loader.jl). It reads requests",
"const NATIVE = AirfoilLowSpeedNative.load_native(HOST_SNAPSHOT)"=>"const NATIVE = AirfoilLowSpeedNative.load_native(HOST_SNAPSHOT; gpu=\"gpu\" in ARGS[2:end])",
"        CUDA.functional() && NATIVE.native.pb_graph_backend!(f -> CUDA.capture(f), CUDA.instantiate, CUDA.launch)\n"=>"        CUDA.functional() && AirfoilLowSpeedNative.attach_graphs!(NATIVE, CUDA)\n")
rep(joinpath(W,"lowspeed","lowspeed_backend.jl"),
"function sweep_process!(s::LowspeedSweep, snap::AbstractString)\n"=>"function sweep_process!(s::LowspeedSweep, snap::AbstractString, gpu::Bool=false)\n",
"        gpu = s.gpu; close_sweep!(s)\n        gpu && (t = time()"=>"        used_gpu = s.gpu; close_sweep!(s)\n        used_gpu && (t = time()",
"[cmd.exec[1:end-2]; lowspeed_host_path(); String(snap)]"=>"[cmd.exec[1:end-2]; lowspeed_host_path(); String(snap); gpu ? [\"gpu\"] : String[]]",
"sweep=sweep === nothing ? nothing : (sweep, snap))"=>"sweep=sweep === nothing ? nothing : (sweep, snap, get(ls, \"gpu\", false)))")
rep(joinpath(W,"lowspeed","lowspeed_ch_backend.jl"),"sweep=sweep === nothing ? nothing : (sweep, snap))"=>"sweep=sweep === nothing ? nothing : (sweep, snap, get(ls, \"gpu\", false)))")
rep(joinpath(W,"backends","cfd_backend.jl"),"# sweep = (LowspeedSweep, snapshot):"=>"# sweep = (LowspeedSweep, snapshot, on the GPU):")
