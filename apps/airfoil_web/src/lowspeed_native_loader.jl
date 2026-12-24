module AirfoilLowSpeedNative

using SHA,TOML

const PACKAGE_NAME="PBCavNativeCache"
const PACKAGE_UUID="6f0a2905-8233-4ec0-9ceb-66eb6ae42f8a"

"Use a disposable private depot for newly compiled code, retaining installed dependency depots."
function _prepare_host_depot!()
    private=abspath(get(ENV,"LUDWIG_PRIVATE_ROOT",
        joinpath(@__DIR__,"..","..","..","..","02_PRIVATE_PROJECT_DEVELOPMENT")))
    depot=joinpath(private,"TEMP_DELETEABLE","airfoil_native_host_cache")
    mkpath(depot)
    filter!(p->normpath(abspath(p))!=depot,DEPOT_PATH)
    pushfirst!(DEPOT_PATH,depot)
    ENV["JULIA_DEPOT_PATH"]=join(DEPOT_PATH,Sys.iswindows() ? ';' : ':')
    depot
end

"""
The environment that selects the solver package's GPU variant and GPUCompiler's disk cache (gpu_code/Project.toml; the
override is for tests). It is added only to processes that will use the GPU: every other one keeps the plain package, which
never loads CUDA.
"""
const GPU_CODE_ENV=normpath(get(ENV,"AIRFOIL_GPU_CODE_ENV",joinpath(@__DIR__,"..","gpu_code")))
"Seconds before a preparation that failed is tried again for the same version of the solver."
const GPU_CODE_RETRY=3600.0

"Windows makes no temporary file in a folder of more than 246 characters, and GPUCompiler writes its programs through one."
_too_deep(depot)=Sys.iswindows() && length(joinpath(abspath(depot),"scratchspaces","0"^36,"disk_cache","0"^39))>246
_has_gpu()=Sys.which("nvidia-smi")!==nothing
"Refuses while another julia process is on the GPU. The solver's own, stricter gate (gpu_gate) runs before the tiny cases."
function _gpu_free()
    text=read(`nvidia-smi --query-compute-apps=pid,process_name --format=csv,noheader`,String)
    occursin("julia",lowercase(text)) && error("a julia process is on the GPU: ",strip(text))
    nothing
end
"The version of the solver, for the note of a failed preparation."
function _solver_key(native_dir)
    io=IOBuffer();println(io,VERSION)
    for root in (native_dir,joinpath(native_dir,"..","cmesh")),(dir,dirs,names) in walkdir(root)
        sort!(dirs)
        for n in sort(names);(endswith(n,".jl")||endswith(n,".toml")) && write(io,n,read(joinpath(dir,n)));end
    end
    bytes2hex(sha256(take!(io)))
end

"""
The solver package with its GPU code compiled, and the GPU lock if that was taken here. Julia compiles this variant once for
each version of the solver, on this machine; that runs two tiny cases on the GPU, hence under the shared lock (gpu_lock.jl,
loaded by the caller), which the run then keeps. If it cannot be prepared, the run goes on with the plain package and
compiles its GPU code as it goes, which costs about a minute; the next attempt follows after an hour at the earliest.
"""
function _load_gpu_variant(id::Base.PkgId,native_dir,depot)
    # this query reads the cache files' checksums, as the loading does: a damaged file is compiled again under the lock
    ready()=Base.compilecache_freshest_path(id)!==nothing
    function plain(why)
        filter!(!=(GPU_CODE_ENV),LOAD_PATH)
        println("PB GPU CODE: not prepared (",why,"); this run compiles it as it goes");flush(stdout)
        Base.require(id),nothing
    end
    _too_deep(depot) && return plain("the path of "*depot*" is too long for Windows")
    push!(LOAD_PATH,GPU_CODE_ENV)
    ready() && return Base.require(id),nothing
    note=joinpath(depot,"gpu_code_failed.txt");key=_solver_key(native_dir)
    isfile(note) && time()-mtime(note)<GPU_CODE_RETRY && read(note,String)==key && return plain("an attempt within the last hour failed")
    _has_gpu() || return plain("nvidia-smi was not found")
    lock=Main.AirfoilGPULock.acquire!("the solver's GPU code, compiled once for this version, and the run that needs it"; once=true)
    Main.AirfoilGPULock.gate_wait(_gpu_free)
    package=try
        ready() || (println("PB GPU CODE: compiling the solver for the GPU, once for this version of it; about two minutes");flush(stdout))
        Base.require(id)
    catch err
        err isa InterruptException && rethrow()
        println("PB GPU CODE: ",sprint(showerror,err));nothing
    end
    package===nothing || return package,lock
    Main.AirfoilGPULock.release!(lock);write(note,key)
    plain("the reason is above")
end

"The run's GPU lock: the one taken while loading, or a new one."
function take_lock!(load,what)
    held=get(load,:gpu_lock,nothing)
    held===nothing ? Main.AirfoilGPULock.acquire!(what; once=true) : held
end

"The solver's hook for recorded GPU launches: the compiled one of the GPU variant, or one made from the loaded CUDA."
function attach_graphs!(load,CUDA)
    hook=get(load,:attach_graphs,nothing)
    hook===nothing ? load.native.pb_graph_backend!(f->CUDA.capture(f),CUDA.instantiate,CUDA.launch) : hook()
end

"Load the checked named host package (`gpu`: its GPU variant), or a legacy snapshot without that package."
function load_native(snapshot::AbstractString; gpu::Bool=false)
    native_dir=normpath(joinpath(snapshot,"src","pbcav"))
    project_path=joinpath(native_dir,"Project.toml")
    isfile(project_path)||throw(ArgumentError("The requested native solver environment is missing"))
    project=TOML.parsefile(project_path)
    entry=joinpath(native_dir,"src",PACKAGE_NAME*".jl")
    if get(project,"name","")==PACKAGE_NAME
        get(project,"uuid","")==PACKAGE_UUID||throw(ArgumentError("The native host package has an unexpected identity"))
        isfile(entry)||throw(ArgumentError("The named native host package entry point is missing"))
        depot=_prepare_host_depot!()
        id=Base.PkgId(Base.UUID(PACKAGE_UUID),PACKAGE_NAME)
        # a snapshot from before the GPU variant has no such workload
        gpu=gpu && isfile(joinpath(native_dir,"src","gpu_precompile_workload.jl"))
        package,gpu_lock=gpu ? _load_gpu_variant(id,native_dir,depot) : (Base.require(id),nothing)
        return Base.invokelatest() do
            provenance=package.validate_provenance!(;native_dir)
            attach=isdefined(package,:attach_graphs!) ? package.attach_graphs! : nothing
            (native=package.PBCav,mode="named_package",provenance=provenance,cache_depot=depot,attach_graphs=attach,gpu_lock)
        end
    end
    isfile(entry)&&throw(ArgumentError("The native host package environment is inconsistent"))
    # The older pinned snapshots predate the wrapper. Preserve their own module
    # and arithmetic; errors in a named package are never hidden by this path.
    native=Base.include(@__MODULE__,joinpath(native_dir,"PBCav.jl"))
    source=Base.invokelatest() do
        isdefined(native,:freeair_source_signature) ? native.freeair_source_signature() : ""
    end
    (native=native,mode="legacy_include",provenance=(schema="legacy",native_sha256=source,
        bundle_sha256="",workload="none",julia_version=string(VERSION)),cache_depot="")
end

end
