# The independent review's findings.   edit_review.jl <repo>
include(joinpath(@__DIR__,"..","steady_solver","crlf_rep.jl"));const R=ARGS[1];const W=joinpath(R,"apps","airfoil_web","src");const S=joinpath(R,"solvers","pbcav_s1030","src","pbcav","src")
# 1. the process number is needed after the process has ended
rep(joinpath(W,"lowspeed","lowspeed_backend.jl"),
"trend::Vector{String}; gpu::Bool; pause::Float64\n    LowspeedSweep() = new(nothing, nothing, nothing, nothing, \"\", 0.0, String[], false, 90.0)"=>
"trend::Vector{String}; gpu::Bool; pause::Float64; pid::Int\n    LowspeedSweep() = new(nothing, nothing, nothing, nothing, \"\", 0.0, String[], false, 90.0, -1)",
"stdout=s.output, stderr=s.output); wait=false)\n    s.owned ="=>"stdout=s.output, stderr=s.output); wait=false)\n    s.pid = getpid(s.process)          # kept: a process that has ended no longer tells its number, which the GPU lock needs\n    s.owned =",
"    p = s.process; pid = try getpid(p) catch; -1 end\n    try close(s.input)"=>"    p = s.process\n    try close(s.input)",
"    pid > 0 && AirfoilGPULock.release_if_pid!(pid)\n    s.process = s.owned = nothing; s.gpu = false\n"=>"    s.pid > 0 && AirfoilGPULock.release_if_pid!(s.pid)\n    s.process = s.owned = nothing; s.gpu = false; s.pid = -1\n")
# 3, 5, 6, 7. the loader
f=joinpath(W,"lowspeed_native_loader.jl");s=read(f,String);a=first(findfirst("\"\"\"\nThe environment that selects",s));b=first(findfirst("\"The solver's hook for recorded GPU launches",s))
new=raw"""
\"\"\"
The environment that selects the solver package's GPU variant and GPUCompiler's disk cache (gpu_code/Project.toml; the
override is for tests). It is added only to processes that will use the GPU: every other one keeps the plain package, which
never loads CUDA.
\"\"\"
const GPU_CODE_ENV=normpath(get(ENV,"AIRFOIL_GPU_CODE_ENV",joinpath(@__DIR__,"..","gpu_code")))
"Seconds before a preparation that failed is tried again for the same version of the solver."
const GPU_CODE_RETRY=3600.0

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

\"\"\"
The solver package with its GPU code compiled, and the GPU lock if that was taken here. Julia compiles this variant once for
each version of the solver, on this machine; that runs two tiny cases on the GPU, hence under the shared lock (gpu_lock.jl,
loaded by the caller), which the run then keeps. If it cannot be prepared, the run goes on with the plain package and
compiles its GPU code as it goes, which costs about a minute; the next attempt follows after an hour at the earliest.
\"\"\"
function _load_gpu_variant(id::Base.PkgId,native_dir,depot)
    push!(LOAD_PATH,GPU_CODE_ENV)
    # this query reads the cache files' checksums, as the loading does: a damaged file is compiled again under the lock
    ready()=Base.compilecache_freshest_path(id)!==nothing
    ready() && return Base.require(id),nothing
    function plain(why)
        filter!(!=(GPU_CODE_ENV),LOAD_PATH)
        println("PB GPU CODE: not prepared (",why,"); this run compiles it as it goes");flush(stdout)
        Base.require(id),nothing
    end
    note=joinpath(depot,"gpu_code_failed.txt");key=_solver_key(native_dir)
    isfile(note) && time()-mtime(note)<GPU_CODE_RETRY && read(note,String)==key && return plain("an attempt within the last hour failed")
    _has_gpu() || return plain("nvidia-smi was not found")
    lock=Main.AirfoilGPULock.acquire!("the solver's GPU code, compiled once for this version, and the run that needs it")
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
    held===nothing ? Main.AirfoilGPULock.acquire!(what) : held
end

"""
new=replace(new,"\\\"\\\"\\\""=>"\"\"\"");write(f,s[1:prevind(s,a)]*new*s[b:end])
rep(f,"using TOML\n"=>"using SHA,TOML\n","        package=gpu ? _load_gpu_variant(id) : Base.require(id)\n"=>"        package,gpu_lock=gpu ? _load_gpu_variant(id,native_dir,depot) : (Base.require(id),nothing)\n",
    "cache_depot=depot,attach_graphs=attach)"=>"cache_depot=depot,attach_graphs=attach,gpu_lock)")
for w in ("lowspeed_worker.jl","lowspeed_ch_worker.jl")
    rep(joinpath(W,"workers",w),"HOST === nothing ? AirfoilGPULock.acquire!(\"output \$(OUT)\") :"=>"HOST === nothing ? AirfoilLowSpeedNative.take_lock!(NATIVE_LOAD, \"output \$(OUT)\") :",
    "# published first; the GPU lock (gpu_lock.jl) is taken only before the march, never in Create mesh (mesh_only).\n"=>"# published first; the GPU lock (gpu_lock.jl) is taken only before the march, never in Create mesh (mesh_only). One exception: a run that finds the\n# solver not yet compiled for the GPU takes the lock when it loads the solver, and keeps it (lowspeed_native_loader.jl).\n")
end
rep(joinpath(W,"workers","lowspeed_host.jl"),"    lock = AirfoilGPULock.acquire!(what)\n"=>"    lock = AirfoilLowSpeedNative.take_lock!(NATIVE, what)          # held already if the solver's GPU code was compiled here\n")
# 2, 4. the package
rep(joinpath(S,"PBCavNativeCache.jl"),
"const GPU_CODE=get(Base.get_preferences(Base.PkgId(@__MODULE__).uuid),\"gpu_code\",false)===true\n@static if GPU_CODE\n"=>
"# The value \"cpu\" is for tests: the same variant, its two cases run on the CPU.\nconst GPU_CODE=get(Base.get_preferences(Base.PkgId(@__MODULE__).uuid),\"gpu_code\",false)\n@static if GPU_CODE!==false\n",
"workload=GPU_CODE ? \"gpu_sst_steady_v1\" : \"cpu_sst_coupled_v1\""=>"workload=GPU_CODE===false ? \"cpu_sst_coupled_v1\" : GPU_CODE===true ? \"gpu_sst_steady_v1\" : \"gpu_sst_steady_v1 on the CPU\"",
"@static if GPU_CODE\n    if CUDA.functional()                    # without a GPU the variant is empty of prepared code\n        @compile_workload begin\n            _gpu_sst_workload()\n        end\n    end\n"=>
"@static if GPU_CODE!==false\n    # An error here, and so no stored variant: one without its GPU code would pass for a prepared one.\n    GPU_CODE===true && !CUDA.functional() && error(\"the solver's GPU variant needs a working GPU to be compiled\")\n    @compile_workload begin\n        _gpu_sst_workload(GPU_CODE===true ? CUDABackend() : PBCav.CPU())\n    end\n")
rep(joinpath(S,"gpu_precompile_workload.jl"),
"\"One tiny case through the calls of Airfoil Lab's workers; `steps` pseudo-steps on the coarsened mesh and on the mesh.\"\nfunction _gpu_case(own, foil, dir; steps=14)\n"=>
"\"One tiny case through the calls of Airfoil Lab's workers on the backend `be`; `steps` pseudo-steps on the coarsened mesh and on the mesh.\"\nfunction _gpu_case(be, own, foil, dir; steps)\n",
"merge(GPU_COMMON, own, Dict(\"PB_FOIL\"=>foil))"=>"merge(GPU_COMMON, own, Dict(\"PB_FOIL\"=>foil, \"PB_BACKEND\"=>be isa CUDABackend ? \"cuda\" : \"cpu\"))",
"    be = CUDABackend(); mc = plan"=>"    mc = plan","d(x) = CuArray(x); n = 8;"=>"d(x) = PBCav._dev(be, x); n = 8;",
"function _gpu_sst_workload()\n"=>"function _gpu_sst_workload(be=CUDABackend())\n    gpu = be isa CUDABackend; steps = gpu ? 14 : 3\n",
"    PBCav.gpu_gate(\"compiling the solver for the GPU\")          # one"=>"    gpu && PBCav.gpu_gate(\"compiling the solver for the GPU\")          # one",
"_gpu_case(GPU_SHARP, _gpu_section(joinpath(dir, \"sharp.dat\"), 0.0), mkdir(joinpath(dir, \"sharp\"))) +"=>"_gpu_case(be, GPU_SHARP, _gpu_section(joinpath(dir, \"sharp.dat\"), 0.0), mkdir(joinpath(dir, \"sharp\")); steps) +",
"_gpu_case(GPU_FLAP, _gpu_section(joinpath(dir, \"blunt.dat\"), 0.01), mkdir(joinpath(dir, \"flap\")))"=>"_gpu_case(be, GPU_FLAP, _gpu_section(joinpath(dir, \"blunt.dat\"), 0.01), mkdir(joinpath(dir, \"flap\")); steps)")
rep(joinpath(R,"apps","airfoil_web","README.md"),"are compiled by the run that needs them. If the variant cannot be compiled, the\nlog says `PB GPU CODE: not prepared` and the run uses the plain package.\n"=>
"are compiled by the run that needs them. The run that prepares it takes the GPU\nlock before it builds its mesh, and keeps it. If the variant cannot be compiled,\nthe log says `PB GPU CODE: not prepared`, the run uses the plain package, and\nthe next attempt follows after an hour or a change of the solver.\n")
