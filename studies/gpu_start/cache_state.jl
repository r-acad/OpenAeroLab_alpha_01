# Are the prepared kernels recognised as coming from the package, so that GPUCompiler may store them?   cache_state.jl <depot>
filter!(p->p!="@v#.#",LOAD_PATH);filter!(p->normpath(p)!=normpath(ARGS[1]),DEPOT_PATH);pushfirst!(DEPOT_PATH,ARGS[1]);ENV["JULIA_DEPOT_PATH"]=join(DEPOT_PATH,';');push!(LOAD_PATH,joinpath(@__DIR__,"gpucache"))
using TOML,KernelAbstractions
include(joinpath(@__DIR__,"..","..","..","01_PUBLIC_PROJECT_REPOSITORY","apps","airfoil_web","src","gpu_lock.jl"))
const N=Base.require(Base.PkgId(Base.UUID("6f0a2905-8233-4ec0-9ceb-66eb6ae42f8a"),"PBCavNativeCache"));const H=AirfoilGPULock.acquire!("GPU code cache check")
try
    AirfoilGPULock.gate_wait(()->N.PBCav.gpu_gate("GPU code cache check"));@eval using CUDA
    g=Base.require(Base.PkgId(Base.UUID(TOML.parsefile(joinpath(@__DIR__,"gpucache","Project.toml"))["uuid"]),"PBCavGPUCache"));G_=CUDA.GPUCompiler
    println("disk cache on: ",Base.invokelatest(G_.disk_cache_enabled))
    t=@elapsed Base.invokelatest(g.attach!)
    println("tiny cases: ",round(@elapsed(Base.invokelatest(g.workload));digits=1)," s")
    cis=[k[1] for k in keys(CUDA.compiler_cache(CUDA.context())) if k[1] isa Core.CodeInstance];ids=[Base.object_build_id(c) for c in cis]
    println(length(cis)," kernels; with a build id (stored by a package) ",count(!isnothing,ids))
    foreach(i->println("   ",ids[i]===nothing ? "runtime " : "package ",cis[i].def isa Core.MethodInstance ? cis[i].def.def.name : cis[i].def),1:min(8,length(cis)))
finally;AirfoilGPULock.release!(H);end
