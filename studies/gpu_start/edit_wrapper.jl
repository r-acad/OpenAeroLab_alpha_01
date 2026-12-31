# The solver package's opt-in GPU preparation, in a copy of the solver.   edit_wrapper.jl <solver>/src/pbcav/src <companion source>
const D=ARGS[1];f=joinpath(D,"PBCavNativeCache.jl");s=read(f,String);crlf=occursin("\r\n",s);s=replace(s,"\r\n"=>"\n")
rep(a,b)=(count(a,s)==1 || error("not once: ",first(a,60));global s=replace(s,a=>b))
rep("include(\"host_precompile_workload.jl\")\n","""include("host_precompile_workload.jl")

# The GPU variant. With the preference gpu_code = true (apps/airfoil_web/gpu_code sets it, together with GPUCompiler's disk
# cache) this package also loads CUDA and, while it is being compiled, runs two tiny cases on the GPU, so that the host code
# and the inferred kernels are stored with the package and the GPU programs on disk. The sources and the arithmetic are the
# same. Julia keeps the two variants as separate cache files; without the preference nothing here touches CUDA. Whoever
# loads the GPU variant when it is not compiled yet must hold the GPU lock.
Base.record_compiletime_preference(Base.PkgId(@__MODULE__).uuid,"gpu_code")
const GPU_CODE=get(Base.get_preferences(Base.PkgId(@__MODULE__).uuid),"gpu_code",false)===true
@static if GPU_CODE
    using CUDA
    include("gpu_precompile_workload.jl")
end
""")
rep("@compile_workload begin\n    _cpu_sst_workload()\nend\n","""@static if GPU_CODE
    if CUDA.functional()
        @compile_workload begin
            _gpu_sst_workload()
        end
    end
else
    @compile_workload begin
        _cpu_sst_workload()
    end
end
""")
rep("workload=\"cpu_sst_coupled_v1\"","workload=GPU_CODE ? \"gpu_sst_steady_v1\" : \"cpu_sst_coupled_v1\"")
rep("# No CUDA import, device query, context, device allocation or CUDA graph capture.\n","# The CPU variant: no CUDA import, device query, context, device allocation or CUDA graph capture.\n")
write(f,crlf ? replace(s,"\n"=>"\r\n") : s)
w=read(ARGS[2],String);i=first(findfirst("const COMMON",w));j=first(findfirst("\nif CUDA.functional()",w));w=w[i:j]
w=replace(w,"P."=>"PBCav.","const COMMON"=>"const GPU_COMMON","merge(COMMON"=>"merge(GPU_COMMON","const SHARP"=>"const GPU_SHARP","const FLAP"=>"const GPU_FLAP","tiny(SHARP"=>"_gpu_case(GPU_SHARP","tiny(FLAP"=>"_gpu_case(GPU_FLAP",
    "function tiny("=>"function _gpu_case(","function section("=>"function _gpu_section(","section(joinpath"=>"_gpu_section(joinpath","function workload()"=>"function _gpu_sst_workload()","    attach!()\n"=>"    attach_graphs!()\n","CPU()"=>"PBCav.CPU()")
write(joinpath(D,"gpu_precompile_workload.jl"),"# Two tiny steady cases on the GPU with the settings Airfoil Lab sends: they are run while the GPU variant of the package is compiled.\ncapture(f)=CUDA.capture(f)\n\"The solver's graph hook, as compiled here.\"\nattach_graphs!()=PBCav.pb_graph_backend!(capture,CUDA.instantiate,CUDA.launch)\n\n"*rstrip(w)*"\n")
