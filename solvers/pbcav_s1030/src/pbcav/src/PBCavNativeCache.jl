module PBCavNativeCache

using PrecompileTools
using SHA
using TOML

const NATIVE_DIR=normpath(joinpath(@__DIR__,".."))
const CACHE_SCHEMA="PBCavNativeHost/1"
include(joinpath(NATIVE_DIR,"PBCav.jl"))
include("host_precompile_workload.jl")

# The GPU variant. With the preference gpu_code = true (apps/airfoil_web/gpu_code sets it, together with GPUCompiler's disk
# cache) this package also loads CUDA and, while it is being compiled, runs two tiny cases on the GPU, so that the host code
# and the inferred kernels are stored with it. The first job that uses a kernel then leaves its finished GPU program on disk
# for all later ones. Julia stores GPU kernels only with the package that defines them, hence not a package beside this one.
# The sources and the arithmetic are the same. Julia keeps the two variants as separate cache files; without the preference
# nothing here touches CUDA. Whoever loads the GPU variant when it is not compiled yet must hold the GPU lock.
Base.record_compiletime_preference(Base.PkgId(@__MODULE__).uuid,"gpu_code")
# The value "cpu" is for tests: the same variant, its two cases run on the CPU.
const GPU_CODE=get(Base.get_preferences(Base.PkgId(@__MODULE__).uuid),"gpu_code",false)
@static if GPU_CODE!==false
    using CUDA
    include("gpu_precompile_workload.jl")
end

"All native/generator Julia sources and the locked environment, including this wrapper."
function _bundle_signature()
    io=IOBuffer()
    for root in (NATIVE_DIR,normpath(joinpath(NATIVE_DIR,"..","cmesh")))
        for (dir,dirs,names) in walkdir(root)
            sort!(dirs)
            include_dependency(dir)
            for name in sort!(filter(n->endswith(n,".jl"),names))
                path=joinpath(dir,name)
                write(io,replace(relpath(path,dirname(NATIVE_DIR)),'\\'=>'/'))
                write(io,read(path))
            end
        end
    end
    for name in ("Project.toml","Manifest.toml","LocalPreferences.toml")
        path=joinpath(NATIVE_DIR,name)
        if isfile(path)
            include_dependency(path)
            write(io,name);write(io,read(path))
        end
    end
    bytes2hex(sha256(take!(io)))
end

# Captured together with the methods; never relabel an old module using files
# edited after loading. Julia also tracks ordinary include dependencies above.
const LOADED_BUNDLE_SHA256=_bundle_signature()
const LOADED_NATIVE_SHA256=PBCav.freeair_source_signature()

"Validate the exact loaded module and environment before a fresh worker uses it."
function validate_provenance!(;native_dir::AbstractString=NATIVE_DIR)
    expected=realpath(native_dir)
    realpath(NATIVE_DIR)==expected || throw(ArgumentError("Native host package was loaded from a different solver directory"))
    project=Base.active_project()
    project!==nothing && realpath(project)==realpath(joinpath(expected,"Project.toml")) ||
        throw(ArgumentError("Native host package is not running in the requested solver environment"))
    LOADED_NATIVE_SHA256==PBCav._freeair_disk_source_signature() ||
        throw(ArgumentError("Native solver source changed after loading; start a fresh checked worker"))
    LOADED_BUNDLE_SHA256==_bundle_signature() ||
        throw(ArgumentError("Native host package source or locked environment changed after loading; start a fresh checked worker"))
    (schema=CACHE_SCHEMA,native_sha256=LOADED_NATIVE_SHA256,bundle_sha256=LOADED_BUNDLE_SHA256,
        workload=GPU_CODE===false ? "cpu_sst_coupled_v1" : GPU_CODE===true ? "gpu_sst_steady_v1" : "gpu_sst_steady_v1 on the CPU",julia_version=string(VERSION))
end

# Every state/work array is local and discarded after the workload.
@static if GPU_CODE!==false
    # An error here, and so no stored variant: one without its GPU code would pass for a prepared one.
    GPU_CODE===true && !CUDA.functional() && error("the solver's GPU variant needs a working GPU to be compiled")
    @compile_workload begin
        _gpu_sst_workload(GPU_CODE===true ? CUDABackend() : PBCav.CPU())
    end
else
    # No CUDA import, device query, context, device allocation or CUDA graph capture.
    @compile_workload begin
        _cpu_sst_workload()
    end
end

end
