module RANSAcceleration

using SHA

export configure_compressible!

const METHODS=("standard","newton")
# "newton": the implicit Newton march on the marched mesh (CPU, Float64). It has its own worker and configuration
# (backends/newton_backend.jl, workers/newton_worker.jl).
const NEWTON_LABEL="implicit Newton-Krylov march (CPU, Float64, marched mesh)"

function numerical_source_receipt()
    root=normpath(joinpath(@__DIR__,"..","..","..",".."))
    paths=vcat([joinpath("src","compressible",name) for name in readdir(joinpath(root,"src","compressible"))
        if startswith(name,"cmesh_steady_")&&endswith(name,".jl")],
        [joinpath("src","compressible","cmesh_solver_ka.jl"),
         joinpath("src","compressible","cmesh_geometric_reconstruction_ka.jl"),joinpath("src","cmesh","cmesh_flux_core.jl"),
         joinpath("src","cmesh","cmesh_wallfun.jl"),joinpath("src","cmesh","cmesh_metrics.jl"),joinpath("src","collision","lattice.jl")])
    Dict(replace(path,'\\'=>'/')=>bytes2hex(open(sha256,joinpath(root,path))) for path in paths)
end

"Select an actual iteration method; never silently substitute a different solver."
function configure_compressible!(cfg,flow;coupled=false)
    method=String(get(flow,"rans_method","standard"))
    method in METHODS || throw(ArgumentError("Unknown steady RANS method: $method"))
    method!="standard" && get(cfg,"time_mode","steady")!="steady" &&
        throw(ArgumentError("The selected RANS iteration method requires steady mode"))
    coupled && method=="newton" && throw(ArgumentError(
        "The Implicit Newton method has its own worker and marched mesh; it cannot be configured for the coupled C+H driver."))
    cfg["rans_method"]=method
    cfg["rans_acceleration_method"]=method=="newton" ? NEWTON_LABEL : "standard explicit"
    cfg
end

end
