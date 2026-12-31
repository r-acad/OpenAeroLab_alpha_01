include("files.jl")
function hl_config()
    name=first(ARGS)
    verifyhl("registered",ARGS[2])
    if name in grids
        @assert length(ARGS)==(name=="lab" ? 3 : 4)
        verifyhl("meshes",ARGS[3])
        check_grids()
        if name=="dense"
            verifyhl("gate",ARGS[4])
            @assert read(here("eligible.txt"),String)==join(ARGS[2:3]," ")*" "*digesthl(here("lab_raw.sha256"))
        end
    else
        @assert name in ("lab_mesh","dense_mesh") && length(ARGS)==2
    end
    cfg=here(name*".toml")
    @assert normpath(TOML.parsefile(cfg)["outdir"])==here(name)
    mkdir(here(name))
    empty!(ARGS)
    push!(ARGS,cfg)
    joinpath(labroot,"src/workers/lowspeed_worker.jl")
end
include(hl_config())
