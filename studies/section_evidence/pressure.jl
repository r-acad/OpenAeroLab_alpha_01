using SHA,TOML
function verified_launch()
    root=@__DIR__
    receipt=joinpath(root,"pressure.sha256")
    @assert bytes2hex(sha256(read(receipt)))==only(ARGS)
    for row in eachline(receipt)
        hash,name=split(row," *";limit=2)
        @assert bytes2hex(sha256(read(normpath(root,name))))==hash name
    end
    cfg=joinpath(root,"pressure.toml")
    dir=joinpath(root,"gregory10")
    @assert normpath(TOML.parsefile(cfg)["outdir"])==normpath(dir) && !ispath(dir)
    mkdir(dir)
    empty!(ARGS)
    push!(ARGS,cfg)
    normpath(root,"../../../01_PUBLIC_PROJECT_REPOSITORY/apps/airfoil_web/src/workers/lowspeed_worker.jl")
end
include(verified_launch())
