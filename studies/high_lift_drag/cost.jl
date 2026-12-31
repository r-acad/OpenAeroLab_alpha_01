# Descriptive run costs from the recorded iterations. No impact on eligibility or the registered comparisons.
include("files.jl")
using Statistics,Printf
for (grid,sha) in zip(grids,ARGS)
    verifyhl(grid*"_raw",sha)
    dir=here(grid)
    result=TOML.parsefile(joinpath(dir,"result.toml"))
    function records(file)
        text=readlines(joinpath(dir,file))
        header=split(strip(popfirst!(text)),',')
        [Dict(zip(header,parse.(Float64,split(s,',')))) for s in text if !isempty(strip(s))]
    end
    r=records("rejection_history.csv")
    h=records("loads_history.csv")
    @assert length(h)==length(r)==result["steps"]
    @assert all(i->h[i]["step"]==r[i]["step"]==i && h[i]["dt"]==r[i]["dt"],eachindex(h))
    @assert sum(v for (k,v) in last(r) if !(k in ("step","t","dt","total_rejections")))==last(r)["total_rejections"]
    println(grid," / ",result["outcome"]," / seconds ",result["march_wall_seconds"])
    println("Final cumulative rejection counts ",sort(collect(k=>Int(v) for (k,v) in last(r) if !(k in ("step","t","dt")))))
    println("Time includes startup of march, distinct from worker total ",result["worker_wall_seconds"])
    for (name,range) in (("all",eachindex(h)),("last 100",max(1,length(h)-99):length(h)))
        getcol(k)=[h[i][k] for i in range]
        @printf("%s accepted steps %d, median pseudo-step %.6g, peak %.6g, median linear iterations per accepted step %.1f, end time coordinate %.6g\n",
            name,length(range),median(getcol("dt")),maximum(getcol("dt")),median(getcol("linear_its")),last(h)["t"])
    end
end
