include("files.jl")
using JSON3,Printf
for (name,sha) in zip(ARGS[1:2:end],ARGS[2:2:end])
    verifyhl(name,sha)
    details=JSON3.read(read(here(name,"details.json")),Dict{String,Any})
    for key in sort(collect(keys(details["rows"])))
        r=details["rows"][key]
        d=r["detail"]
        function fmtval(x)
            isnothing(x) ? "NA" : @sprintf("%+.2f",x)
        end
        label=r["qualified"] ? join([join(map(i->fmtval(r["scores"][string(g)][i]),["pct","matched"]),"/") for g in (80,120,180)]," ") : join(r["flags"],"/")
        print(rpad(key,15)," ",rpad(d["status"],14))
        if haskey(d,"xtr")
            print(" xtr ",rpad(join(d["xtr"]," "),16)," attempts ",length(d["attempts"])," ")
        elseif haskey(d,"seconds")
            @printf(" %5d steps %6.0f s y+ %.2f/%.2f ",d["steps"],d["seconds"],d["median_yplus"],d["max_yplus"])
        end
        println(label)
    end
end
