# Where does the time of a sweep's later angle go besides the march? The worker's own statements, timed, twice (the second is a later angle).
#   julia --startup-file=no --threads=8 --project=<solver>/src/pbcav time_phases.jl <worker file> <input.toml> <scratch folder>
using TOML
filter!(p->p!="@v#.#",LOAD_PATH);const W=ARGS[1];const S=joinpath(dirname(W),"..");const CFG0=TOML.parsefile(ARGS[2])
include(joinpath(S,"lowspeed_native_loader.jl"));include(joinpath(S,"protocol.jl"));include(joinpath(S,"full_field_artifact.jl"));include(joinpath(S,"gpu_lock.jl"));using KernelAbstractions
struct PointDone<:Exception;code::Int;end
const LOWSPEED_HOST=(snapshot=normpath(CFG0["snapshot"]),native_load=AirfoilLowSpeedNative.load_native(CFG0["snapshot"]),input=Ref(""),take_gpu! =w->nothing,PointDone=PointDone)
for n in 1:2
    cfg=copy(CFG0);cfg["outdir"]=replace(joinpath(ARGS[3],string(n)),'\\'=>'/');cfg["knobs"]=merge(cfg["knobs"],Dict("PB_BACKEND"=>"cpu"));cfg["knobs"]["PB_BACKEND"]=="cpu" && delete!(cfg["knobs"],"PB_SPEED");cfg["max_steps"]=1;mkpath(cfg["outdir"])
    f=joinpath(cfg["outdir"],"input.toml");open(io->TOML.print(io,cfg),f,"w");LOWSPEED_HOST.input[]=f
    M=Module(Symbol("T",n));Core.eval(M,:(include(f)=Base.include($M,f)));t=time();rows=Tuple{Float64,String}[]
    mark(ex)=(global LAST;t1=time();push!(rows,(t1-t,first(replace(string(Base.remove_linenums!(ex)),r"\s+"=>" "),95)));t=time();ex)
    try
        src=read(W,String);pos=1
        while true
            ex,pos=Meta.parse(src,pos;filename=W);ex===nothing && break
            Core.eval(M,ex);mark(ex isa Expr ? ex : Expr(:block,ex))
            pos>lastindex(src) && break
        end
    catch err;println("stopped: ",first(sprint(showerror,err),300));end
    println("== pass $n: total ",round(sum(first,rows);digits=1)," s");for (s,x) in sort(rows;rev=true)[1:min(14,end)];println(lpad(round(s;digits=2),7)," s  ",x);end
end
