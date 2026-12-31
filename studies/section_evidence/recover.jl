module Recovery
using SHA,TOML
const base=@__DIR__
const root=realpath(joinpath(base,"../../../01_PUBLIC_PROJECT_REPOSITORY"))
const old=joinpath(base,"gregory10")
const dest=joinpath(base,"saved10")
const state=joinpath(old,"state_checkpoint.jls")
const path=joinpath(base,"saved.toml")
digest(p)=bytes2hex(sha256(read(p)))
function verify(name)
    for line in eachline(joinpath(base,name*".sha256"))
        expected,p=split(line," *";limit=2)
        @assert digest(normpath(base,p))==expected p
    end
end
function receipt(files,name,register)
    text=join((digest(p)*" *"*relpath(p,base)*"\n" for p in sort(files)))
    out=joinpath(base,name*".sha256")
    if register
        @assert !ispath(out)
        write(out,text)
        println("Registered ",digest(out))
        exit()
    end
    @assert text==read(out,String) && digest(out)==last(ARGS)
end
function run()
    verify("pressure")
    verify("analysis")
    verify("fresh_raw")
    t=TOML.parsefile(joinpath(old,"result.toml"))
    cfg=TOML.parsefile(joinpath(base,"pressure.toml"))
    @assert t["outcome"]=="INCOMPLETE" && 0<t["steps"]<t["max_steps"]==cfg["max_steps"]==2000
    @assert isempty(t["mesh_gate_failures"]) && all(isfinite,(t["cl"],t["cd"],t["cm"])) && t["cd"]>0
    @assert t["wall_cap"]==cfg["wall_cap"]==3600 && t["alpha_deg"]==cfg["alpha"]==10
    @assert t["reynolds"]==cfg["reynolds"]==2.88e6 && t["foil_sha256"]==digest(cfg["foil"])
    @assert occursin("Accepted",read(joinpath(base,"RECOVERY_REVIEW.md"),String))
    cfg["max_steps"]-=t["steps"]
    cfg["outdir"]=dest
    cfg["warm_start"]=state
    cfg["require_warm_start"]=true
    if first(ARGS)=="register"
        @assert !ispath(dest) && !ispath(path) && isfile(state)
        open(io->TOML.print(io,cfg;sorted=true),path,"w")
    end
    @assert TOML.parsefile(path)==cfg
    inputs=[@__FILE__,path,state,joinpath.(base,["pressure.sha256","analysis.sha256","fresh_raw.sha256","RECOVERY.md","RECOVERY_REVIEW.md"])...]
    if first(ARGS) in ("register","run")
        receipt(inputs,"saved",first(ARGS)=="register")
        @assert first(ARGS)=="run" && Threads.nthreads()==4 && !ispath(dest)
        mkdir(dest)
        empty!(ARGS)
        push!(ARGS,path)
        Base.include(Main,joinpath(root,"apps/airfoil_web/src/workers/lowspeed_worker.jl"))
    else
        verify("saved")
        raw=[joinpath(base,"saved.sha256"),joinpath(base,"saved10.out"),joinpath(dest,"result.toml"),joinpath(dest,"surface_cp.csv")]
        receipt(raw,"saved_raw",first(ARGS)=="freeze")
        @assert first(ARGS)=="read"
        v=TOML.parsefile(joinpath(dest,"result.toml"))
        @assert normpath(v["warm_start_source"])==normpath(state) && v["steps"]+t["steps"]<=2000
        for k in ("commit","mesh_x_sha256","mesh_y_sha256","alpha_deg","reynolds","tu","mut_ratio","foil_sha256","steady_tol","turb_steady_tol")
            @assert v[k]==t[k] k
        end
        script=joinpath(base,"study.jl")
        pre=first(split(read(script,String),"function main(mode)";limit=2))
        empty!(ARGS)
        append!(ARGS,["archive",digest(joinpath(base,"analysis.sha256"))])
        Base.include_string(Main,pre*"""
        result_saved=low("new",joinpath(base,"saved10"),10.)
        @assert inputs==snapshot()
        verify("saved")
        verify("saved_raw")
        out_saved=joinpath(base,"saved.json")
        @assert !ispath(out_saved)
        write(out_saved,JSON3.write(result_saved))
        println("saved ",hashfile(out_saved))
        """,script)
    end
end
end
Recovery.run()
