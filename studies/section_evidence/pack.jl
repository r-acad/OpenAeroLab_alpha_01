# Publish compact, verified comparison data only to the local private Lab.
using JSON3,SHA,TOML
const base=@__DIR__
const priv=realpath(joinpath(base,"../.."))
const pub=realpath(joinpath(priv,"../01_PUBLIC_PROJECT_REPOSITORY"))
const old=realpath(joinpath(priv,"validation/fidelity_2d"))
const dest=joinpath(priv,"apps/airfoil_web/engineering")
const scratch=joinpath(priv,"TEMP_DELETEABLE/section_evidence")
const foil=joinpath(pub,"solvers/pbcav_s1030/tools/naca0012_tmr_sharp_app1201.dat")
digest(path)=bytes2hex(sha256(read(path)))
include(joinpath(scratch,"candidate/apps/airfoil_web/src/server.jl"))
include("shape.jl")
if ARGS==["test"]
    println("Imported coordinate match ",roundtrip(foil,scratch))
    exit()
end
function verify(stem)
    path=joinpath(base,stem*".sha256")
    for line in eachline(path)
        key,name=split(line," *";limit=2)
        @assert digest(normpath(base,name))==key name
    end
    digest(path)
end
function material()
    sources=Dict{String,String}()
    for name in ("analysis","pressure","gas","refinement","gas_raw","fresh_raw","refine_raw")
        sources[name]=verify(name)
    end
    @assert digest(joinpath(scratch,"candidate/apps/airfoil_web/src/engineering/pressure_metrics.jl"))==
        digest(joinpath(base,"pressure_metrics.jl"))
    function scored(name)
        file=joinpath(base,name*".json")
        key=digest(file)
        @assert occursin(name*" "*key,read(joinpath(base,name*".out"),String))
        sources[name*".json"]=key
        JSON3.read(read(file))
    end
    sources["beta"]=verify("beta")
    sources["beta_raw"]=verify("beta_raw")
    @assert occursin("Madrid beta ENDED exit 0",read(joinpath(base,"pids.txt"),String))
    archive=scored("archive")
    refine=scored("refine")
    beta=map(refine) do t
        label="$(round(Int,100t.m))_$(t.divisor).csv"
        p=joinpath(base,"beta_"*label)
        @assert read(p)==read(joinpath(base,"startup_"*label))
        file=p*".observation"
        sources[basename(file)]=digest(file)
        v=TOML.parsefile(file)
        @assert v["closure"]<=64eps(Float32) && 0<v["peak"]<=1 && v["volume"]>0
        v
    end
    gas=scored("gas")
    sources["sa"]=verify("sa")
    sources["sa_raw"]=verify("sa_raw")
    sources["sa.json"]=digest(joinpath(base,"sa.json"))
    @assert occursin("sa "*sources["sa.json"],read(joinpath(base,"readsa.out"),String))
    variant=JSON3.read(read(joinpath(base,"sa.json")))
    @assert variant.nodes==gas.nodes
    sa=(;winner=variant.winner,rows=filter(r->r.arm=="sa",variant.rows))
    @assert length(sa.rows)==3
    fresh=scored("fresh")
    @assert fresh.a==10 && !isnothing(fresh.pressure)
    saved=if isfile(joinpath(base,"saved.sha256"))
        @assert !fresh.qualified && fresh.status=="INCOMPLETE"
        sources["saved_input"]=verify("saved")
        sources["saved_raw"]=verify("saved_raw")
        trial=JSON3.read(read(joinpath(base,"saved.json")))
        sources["saved.json"]=digest(joinpath(base,"saved.json"))
        @assert occursin("saved "*sources["saved.json"],read(joinpath(base,"readsave.out"),String))
        @assert trial.a==fresh.a && trial.re==fresh.re && trial.revision==fresh.revision
        trial
    end
    panelpath=joinpath(old,"nose.json")
    sources["nose.json"]=digest(panelpath)
    @assert any(p->endswith(p,".out") && occursin("Report "*sources["nose.json"],read(p,String)),
        filter(p->occursin("nose",lowercase(basename(p))),readdir(old;join=true)))
    t=JSON3.read(read(panelpath))
    @assert length(t.common)==15 && length(t.rows)==45
    panels=[(;name,mach,s=t.scores[k].all) for (k,name,mach) in (("JX0","JXfoil",0.),("XF0","XFOIL",0.),("XF15","XFOIL",.15))]
    panelRows=[(;v.method,v.grit,v.angle,v.eligible,v.cl,v.cd,v.refcl,v.refcd) for v in t.rows]
    angles=[(;grit,values=sort(unique([v.angle for v in t.rows if v.grit==grit]))) for grit in (80,120,180)]
    @assert all(x->length(x.values)==5,angles)
    (;version=1,archive,refine,beta,gas,sa,fresh,saved,panels,panelRows,angles,sources,geometry=digest(foil),sharp=read(foil,String),imported=roundtrip(foil,scratch))
end
out=joinpath(base,"evidence.json")
if ARGS==["build"]
    @assert !ispath(out)
    data=JSON3.write(material())
    @assert sizeof(data)<8*1024^2
    write(out,data)
    println("Built ",digest(out))
elseif length(ARGS)==2 && first(ARGS)=="install"
    @assert digest(out)==ARGS[2] && read(out,String)==JSON3.write(material())
    for name in ("evidence.json","evidence.sha256")
        @assert !ispath(joinpath(dest,name)) && !ispath(joinpath(scratch,name))
    end
    mkpath(dest)
    cp(out,joinpath(scratch,"evidence.json"))
    write(joinpath(scratch,"evidence.sha256"),ARGS[2]*"\n")
    for name in ("evidence.sha256","evidence.json")
        mv(joinpath(scratch,name),joinpath(dest,name))
    end
    @assert digest(joinpath(dest,"evidence.json"))==ARGS[2]
    println("Saved local data ",ARGS[2])
else
    error("Unknown operation")
end
