# Fresh comparison, always from reviewed inputs and without inherited solver jobs.
include("freeze.jl")
using Printf
const batch=ARGS[1]
const manifest=joinpath(base,batch*".sha256")
@assert digest(manifest)==ARGS[2] && read(manifest,String)==inputs()
const out=joinpath(base,batch)
@assert !ispath(out)
mkdir(out)
include(joinpath(web,"src/server.jl"))
const A=AirfoilWeb
const F=A.SectionFidelity
const X=A.AirfoilXfoilBackend
const S=A.SectionDesign
println("XFOIL lookup ",repr(X.executable())," registered ",repr(executable))
@assert samefile(X.executable(),executable) && digest(X.executable())==digest(executable)
@assert !isnothing(S.PACK) && samefile(joinpath(S.PACK_DIR,"catalog.json"),pack)
println("Input files confirmed")
const methods=("JX0","XF0","XF15")
function references()
    rows=NamedTuple[]
    grit=0
    for s in strip.(readlines(ref))
        m=match(r"^zone,\s*t=\"(\d+) grit\"",s)
        if !isnothing(m)
            grit=parse(Int,m[1])
        elseif grit!=0 && !isempty(s)
            angle,cl,cd=parse.(Float64,split(s))
            @assert grit in (80,120,180) && isfinite(angle+cl+cd) && cd>0
            0<angle<=10.5 && .1<=cl<=1.1 && push!(rows,(;grit,angle,cl,cd,key=string(grit,"_",angle)))
        end
    end
    @assert length(rows)==15 && allunique(r.key for r in rows)
    rows
end
function runpoint(method,key,foil,a,re,trip)
    dir=joinpath(out,key,method)
    mkpath(dir)
    flow=Dict{String,Any}("alpha_deg"=>a,"reynolds"=>re,"mach"=>method=="XF15" ? .15 : 0.,
        "trip_upper"=>trip,"trip_lower"=>trip,"ncrit"=>9.,"jxfoil_prescribed"=>method=="JX0")
    jx=method=="JX0"
    point=if jx
        only(F.tripped_sweep(foil,[a],flow)["points"])
    else
        req=Dict{String,Any}("airfoil"=>Dict("kind"=>"naca4","id"=>"0012"),"alphas"=>[a],"flow"=>flow)
        only(X.run_case(req,foil,dir)["results"])
    end
    p=F.annotate!(point)
    write(joinpath(dir,"point.json"),JSON3.write((;flow,point=p)))
    status=p["status"]
    proof=p["provenance"]
    pressure=p["pressure_check"]
    transition=get(p,"transition_check","unavailable")
    eligible=get(p,"converged",false)===true && get(proof,"converged",false)===true &&
        status in ("ok","converged") &&
        !occursin("plateau",lowercase(string(get(proof,"selection",""),get(proof,"status","")))) &&
        all(k->F.good(get(p,k,nothing)),("cl","cd","cm","alpha_deg","reynolds")) && p["cd"]>0 &&
        abs(p["alpha_deg"]-a)<=1e-5 && isapprox(p["reynolds"],re;rtol=1e-8) &&
        transition!="unavailable" && pressure["status"] in ("review","consistent") &&
        (!jx || F.good(get(p,"viscous_station_cp_min",nothing)))
    panels=sum(length(p["cp"][side]) for side in ("upper","lower"))-(jx || !eligible ? 0 : 1)
    (;method,key,status,eligible,pressure,transition,panels,trip,top=get(p,"top_xtr",nothing),bottom=get(p,"bot_xtr",nothing),
        attempts=length(get(proof,"attempts",[1])),cl=p["cl"],cd=p["cd"],station=get(p,"viscous_station_cp_min",nothing))
end
function score(rows)
    ok=filter(r->r.eligible,rows)
    summary=(;total=length(rows),usable=length(ok),pressure_flags=count(r->r.pressure["status"]=="review",rows),
        trip_flags=count(r->r.transition=="review",rows),retries=count(r->r.attempts>1,rows))
    isempty(ok) && return summary
    err=abs.([r.cl-r.refcl for r in ok])
    drag=abs.([100*(r.cd/r.refcd-1) for r in ok])
    (;summary...,meanCL=sum(err)/length(ok),maxCL=maximum(err),meanCDpct=sum(drag)/length(ok),maxCDpct=maximum(drag))
end
function ladson()
    refs=references()
    foil=A.AirfoilJXBackend.JXfoil.naca4_airfoil(12;n=161)
    @assert length(foil.x)==161
    rows=NamedTuple[]
    for b in refs,m in methods
        r=runpoint(m,b.key,foil,b.angle,6e6,.05)
        push!(rows,(;r...,b.grit,b.angle,refcl=b.cl,refcd=b.cd))
        println(b.key," ",m," ",r.status," ",r.eligible," panels=",r.panels," pressure=",r.pressure["status"]," transition=",r.transition)
        flush(stdout)
    end
    common=[b.key for b in refs if count(r->r.key==b.key&&r.eligible,rows)==3]
    scores=Dict{String,Any}()
    for m in methods
        chosen=filter(r->r.method==m,rows)
        scores[m]=(;all=score(chosen),paired=score(filter(r->r.key in common,chosen)),
            grit=[(;grit=g,score(filter(r->r.grit==g,chosen))...) for g in (80,120,180)])
        println(m," ",scores[m].all)
    end
    (;rows,common,scores)
end
flag(x)=x>.01 ? "Clear" : x < -.01 ? "Below" : "Sensitive"
function replay()
    rows=NamedTuple[]
    for p in JSON3.read(read(ac)).points
        w=only(filter(r->r.pitch==0,p.samples))
        f=S.geometry((;section="p$(p.id)",flap=0.),(;)).f
        r=runpoint("JX0","P$(p.id)",f,w.angle,p.re,.01)
        valid=all(F.good,(r.cl,r.cd,r.station))
        parity=valid && maximum(abs.([r.cl-p.fixed.cl,r.cd-p.fixed.cd,r.station-p.fixed.cp]))<=1e-7
        pressure=valid ? r.station+p.sigma : nothing
        result=(;r...,parity,angle=w.angle,target=p.target,
            lift_error=valid ? r.cl-p.target : nothing,margin=pressure,archive=w.margin,
            decision=valid ? flag(pressure) : "Unavailable",original=flag(w.margin))
        push!(rows,result)
        println(r.key," parity=",parity," usable=",r.eligible," margin=",pressure," vs W ",w.margin," CL error=",result.lift_error)
        flush(stdout)
    end
    rows
end
function stored()
    map(S.PACK.aero.tests) do t
        cp=Dict(String(k)=>[[x,c] for (x,c) in zip(v.x,v.cp)] for (k,v) in pairs(t.curves))
        info=F.check_pressure(Dict("backend"=>"transonic","cp"=>cp,"alpha_deg"=>t.alpha,"cl"=>t.cl,"cd"=>t.cd))
        println("RAE ",t.case," ",info["status"]," Δ normal ",get(info,"difference",nothing))
        (;t.case,t.covered,t.mae,t.peak,info)
    end
end
air=ladson()
write(joinpath(out,"ladson.json"),JSON3.write(air))
hydro=replay()
write(joinpath(out,"replay.json"),JSON3.write(hydro))
gas=stored()
write(joinpath(out,"rae.json"),JSON3.write(gas))
@assert read(manifest,String)==inputs()
println("Fixed-angle replay parity ",count(r->r.parity,hydro),"/6; all-method common Ladson rows ",length(air.common),"/15")
