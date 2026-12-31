# Corrected retrospective reading of saved records. No flow solvers called.
include("freeze.jl")
const out=joinpath(base,"study2")
const receipt=joinpath(base,"nose.sha256")
function snapshot()
    files=[joinpath(base,f) for f in ("NOSE.md","NOSE_REVIEW.md","nose.jl","study2.sha256")]
    for (d,_,names) in walkdir(out),n in names
        n in ("cp.txt","polar.txt","point.json","ladson.json","coverage.json") && push!(files,joinpath(d,n))
    end
    @assert count(p->basename(p)=="point.json",files)==51
    @assert count(p->basename(p)=="cp.txt",files)==30
    inputs()*join((digest(p)*" *"*relpath(p,base)*"\n" for p in sort(files)))
end
@assert occursin("Accepted",read(joinpath(base,"NOSE_REVIEW.md"),String))
const data=snapshot()
if ARGS==["register"]
    @assert !ispath(receipt)
    write(receipt,data)
    println("Registered ",digest(receipt))
    exit()
end
@assert data==read(receipt,String) && digest(receipt)==only(ARGS)
include(joinpath(web,"src/server.jl"))
const A=AirfoilWeb
const F=A.SectionFidelity
const X=A.AirfoilXfoilBackend
const old=JSON3.read(read(joinpath(out,"ladson.json")))
const audit=JSON3.read(read(joinpath(out,"coverage.json")))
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
function reread(method,key,a,re,trip)
    dir=joinpath(out,key,method)
    jx=method=="JX0"
    original=only(r for r in old.rows if r.method==method && r.key==key)
    file=JSON3.read(read(joinpath(dir,"point.json")),Dict{String,Any})
    point=file["point"]
    flow=file["flow"]
    @assert flow["mach"]==(method=="XF15" ? .15 : 0.) && flow["trip_upper"]==flow["trip_lower"]==trip &&
        flow["alpha_deg"]==a && flow["reynolds"]==re && flow["ncrit"]==9.
    @assert original.cl==point["cl"] && original.cd==point["cd"] && original.status==point["status"]
    if !jx
        @assert !original.eligible && original.pressure.status=="incomplete"
        cp=point["artifacts"]["cp"]
        polar=point["artifacts"]["polar"]
        @assert !startswith(relpath(realpath(cp),realpath(dir)),"..") && samefile(polar,joinpath(dirname(cp),"polar.txt"))
        trial=only(point["provenance"]["attempts"])
        @assert trial["accepted_converged_polar_entry"] && trial["exit_code"]==0 && isempty(trial["stop_reason"])
        @assert all(point[k]==v for (k,v) in X._polar(polar,a))
        faces=X._cp(cp)
        raw=[parse.(Float64,split(line)) for line in strip.(readlines(cp)) if !isempty(line) && !startswith(line,"#")]
        rebuilt=[[r["x"],r["cp"]] for r in vcat(reverse(faces["upper"]),faces["lower"])]
        @assert length(raw)==240 && raw==rebuilt && raw[length(faces["upper"])][1]==raw[length(faces["upper"])+1][1]
        point["cp"]=faces
    end
    p=F.annotate!(point)
    if jx
        rec=only(q for q in audit if q.method==method && q.key==key)
        @assert (p["station_coverage"]=="covered")==rec.coverage.ok
    end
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
    panels=sum(length(p["cp"][side]) for side in ("upper","lower"))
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
    rows=NamedTuple[]
    for b in refs,m in methods
        r=reread(m,b.key,b.angle,6e6,.05)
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
const report=ladson()
@assert snapshot()==data
const result=joinpath(base,"nose.json")
@assert !ispath(result)
write(result,JSON3.write(report))
println("Common ",length(report.common)," / 15. Report ",digest(result))
for m in methods
    println(m," per grit ",report.scores[m].grit)
    println("peak abs normal difference ",maximum(abs(r.pressure["difference"]) for r in report.rows if r.method==m && r.eligible))
end
