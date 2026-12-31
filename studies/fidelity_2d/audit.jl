# Read retained point records only. No solves, edits to evidence or new exclusions.
using JSON3, Printf, SHA
base=@__DIR__
dir=joinpath(base,only(ARGS))
getjson(name)=JSON3.read(read(joinpath(dir,name)))
air=getjson("ladson.json")
hydro=getjson("replay.json")
rae=getjson("rae.json")
good(x)=x isa Real && !(x isa Bool) && isfinite(x)
function station(s)
    n=length(s.x)
    if n<2 || n!=length(s.ue) || !all(good,s.x) || !all(good,s.ue)
        return (;n,ok=false,cp=nothing)
    end
    x=sort(collect(s.x))
    dx=diff(x)
    cp=minimum(u->1-u^2,s.ue)
    ok=n>=8 && -.1<=first(x)<=.02 && .98<=last(x)<=1.1 &&
        minimum(dx)>0 && maximum(dx)<=.1 && isfinite(cp)
    (;n,ok,cp,x0=first(x),x1=last(x),gap=maximum(dx),smallest=minimum(dx))
end
function audit(r)
    p=getjson(joinpath(r.key,r.method,"point.json")).point
    cp=p.cp
    panels=length(cp.upper)+length(cp.lower)
    jx=r.method=="JX0"
    nodes=panels-Int(!jx && panels>0)
    @assert r.pressure.status==p.pressure_check.status && r.cl==p.cl && r.cd==p.cd
    if r.eligible && !jx
        @assert nodes==240
    end
    bl=get(p,:boundary_layer,nothing)
    coverage=nothing
    if jx && !isnothing(bl)
        up=station(bl.upper)
        lo=station(bl.lower)
        match=good(up.cp) && good(lo.cp) && good(r.station) && abs(min(up.cp,lo.cp)-r.station)<=1e-12
        coverage=(;up,lo,match,ok=up.ok && lo.ok && match)
    end
    if !r.eligible || r.transition!="within" || r.pressure.status!="consistent" || jx && (isnothing(coverage) || !coverage.ok)
        println(r.key," ",r.method," usable=",r.eligible," xtr=",r.top,"/",r.bottom," cp=",r.pressure.status," stations=",coverage)
    end
    (;r.method,r.key,r.eligible,nodes,coverage)
end
@assert length(air.rows)==45 && length(hydro)==6 && length(air.scores)==3
allrows=map(audit,vcat(collect(air.rows),collect(hydro)))
for m in ("JX0","XF0","XF15")
    g=filter(r->r.method==m,air.rows)
    println(m," ",air.scores[Symbol(m)])
    println("nodes ",unique([a.nodes for a in allrows if a.method==m])," max abs pressure-load difference ",
        maximum((abs(r.pressure.difference) for r in g if haskey(r.pressure,:difference));init=0.))
end
for g in (allrows[1:45],allrows[46:end])
    j=filter(r->r.method=="JX0",g)
    println("Native stations passed ",count(r->!isnothing(r.coverage)&&r.coverage.ok,j),"/",length(j),
        " minima match ",count(r->!isnothing(r.coverage)&&r.coverage.match,j))
end
for r in hydro
    println(r.key," parity=",r.parity," usable=",r.eligible," lift=",r.cl," target=",r.target,
        " station=",r.station," panel=",get(r.pressure,:minimum,nothing)," margin=",r.margin," W=",r.archive," ",r.decision," vs ",r.original)
end
for r in rae
    println("RAE ",r.case," ",r.info.status," normal error=",get(r.info,:difference,nothing)," measured coverage=",r.covered," MAE=",r.mae," peak=",r.peak)
end
@assert !isfile(joinpath(dir,"coverage.json"))
write(joinpath(dir,"coverage.json"),JSON3.write(allrows))
for name in ("ladson.json","replay.json","rae.json","coverage.json")
    println(name," ",bytes2hex(sha256(read(joinpath(dir,name)))))
end
