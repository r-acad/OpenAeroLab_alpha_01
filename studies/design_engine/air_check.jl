using SHA, JSON3, Printf
include("../../apps/design_studio/engine.jl")
const S=Studio
const refdata=joinpath(S.WEB,"data/references/naca0012_ladson.dat")
const source=bytes2hex(sha256(read(refdata)))
@assert source=="78cd2f6aa4968e80f44cbf6c96f699bd9c6e45681d958ec528a10cf72ed23357"
function taps()
    rows=NamedTuple[]
    grit=0
    for s in strip.(readlines(refdata))
        m=match(r"^zone,\s*t=\"(\d+) grit\"",s)
        if !isnothing(m)
            grit=parse(Int,m[1])
        elseif grit!=0 && !isempty(s)
            angle,cl,cd=parse.(Float64,split(s))
            @assert grit in (80,120,180) && isfinite(angle+cl+cd) && cd>0
            0<angle<=10.5 && .1<=cl<=1.1 && push!(rows,(;grit,angle,cl,cd))
        end
    end
    rows
end
function testpoint(b)
    request=merge(S.PRESET,(;kind="Air",mode="Design",section="naca",naca="0012",
        rho=1.225,speed=30.,nu=15.,chord=3000.,cl=b.cl,dc=0.,trip=.05))
    d=Base.invokelatest(S.design,request)
    c=only(d.candidates)
    r=only(c.rows)
    @assert r.re≈6e6 && r.target==b.cl
    if !r.eligible
        println("Unqualified ",b," ",r.reason)
        return (;b...,ok=false,r.reason,r.attempts)
    end
    da=r.alpha-b.angle
    error=100(r.worstcd/b.cd-1)
    @printf("%3d  CL %.5f angle %.3f predicted %.4f delta %+.4f deg CD %.6f predicted %.6f delta %+.3f%%\n",
        b.grit,b.cl,b.angle,r.alpha,da,b.cd,r.worstcd,error)
    (;b...,ok=true,r.reason,r.attempts,alpha=r.alpha,predicted=r.worstcd,da,error)
end
function summarise(rows,label)
    good=filter(r->r.ok,rows)
    n=length(good)
    print(label," eligible ",n,"/",length(rows))
    if n==0
        println(" · no comparison")
        return (;label,n,total=length(rows))
    end
    meanangle=sum(abs(r.da) for r in good)/n
    meandrag=sum(abs(r.error) for r in good)/n
    maxdrag=maximum(abs(r.error) for r in good)
    @printf("  mean |angle difference| %.5f degrees, mean |drag error| %.3f%%, maximum %.3f%%\n",meanangle,meandrag,maxdrag)
    (;label,n,total=length(rows),meanangle,meandrag,maxdrag)
end
function main()
    out=joinpath(@__DIR__,"air_check.json")
    @assert !isfile(out)
    rows=NamedTuple[]
    for b in taps()
        push!(rows,testpoint(b))
        flush(stdout)
    end
    stats=[summarise(rows,"All");[summarise(filter(r->r.grit==g,rows),"$g grit") for g in (80,120,180)]]
    write(out,JSON3.write((;source,method="Studio Design, NACA 0012, M=0, Re=6e6, trip=.05, Ncrit=9",rows,stats)))
end
main()
