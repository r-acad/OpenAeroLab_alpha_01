# Fresh JXfoil diagnostic against pinned data. No updates to W, B, C or SF1.
include("../../apps/design_studio/engine.jl")
using .Studio, JSON3, Printf
const S=Studio
function compare(ref)
    f=S.D.geometry((;section="p$(ref.id)",flap=0.),(;)).f
    w=only(filter(r->r.pitch==0,ref.samples))
    p=(;ref.target,ref.re,trip=.01,water=true,minx=0.,shallow=ref.sigma,sigma=ref.sigma,band=.01,q=1.,c=1.)
    matched=S.analyse(f,p,"Explore")
    fixed=try
        r=S.JX.solve_coupled_case_viscal(f,w.angle;reynolds=ref.re,xtr_top=.01,xtr_bot=.01,mach=0.,ncrit=9.)
        v=S.solution(r,p;angle=w.angle)
        (;ok=true,v...,attempt=S.trace(r),margin=v.cp+ref.sigma,loadError=r.cl-ref.target)
    catch e
        e isa InterruptException && rethrow()
        (;ok=false,reason=S.error_text(e))
    end
    samples=map(ref.samples) do b
        lift=abs(b.cl-ref.target)<=.01ref.target
        flag=b.margin>.01 ? "Clear" : b.margin < -.01 ? "Below band" : "Sensitive"
        (;pitch=b.pitch,angle=b.angle,cl=b.cl,cd=b.cd,margin=b.margin,cp=b.cp,side=b.side,x=b.x,
            lift,flag,eligible=lift && flag=="Clear")
    end
    usable=matched.ok && fixed.ok
    model=usable ? fixed.margin-w.margin : nothing
    trim=usable ? matched.margin-fixed.margin : nothing
    delta=usable ? matched.margin-w.margin : nothing
    reproduce=matched.ok && abs(matched.margin-ref.jxMargin)<=.000051
    if usable
        @assert isapprox(model+trim,delta;atol=1e-12)
        @printf("P%d W %+.6f  same angle %+.6f (lift error %+.6f) matched %+.6f  same angle gap %+.6f trim %+.6f total %+.6f  reproduced %s  eligible %d/5\n",
            ref.id,w.margin,fixed.margin,fixed.loadError,matched.margin,model,trim,delta,reproduce,count(b->b.eligible,samples))
    else
        println("P",ref.id," incomplete ",get(matched,:reason,"")," ",get(fixed,:reason,""))
    end
    flush(stdout)
    (;id=ref.id,ref.re,ref.target,ref.sigma,ref.flap,archive=w.margin,matched,fixed,model,trim,delta,samples,reproduce,
       nominalPass=w.margin>.01,consistent=usable && abs(delta)<=.01)
end
function build_ac()
    points=compare.(S.D.SECTIONS)
    @assert length(points)==6 && sum(length(p.samples) for p in points)==30
    rows=[r for p in points for r in p.samples]
    println("30 B samples. clear ",count(r->r.flag=="Clear",rows),", sensitive ",count(r->r.flag=="Sensitive",rows),
        ", below ",count(r->r.flag=="Below band",rows),", at load ",count(r->r.lift,rows),", both ",count(r->r.eligible,rows))
    out=joinpath(@__DIR__,only(ARGS)*".json")
    @assert !isfile(out) && occursin(r"^ac75[a-z0-9]+$",only(ARGS))
    write(out,JSON3.write((;library=S.D.LIBSHA,points)))
end
build_ac()
