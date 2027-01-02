using Test, JSON3
include(joinpath(@__DIR__,"../../apps/airfoil_web/src/server.jl"))
const S=AirfoilWeb.SectionDesign
const water=merge(S.loads_at(S.EXAMPLE,only(S.EXAMPLE.cases),36.),(;trip=.01,water=true,minx=0.,band=.01))
function trial(;ok=true,plateau=false,cd=.006,cp=-.2,cl=water.target,re=water.re)
    s=(xc=[.01,.5,1.],ue=[sqrt(1-cp),1.,.8])
    (;provenance=(;converged=ok,status=ok ? :converged : :cl_not_reached,
        selection=plateau ? :accepted_plateau_state : :exact,iterations=10,selected_residual=.00002,failure_message=""),
        cl,alpha_deg=1.,reynolds=re,cd,cm_c4=-.06,top_xtr=.01,bot_xtr=.01,upper=s,lower=s,ncrit=9.)
end
same(f,p,a)=merge(trial(),(;alpha_deg=a))                     # finer panels change nothing
screen(fn,mode="Design";panels=same)=S.analyse(nothing,water,mode;initial=.5,solver=(f,p,a)->fn(a),panels)
@testset "Recovery, original failures, stability, evidence" begin
    good=screen(a->trial(),"Verify")
    @test good.eligible && length(good.attempts)==3 && good.quality=="Indicative"
    @test !screen(a->trial(cd=a==.5 ? .006 : .0065)).eligible
    @test !screen(a->trial(cp=-water.shallow)).eligible
    @test !screen(a->trial(plateau=true)).eligible
    @test !screen(a->trial(cl=.123)).ok
    @test !screen(a->trial(re=123.)).ok
    @test !screen(a->trial(cd=NaN)).ok
    @test length(screen(a->error("no retry")).attempts)==1
    bad=screen(a->trial(ok=false))
    @test !bad.ok && length(bad.attempts)==2
    for badfield in ((;selected_residual=NaN),(;selection=:rejected_implausible_branch),
                     (;selection=:rejected_unverified_branch),(;status=:unknown))
        invalid=trial(ok=false)
        refused=screen(a->a==.5 ? merge(invalid,(;provenance=merge(invalid.provenance,badfield))) : trial())
        @test !refused.ok && length(refused.attempts)==1
    end
    @test !screen(a->merge(trial(),(;top_xtr=1.1))).ok
    retry=screen(a->trial(ok=a!=0),"Verify")
    @test retry.recovered && retry.eligible && retry.evidence=="Recovered"
    @test [a.seed for a in retry.attempts]==[.5,1.,0.,1.5]
    @test !JSON3.read(JSON3.write(retry)).attempts[3].converged
    @test S.decision((cp=0.,),merge(water,(shallow=.01,)))=="Sensitive"
    @test S.decision((cp=0.,),merge(water,(shallow=-.01,)))=="Sensitive"
end
@testset "Change of angle" begin
    # The angle that gives the lift is 1 degree. `low(angle)` is the lowest pressure there; `lift(angle)` the lift.
    line(a)=water.target+.1*(a-1)
    held(low;fail=a->false,lift=line,plateau=a->false)=(f,p,a,start)->(fail(a) && isnothing(start) || fail(a)===:always) ?
        merge(trial(ok=false),(;alpha_deg=a)) : merge(trial(cp=low(a),cl=lift(a),plateau=plateau(a)),(;alpha_deg=a))
    run(fixed;cp=-.2,mode="Design",change=.5)=S.analyse(nothing,merge(water,(;change)),mode;initial=.5,solver=(f,p,a)->trial(;cp),fixed,
        panels=(f,p,a)->a==1 ? merge(trial(;cp),(;alpha_deg=a)) : fixed(f,p,a,true))     # finer panels change nothing here
    limit=-water.shallow
    calm=run(held(a->-.2-.05*abs(a-1)))
    @test calm.eligible && calm.reason=="Clear" && calm.room==[(angle=.5,least=true),(angle=.5,least=true)]
    @test [e.change for e in calm.angles]==[-.5,.5] && [e.alpha for e in calm.angles]==[.5,1.5]
    @test calm.margin≈water.shallow-.225 && calm.steadymargin≈water.shallow-.2 && calm.cd==.006
    steep=run(held(a->a>1 ? limit-.09 : -.2))
    @test !steep.eligible && steep.reason=="Below band at +0.5°" && steep.margin≈-.09
    @test steep.quality=="Indicative" && steep.room[1].least && !steep.room[2].least
    @test steep.room[2].angle≈.5*(steep.steadymargin-water.band)/(steep.steadymargin+.09)
    both=run(held(a->limit-.09))
    @test both.reason=="Below band at -0.5°, Below band at +0.5°"
    near=run(held(a->a>1 ? limit : -.2))
    @test near.reason=="Sensitive at +0.5°" && near.quality=="Uncertain"
    missed=run(held(a->-.2);cp=limit-.05)                    # the required angle itself fails: it is named first, with no room
    @test missed.reason=="Below band" && all(r->r==(angle=0.,least=false),missed.room)
    # Steps of at most half a degree: a limit inside the range counts although the end looks clear.
    inside=run(held(a->1.9<a<2.1 ? limit-.09 : -.2);change=1.5)
    @test [e.change for e in inside.angles]==[-1.5,-1.,-.5,.5,1.,1.5]
    @test inside.reason=="Below band at +1.0°" && inside.margin≈-.09 && .5<inside.room[2].angle<1
    @test [e.change for e in run(held(a->-.2);change=.7).angles]==[-.7,-.35,.35,.7]
    # Past the maximum lift the suction peak collapses: a high pressure there proves nothing.
    stalled=run(held(a->a>1 ? -.05 : -.2;lift=a->a>1.6 ? .5water.target : line(a));change=1.)
    @test !stalled.eligible && stalled.reason=="Stalled at +1.0°" && stalled.quality=="Uncertain" && isnothing(stalled.margin)
    @test stalled.room==[(angle=1.,least=true),(angle=.5,least=true)]
    post=run(held(a->-.2;lift=a->2water.target-line(a)))      # the required point itself is past the maximum lift
    @test post.reason=="Stalled at -0.5°, Stalled at +0.5°"
    creep=run(held(a->a>1 ? -.1 : -.2;lift=a->a>1 ? water.target+.005 : line(a)))     # the lift hardly rises any more
    @test creep.reason=="Stalled at +0.5°" && isnothing(creep.margin)
    @test run(held(a->-.2;lift=a->water.target+.012*(a-1)/.5)).eligible                 # a fifth of the thin-section slope is 0.011 for 0.5 degree
    hump=run(held(a->-.2;lift=a->a>1.6 ? line(1.4) : line(a));change=1.)               # still above the required lift, but falling
    @test hump.reason=="Stalled at +1.0°"
    flat=run(held(a->-.2;plateau=a->a>1))
    @test !flat.eligible && flat.reason=="Native plateau at +0.5°" && flat.quality=="Uncertain"
    @test isnothing(flat.margin) && flat.room[2]==(angle=0.,least=true)
    worst=run(held(a->a>1.6 ? limit-.3 : a>1 ? limit : -.2);change=1.)
    @test worst.reason=="Below band at +1.0°" && worst.margin≈-.3 && worst.quality=="Indicative"
    again=run(held(a->-.2;fail=a->a>1))                      # the second try, from the required point, succeeds
    @test again.eligible && [t.start for t in again.angles[2].tries]==["Own","Required point"]
    @test !again.angles[2].tries[1].converged && again.angles[2].tries[2].converged && length(again.angles[1].tries)==1
    lost=run(held(a->-.2;fail=a->a>1 ? :always : false))
    @test lost.ok && !lost.eligible && lost.reason=="No solution at +0.5°" && isnothing(lost.margin)
    @test lost.room[2]==(angle=0.,least=true) && all(t->haskey(t,:error),lost.angles[2].tries)
    @test !JSON3.read(JSON3.write(lost)).angles[2].solved
    worse=run(held(a->-.2;fail=a->a>1 ? :always : false);cp=limit-.05)
    @test worse.reason=="Below band" && worse.margin≈-.05     # a margin known to fail is not hidden by a missing one
    from=Any[]                                                # the second try starts from the first accepted solution
    S.analyse(nothing,merge(water,(;change=.5)),"Verify";initial=.5,solver=(f,p,a)->merge(trial(),(;tag=a)),panels=same,
        fixed=(f,p,a,start)->(push!(from,start); trial(ok=false)))
    @test isnothing(from[1]) && from[2].tag==.5 && isnothing(from[3]) && from[4].tag==.5
    # Stop is looked at before every solve, repeated starts and second tries included, and ends the search.
    n=Ref(0); solves=Ref(0); at=Ref(0)
    counted(g)=(a...)->(solves[]+=1; g(a...))
    stop()=(n[]+=1)==at[] && throw(ArgumentError("Search stopped."))
    lame(f,p,a,start)=start===nothing ? merge(trial(),(;provenance=merge(trial().provenance,(;converged=false)))) : held(a->-.2)(f,p,a,start)
    whole(fixed)=(n[]=0; solves[]=0; S.analyse(nothing,merge(water,(;change=1.)),"Verify";initial=.5,solver=counted((f,p,a)->trial()),fixed=counted(fixed),panels=counted(same),tick=stop))
    whole(lame); @test n[]==solves[]==12                                                # 3 starts, 4 angles with two tries each, 1 with finer panels
    for k in 1:12
        at[]=k; @test_throws ArgumentError whole(lame)
        @test solves[]==k-1
    end
    at[]=0
    # The lift steps back where the stagnation point passes a trip, and rises again: no stall. The same step and no rise after it: a stall.
    step(back)=a->a<1. ? line(a) : line(a)-(a<1.4 || back ? .02 : .005)-(back ? line(a)-line(1.) : 0.)
    small(back)=run(held(a->-.2;lift=step(back));change=.1)
    @test small(false).eligible && small(true).reason=="Stalled at +0.1°"
    @test isempty(screen(a->trial()).angles) && screen(a->trial()).margin≈water.shallow-.2
    air=merge(water,(;water=false,change=.5))
    @test isempty(S.analyse(nothing,air,"Explore";initial=.5,solver=(f,p,a)->trial()).angles)
end
@testset "Change of angle in the solver" begin
    f=S.source(merge(S.PRESET,(;naca="2412"))).f
    p=merge(water,(;change=.5))
    r=S.analyse(f,p,"Explore")
    @test r.ok && [e.solved for e in r.angles]==[true,true]
    up=S.JX.solve_coupled_case_viscal(f,r.alpha+.5;reynolds=p.re,xtr_top=p.trip,xtr_bot=p.trip,ncrit=9.,mach=0.)
    free=S.JX.solve_coupled_case_viscal(f,r.alpha+.5;reynolds=p.re,xtr_top=1.,xtr_bot=1.,ncrit=9.,mach=0.)
    @test r.angles[2].cl==up.cl && r.angles[2].cd==up.cd && r.angles[1].cl<r.cl<r.angles[2].cl
    @test up.cd!=free.cd
    held=S.at_angle(f,p,r.alpha+.5,up)                                 # a start from a solution does not change the answer (the solver checks it itself)
    @test held.provenance.converged && isapprox(held.cl,up.cl;rtol=1e-4) && isapprox(held.cd,up.cd;rtol=1e-3)
end
@testset "Panels" begin
    moved(by)=screen(a->trial();panels=(f,p,a)->merge(trial(cl=(1+by)*water.target),(;alpha_deg=a)))
    @test moved(.01).eligible && moved(.01).panel≈.01 && moved(.01).panelmargin≈water.shallow-.2
    for by in (.03,-.03)
        r=moved(by)
        @test !r.eligible && r.reason=="Lift depends on the panels" && r.quality=="Uncertain" && r.panel≈by
    end
    for bad in (trial(ok=false),trial(plateau=true))                                    # neither confirms anything
        none=screen(a->trial();panels=(f,p,a)->merge(bad,(;alpha_deg=a)))
        @test !none.eligible && none.reason=="No solution with finer panels" && isnothing(none.panel) && none.quality=="Uncertain"
    end
    failing=screen(a->trial(cp=-water.shallow-.05);panels=(f,p,a)->trial(ok=false))      # the more important reason stays
    @test failing.reason=="Below band" && failing.margin≈-.05
    # The pressure with finer panels, at the angle of the lift (1 degree) and at the one with the lowest margin (1.5 degrees).
    asked=Float64[]; limit=-water.shallow
    deep(low)=S.analyse(nothing,merge(water,(;change=.5)),"Explore";initial=.5,solver=(f,p,a)->trial(),
        fixed=(f,p,a,s)->merge(trial(cp=a>1 ? -.25 : -.2,cl=water.target+.1*(a-1)),(;alpha_deg=a)),
        panels=(f,p,a)->(push!(asked,a);merge(trial(cp=low(a),cl=water.target+.1*(a-1)),(;alpha_deg=a))))
    @test deep(a->-.25).eligible && asked==[1.,1.5]
    @test deep(a->a>1 ? limit-.05 : -.2).reason=="Below band with finer panels" && deep(a->a>1 ? limit-.05 : -.2).panelmargin≈-.05
    @test deep(a->a>1 ? -.2 : limit-.05).reason=="Below band with finer panels"
    @test deep(a->a>1 ? limit+.005 : -.2).reason=="Sensitive with finer panels"
    # Both sides are looked at: the pressure is lowest at +0.5 degrees, but fails with finer panels at -0.5.
    asked2=Float64[]
    two(low;cl=a->water.target+.1*(a-1),bad=a->false)=S.analyse(nothing,merge(water,(;change=.5)),"Explore";initial=.5,solver=(f,p,a)->trial(),
        fixed=(f,p,a,s)->merge(trial(cp=a>1 ? -.25 : -.24,cl=water.target+.1*(a-1)),(;alpha_deg=a)),
        panels=(f,p,a)->(push!(asked2,a);merge(trial(ok=!bad(a),cp=low(a),cl=cl(a)),(;alpha_deg=a))))
    @test two(a->-.2).eligible && sort(asked2)==[.5,1.,1.5]
    @test two(a->a<1 ? limit-.05 : -.2).reason=="Below band with finer panels"
    @test two(a->-.2;cl=a->(water.target+.1*(a-1))*(a>1 ? .8 : 1.)).reason=="Lift depends on the panels"            # the lift at the other angles counts too
    @test two(a->-.2;cl=a->(water.target+.1*(a-1))*(a>1 ? .8 : 1.)).panel≈-.2
    hidden=two(a->a==1 ? limit-.1 : -.2;bad=a->a>1)                                       # a known failure is not hidden by a missing solution
    @test hidden.reason=="Below band with finer panels" && hidden.panelmargin≈-.1
    @test two(a->-.2;bad=a->a>1).reason=="No solution with finer panels" && isnothing(two(a->-.2;bad=a->a>1).panelmargin)
    # A failure that the finer panels confirm is well established; one they contradict is not.
    both(coarse,finer)=screen(a->trial(cp=limit+coarse);panels=(f,p,a)->merge(trial(cp=limit+finer),(;alpha_deg=a)))
    @test both(-.05,-.06).reason=="Below band" && both(-.05,-.06).quality=="Indicative"
    @test both(-.05,.05).reason=="Below band" && both(-.05,.05).quality=="Uncertain"
    n=Ref(0); solves=Ref(0); stop()=(n[]+=1)==4 && throw(ArgumentError("Search stopped."))
    @test_throws ArgumentError S.analyse(nothing,merge(water,(;change=.5)),"Explore";initial=.5,solver=(f,p,a)->trial(),
        fixed=(f,p,a,s)->merge(trial(cl=water.target+.1*(a-1)),(;alpha_deg=a)),panels=(f,p,a)->(solves[]+=1;same(f,p,a)),tick=stop)
    @test solves[]==0                                                                    # Stop is looked at before them too
    free=S.analyse(nothing,merge(water,(;water=false)),"Explore";initial=.5,solver=(f,p,a)->trial(),panels=same)
    @test isnothing(free.panelmargin) && free.panel==0
    late=S.analyse(nothing,merge(water,(;water=false,minx=.45)),"Explore";initial=.5,solver=(f,p,a)->merge(trial(),(;top_xtr=.5,bot_xtr=.5)),
        panels=(f,p,a)->merge(trial(),(;alpha_deg=a,top_xtr=.44,bot_xtr=.44)))                # in air only the lift is compared
    @test late.eligible && late.quality=="Indicative"
    f=S.source(merge(S.PRESET,(;naca="2412"))).f                                         # an ordinary section, real solver
    @test abs(S.analyse(f,water,"Explore").panel)<.003
    count_nodes(r)=length(r.upper.xc)+length(r.lower.xc)
    @test count_nodes(S.finer(f,water,2.))>1.4*count_nodes(S.at_angle(f,water,2.,nothing))
end
@testset "Sailing conditions" begin
    x=S.PRESET
    one=only(x.cases)
    sail(c...;o...)=merge(x,(;cases=[merge(one,v) for v in c],o...))
    # The lift per metre is the load over the span, times how much the section carries over the mean.
    @test all(p->p.lift==11.,S.conditions(x))
    p=S.loads_at(merge(x,(;span=2.5,loading=1.2,chord=500.)),(speed=40.,load=30.,depth=2.,flap=0.),40.)
    q=.5*1025*(40*1852/3600)^2
    @test p.lift≈14.4 && p.target≈14400/(q*.5) && p.re≈40*1852/3600*.5/1.05e-6
    @test p.sigma≈(1000*(101.325-2.34)+1025*9.80665*2)/q && p.sigma-p.shallow≈1025*9.80665*.3/q
    # Every condition is solved at its own speed, load, depth and flap angle, at each end of the speed range.
    y=S.inputs(JSON3.read(JSON3.write(sail((;speed=30.),(;speed=40.,load=30.,depth=2.,flap=-3.);variation=1.))))
    @test [(p.case,p.kn,p.load,p.depth,p.flap) for p in S.conditions(y)]==
        [(1,29.,22.,1.2,0.),(1,30.,22.,1.2,0.),(1,31.,22.,1.2,0.),(2,39.,30.,2.,-3.),(2,40.,30.,2.,-3.),(2,41.,30.,2.,-3.)]
    seen=Any[]
    solve(f,p,m;tick)=(push!(seen,(f,p)); (;p...,ok=true,eligible=true,drag=p.v,reason="Clear",quality="Indicative",margin=.02))
    c=S.design(merge(y,(;flaprange=2.));solve).candidates
    @test [v.flap for v in c]==[0.,-2.,2.] && [unique(r.flap for r in v.rows) for v in c]==[[0.,-3.],[-2.,-5.],[2.,-1.]]
    base=S.source(y).f
    @test [seen[k][1].y for k in (1,4)]==[S.shape(base,(thick=100.,camber=100.,flap),0.).foil.y for flap in (0.,-3.)]
    # The flap is the Lab's control surface, node by node; without a flap the section keeps its own nodes.
    for flap in (-3.,2.)
        a,b=AirfoilWeb.ControlSurface.outline(base,Dict{String,Any}("hinge"=>.75,"angle_deg"=>flap,"height"=>.5))
        s=S.shape(base,(thick=100.,camber=100.,flap),0.)
        @test s.foil.x==a && s.foil.y==b && s.profile.x==a && length(a)>400
    end
    @test S.shape(base,(thick=100.,camber=100.,flap=0.),0.).foil.x==base.x
    @test [s.flap for s in c[2].shapes]==[-2.,-5.] && allunique(s.id for s in c[2].shapes) && all(r->r.id==only(s.id for s in c[2].shapes if s.flap==r.flap),c[2].rows)
    @test c[1].worst≈41*S.KNOT && c[1].average≈35*S.KNOT
    @test S.export_shape(y,1,"dat",2)!=S.export_shape(y,1,"dat",1)==S.export_shape(y,1,"dat")==S.export_shape(sail((;)),1,"dat")
    @test_throws "Select a condition" S.export_shape(y,1,"dat",3)
    # What the page shows before a run.
    shown=S.evaluate("preview",y)
    @test shown.flap==0 && [d.case for d in shown.demand]==[1,1,1,2,2,2] && shown.demand[4].limit≈.01-S.conditions(y)[4].shallow
    @test isempty(S.evaluate("preview",merge(x,(;kind="Air",rho=1.225,nu=15.,trip=.05))).demand)
    # A wrong entry names its condition.
    for (v,text) in (((;speed=0.),"Condition 2: enter speed"),((;load=nothing),"Condition 2: enter load"),((;depth=-1.),"Condition 2: enter depth"),
                     ((;flap=13.),"Condition 2: enter flap"),((;speed=2.),"Condition 2: the speed must exceed"),
                     ((;speed=10.,load=60.),"Condition 2 needs a lift coefficient of"))
        @test_throws text S.inputs(sail((;),v))
    end
    @test_throws "Keep flap angles" S.inputs(sail((;flap=11.);flaprange=2.))
    for list in ([],fill(one,S.MOST_CASES+1),nothing,[3])
        @test_throws ArgumentError S.inputs(merge(x,(;cases=list)))
    end
    @test_throws ArgumentError S.inputs(merge(x,(;span=0.)))
    # Two conditions in the solver itself: the one that asks for more lift stands at a larger angle.
    r=only(S.design(sail((;),(;load=30.);variation=0.,anglechange=0.)).candidates).rows
    @test all(v->v.ok && abs(v.cl-v.target)<1e-3,r) && r[2].target≈r[1].target*30/22 && r[2].alpha>r[1].alpha
end
@testset "Final 40 diagnostics" begin
    rows=[(;step=i,mass=.001,six=ones(6),cl=.5,cd=.01,cp=-.8) for i in [1;2:2:80;81]]
    test(r=rows,final=last(rows);native=true)=S.history(r,final;steps=81,native)
    @test test().qualified && test().missing==[:cm,:alpha]
    @test !test(rows[1:39]).qualified && !test(rows[2:end]).qualified
    @test !test(;native=false).qualified
    for v in ((;mass=.0011),(;cl=.506),(;cd=.01021),(;cp=-.811),(;six=[1.,1.,1.,1.,NaN,1.]))
        @test !test(rows,merge(last(rows),v)).qualified
    end
    rows[24]=merge(rows[24],(;cl=.48))
    @test !test().qualified
end

@testset "Public design choices and strict eligibility" begin
    x=S.PRESET
    dummy(f,p,m;tick)=(;ok=true,eligible=true,drag=p.v,reason="Clear",quality="Indicative",margin=.02)
    @test S.inputs(JSON3.read(JSON3.write(x)))==x
    @test_throws ArgumentError S.inputs(merge(x,(;section="unknown")))
    one=only(x.cases)
    sail(c...)=merge(x,(;cases=[merge(one,v) for v in c]))
    @test_throws "Condition 2: the depth variation" S.inputs(merge(sail((;),(;depth=.2)),(;heave=.4)))
    @test S.conditions(x)[2].v≈18.52
    @test x.anglechange==.5 && all(p->p.change==.5,S.conditions(x))
    @test_throws ArgumentError S.inputs(merge(x,(;anglechange=-.1)))
    @test_throws ArgumentError S.inputs(merge(x,(;anglechange=6.)))
    a=merge(x,(;kind="Air",rho=1.225,speed=30.,nu=15.,trip=.05,cl=.45))
    @test S.conditions(S.inputs(a))[2].re≈900000
    @test_throws ArgumentError S.inputs(merge(a,(;kind="Laminar")))
    @test_throws ArgumentError S.inputs(merge(a,(;dc=.5)))
    @test !only(S.design(merge(x,(;minth=11.9,manufacture=3.));solve=dummy).candidates).eligible
    study=S.design(merge(x,(;sizechange=4.,camber=10.,flaprange=2.,manufacture=1.));solve=dummy)
    @test length(study.candidates)==27 && all(c->length(c.rows)==9,study.candidates)
    @test study.candidates[1].thick==100 && study.candidates[1].flap==0
    open_end(f,p,m;tick)=merge(dummy(f,p,m;tick),(;eligible=false,margin=nothing,reason="No solution at +0.5°"))
    @test isnothing(only(S.design(x;solve=open_end).candidates).clearance)
    partly(low)=(f,p,m;tick)->p.kn==34. ? open_end(f,p,m;tick) : merge(dummy(f,p,m;tick),(;margin=p.kn==38. ? low : .02))
    @test only(S.design(x;solve=partly(-.1)).candidates).clearance==-.1 && isnothing(only(S.design(x;solve=partly(.015)).candidates).clearance)
    lost(f,p,m;tick)=p.kn==36. ? (;ok=false,eligible=false,reason="Missing",quality="Invalid") : dummy(f,p,m;tick)
    @test only(S.design(x;solve=lost).candidates).group=="Excluded"
    @test [r.group for r in S.rank([(;worst=w,eligible=w>=1.) for w in (.8,1.,1.02,1.021)])]==
        ["Excluded","Shortlist","Shortlist","Eligible"]
    raw=S.export_shape(a,1,"dat")
    @test only(S.design(merge(a,(section="dat",dat=raw));solve=dummy).candidates).eligible
    @test occursin("END-ISO-10303-21",S.export_shape(a,1,"step"))
    @test_throws ArgumentError S.export_shape(a,2,"step")
    @test isnothing(S.load_catalog(joinpath(@__DIR__,"no-catalog")))
end
