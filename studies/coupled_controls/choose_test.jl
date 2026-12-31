# Synthetic tests of the candidate rule. No solver, no HL1 data.
include("common.jl")
using Test
const DT=(.0071,.02,.0625,.25)
mk(f)=[(;case=c,dt,setting=s,converged=f(c,dt,s)[1],seconds=f(c,dt,s)[2]) for s in SETTINGS
       for (c,dts) in (("dense",DT),("lab",(.0625,.25))) for dt in dts]
const base=first(SETTINGS)
yes(s,d)=true
pickof(rows,st=yes)=choose(rows,st)[1]
@testset "candidate rule" begin
    @test choose(mk((c,d,s)->(true,1.0)),yes)[1:2]==(nothing,"stall not reproduced by Stage A")
    @test pickof(mk((c,d,s)->(c=="lab"||s!=base||d<.03,s[1]==.99&&s[2]==60 ? .5 : 1.)))==(.99,60,1,1)
    @test pickof(mk((c,d,s)->(c=="lab"||s==(.95,30,1,1)||d<.03,1.)))==(.95,30,1,1)              # a larger step wins
    @test pickof(mk((c,d,s)->(c=="lab"||s==(.95,30,1,1)||d<.03,c=="lab"&&s!=base ? 9. : 1.)))==(.95,30,1,1) # Lab cost is reported, no veto
    @test choose(mk((c,d,s)->(c=="dense" ? (s!=base||d<.03) : s==base,1.)),yes)[1:2]==(nothing,"no candidate") # fails where the baseline converges
    @test pickof(mk((c,d,s)->(c=="dense" ? (s!=base||d<.03) : d<.1,c=="dense"&&s==(.9,30,1,1) ? .6 : 1.)))==(.9,30,1,1) # nobody solves Lab 0.25
    @test pickof(mk((c,d,s)->(true,c=="dense"&&s==(.9,30,1,1) ? .6 : 1.)))==(.9,30,1,1)          # same step, 1.67 times faster
    @test pickof(mk((c,d,s)->(true,c=="dense"&&s==(.9,30,1,1) ? .7 : 1.)))===nothing             # same step, only 1.43
    @test choose(mk((c,d,s)->(c=="lab"||d!=.02,1.)),yes)[1:2]==(nothing,"no candidate")          # a gap ends the reach
    @test choose(mk((c,d,s)->(false,1.)),(s,d)->false)[1:2]==(nothing,"no candidate")
    # first solves all converge, but the baseline's later solves fail in a real step: the reviewer's finding 2
    @test pickof(mk((c,d,s)->(true,s==(.99,30,1,1) ? .9 : 1.)),(s,d)->s!=base||d<.03)==(.99,30,1,1)
    # the fastest setting fails its real step, the next one is taken; if all fail at 0.25 the rule steps down
    @test pickof(mk((c,d,s)->(true,s==(.99,30,1,1) ? .9 : s==(.95,30,1,1) ? .95 : 1.)),(s,d)->!(s in (base,(.99,30,1,1)))||d<.03)==(.95,30,1,1)
    @test choose(mk((c,d,s)->(true,s==(.95,30,1,1) ? .9 : 1.)),(s,d)->s==base ? d<.03 : d<.1)[1:2]==((.95,30,1,1),"candidate at step 0.0625, baseline reaches 0.02")
    # what Stage A writes, march.jl and the readers read back
    mktempdir() do dir
        rows=mk((c,d,s)->(c=="lab"||s!=base||d<.03,s[1]==.99&&s[2]==60 ? 1/3 : 1.));steps=[(d,s,s!=base||d<.03) for s in SETTINGS for d in DT]
        open(io->(println(io,"case,dt,au,restart,sweeps,vcycles,control,converged,seconds");for c in (true,false),r in rows
            println(io,join((r.case,r.dt,r.setting...,c,r.converged,c ? r.seconds : 0.0),","));end),joinpath(dir,"probe.csv"),"w")
        open(io->(println(io,"case,dt,au,restart,sweeps,vcycles,linear_ok");foreach(x->println(io,join(("dense",x[1],x[2]...,x[3]),",")),steps)),
            joinpath(dir,"steps.csv"),"w")
        @test choose_from(dir)==choose(rows,(s,d)->s!=base||d<.03) && choose_from(dir)[1]==(.99,60,1,1)
        @test all(s->(save_candidate(dir,s);load_candidate(dir)===s),SETTINGS)
    end
    # nobody goes beyond the baseline and nobody is 1.5 times faster
    @test choose(mk((c,d,s)->(true,1.)),(s,d)->d<.03)[1:2]==(nothing,"no candidate")
end
