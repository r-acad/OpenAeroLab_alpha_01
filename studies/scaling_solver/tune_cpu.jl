# The SIMPLEC factor on the processor, on the test suite's small cases: whole runs with and without it, after a warm-up.
#   tune_cpu.jl <repo> <sharp|blunt|flap> <factor,t<factor>,...>   (t: tuned, from that factor)
const F0=joinpath(ARGS[1],"tools","tests","pbcav_steady_march.jl");s=replace(read(F0,String),"\r\n"=>"\n")
cut(a,b)=(i=first(findfirst(a,s));j=first(findnext(b,s,i));s[i:prevind(s,j)])
include_string(Main,s[1:prevind(s,first(findfirst("@testset \"the steady mode\" begin",s)))],F0);include_string(Main,cut("function blunt_case(","@testset \"a blunt trailing edge and a flap\""),F0)
using Printf
Base.include(P,joinpath(@__DIR__,"au_tuner.jl"))
# the steady march from its own source with the tuner (TUNE[]: on or off; FACTORS: the factor of every accepted step)
const TUNE=Ref(false);const FACTORS=Float64[]
let s=replace(read(joinpath(ARGS[1],"solvers","pbcav_s1030","src","pbcav","steady_march.jl"),String),"\r\n"=>"\n"),i=first(findfirst("function _freeair_steady!(",s)),j=last(findnext("\nend\n",s,i)),f=s[i:j]
    @eval P const _TUNE=$(TUNE);@eval P const _FACTORS=$(FACTORS);@eval P const _LAST=Ref((0,0.0,0.0))
    for (a,b) in ("    while length(recs) < max_steps\n"=>"    tuner = FactorTuner(base.cpl_au)\n    while length(recs) < max_steps\n","cs = with_config(base; limiter..., "=>"cs = with_config(base; limiter..., cpl_au=_TUNE[] ? tuned_factor(tuner) : base.cpl_au, ",
        "        if !acc\n            ledger.rejections"=>"        if !acc\n            tune_failed!(tuner)\n            ledger.rejections","        else\n            mixed && (nmix = 0)"=>"        else\n            push!(_FACTORS, cs.cpl_au); tune!(tuner, _LAST[]...)\n            mixed && (nmix = 0)")
        count(a,f)==1 || error("the march has changed: "*a);f=replace(f,a=>b)
    end
    include_string(P,f,"_freeair_steady! with a tuned factor")
    @eval P function cpl_fgmres!(cw::CoupledWork,w,m::PBMesh,bc,cfg);r=_cpl_fgmres!(cw,w,m,bc,cfg,cpl_apply!,cpl_precond!,cpl_dot);_LAST[]=(r.iters,r.r0,r.rest);r;end
end
new(kind)=kind=="sharp" ? case(;drop=0) : blunt_case(;baffle=kind=="flap" ? "gurney:side=lower,h=0.02" : "")
for v in split(ARGS[3],',')
    TUNE[]=startswith(v,'t');empty!(FACTORS);a=parse(Float64,strip(v,'t'))
    c=new(ARGS[2]);t=time();r=steady((;c...,cfg=P.with_config(c.cfg;cpl_au=a));wall_cap=90.0);it=[h.linear_its for h in r.hist]
    @printf("%s factor %s: %s %d steps %d iterations (%.0f a step) %.1f s CL %.10f CD %.10f %s\n",ARGS[2],v,r.outcome,r.nstep,r.steady.krylov,sum(it)/length(it),time()-t,r.loads.CL,r.loads.CD,join(unique(round.(FACTORS[1:max(1,end÷12):end];digits=3)),' '));flush(stdout)
end
