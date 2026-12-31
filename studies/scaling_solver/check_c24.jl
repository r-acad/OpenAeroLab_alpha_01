# The candidate solver on the test suite's small cases, on the processor.   check_c24.jl <candidate root> <sharp|flap> <variant,...>   variant: old | mesh | nose:<xu>/<xl>
const F0=joinpath(ARGS[1],"tools","tests","pbcav_steady_march.jl");s=replace(read(F0,String),"\r\n"=>"\n")
cut(a,b)=(i=first(findfirst(a,s));j=first(findnext(b,s,i));s[i:prevind(s,j)])
include_string(Main,s[1:prevind(s,first(findfirst("@testset \"the steady mode\" begin",s)))],F0);include_string(Main,cut("function blunt_case(","@testset \"a blunt trailing edge and a flap\""),F0)
using Printf
new(kind)=kind=="sharp" ? case(;drop=0) : blunt_case(;baffle=kind=="flap" ? "gurney:side=lower,h=0.02" : "")
for v in split(ARGS[3],',')
    c=new(ARGS[2]);o=v=="old" ? P.SteadyOptions(;cpl_eta=1e-10) : P.SteadyOptions();cfg=v=="old" ? c.cfg : P.with_config(c.cfg;cpl_au=0.0)
    if startswith(v,"nose:");z=Tuple(parse.(Float64,split(v[6:end],'/')));cfg=P.with_config(cfg;sst_laminar=z);c=(;c...,w=P.pbwork(c.m,c.bc,cfg));L=c.w.turb.lam
        q=findall(==(0.0),L);println("zone: ",length(q)," cells, x ",round.(extrema(c.m.xc[q]);digits=4),", largest wall distance ",round(maximum(c.w.turb.wdist[q]);digits=4),"; upper cells to x ",round(maximum(c.m.xc[i] for i in q if c.m.yc[i]>0;init=0.0);digits=4));end
    t=time();r=steady((;c...,cfg);opt=o,wall_cap=90.0);@printf("%s %-14s factor %.4f: %s %d steps %d iterations %d refused %.1f s CL %.10f CD %.10f\n",ARGS[2],v,P.simplec_factor(cfg,c.m),r.outcome,r.nstep,r.steady.krylov,sum(values(r.tally);init=0),time()-t,r.loads.CL,r.loads.CD);flush(stdout)
    startswith(v,"nose:") && println("largest mu_t in the zone ",maximum(P.lev(c.st.mut,1)[c.w.turb.lam.==0]))
end
