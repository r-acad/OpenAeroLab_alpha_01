# The correction from the coarser mesh on the processor, on the test suite's small cases: whole runs with and without it, after a warm-up.
#   coarse_cpu.jl <repo> <sharp|blunt|flap> <its,its,...>
const F0=joinpath(ARGS[1],"tools","tests","pbcav_steady_march.jl");s=replace(read(F0,String),"\r\n"=>"\n")
cut(a,b)=(i=first(findfirst(a,s));j=first(findnext(b,s,i));s[i:prevind(s,j)])
include_string(Main,s[1:prevind(s,first(findfirst("@testset \"the steady mode\" begin",s)))],F0);include_string(Main,cut("function blunt_case(","@testset \"a blunt trailing edge and a flap\""),F0)
Base.include(P,joinpath(@__DIR__,"linsolve_coarse.jl"));const ST=Ref{Any}(nothing);using Printf
@eval P function cpl_fgmres!(cw::CoupledWork,w,m::PBMesh,bc,cfg)
    c=_coarse(cw);c===nothing && return _cpl_fgmres!(cw,w,m,bc,cfg,cpl_apply!,cpl_precond!,cpl_dot)
    ok=coarse_freeze!(c,$(Main).ST[],m,bc,cfg,0.0);_cpl_fgmres!(cw,w,m,bc,cfg,cpl_apply!,ok ? cpl_precond_coarse! : cpl_precond!,cpl_dot)
end
new(kind)=kind=="sharp" ? case(;drop=0) : blunt_case(;baffle=kind=="flap" ? "gurney:side=lower,h=0.02" : "")
function one(kind,its;cap,quiet=false)
    c=new(kind);ST[]=c.st;plan=hasproperty(c,:plan) ? c.plan : nothing;k=its>0 ? P.attach_coarse!(c.w,c.m,c.b,c.bc,c.cfg,c.fs;its,baffle=plan) : nothing;its>0 && k===nothing && error("no coarsening")
    if k!==nothing && !quiet
        P.coarse_freeze!(k,c.st,c.m,c.bc,P.with_config(c.cfg;pseudo_ec=20.0,pseudo_ev=1000.0),0.0);F=P.lev(k.state.F,1);D=zeros(k.mesh.nc);P._launch!(P._k_cpl_div!,P.CPU(),k.mesh.nc,D,F,P.lev(k.state.Fb,1),k.mesh.cface,Int32(k.mesh.nf))
        e(a)=extrema(count(!=(0),a;dims=1));println("children of a cell ",e(k.child),", of a face ",e(k.fchild),", of a boundary face ",e(k.bchild),"; divergence of the coarse flux ",maximum(abs,D)," at cell ",(q=argmax(abs.(D));(k.mesh.cblk[q],k.mesh.ci[q],k.mesh.cj[q])),"; largest flux ",maximum(abs,F))
    end
    t=time();r=steady(c;wall_cap=cap);quiet || (@printf("%s its %d: %s %d steps %d iterations %.1f s CL %.10f CD %.10f %s\n",kind,its,r.outcome,r.nstep,r.steady.krylov,time()-t,r.loads.CL,r.loads.CD,r.refusal);flush(stdout))
end
L=parse.(Int,split(ARGS[3],','));for i in unique((0,maximum(L)));one(ARGS[2],i;cap=2.0,quiet=true);end
foreach(i->one(ARGS[2],i;cap=100.0),L)
