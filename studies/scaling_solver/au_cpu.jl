# The SIMPLEC factor on the processor, on the test suite's small cases: whole runs with and without it, after a warm-up.
#   au_cpu.jl <repo> <sharp|blunt|flap> <factor,factor,...>
const F0=joinpath(ARGS[1],"tools","tests","pbcav_steady_march.jl");s=replace(read(F0,String),"\r\n"=>"\n")
cut(a,b)=(i=first(findfirst(a,s));j=first(findnext(b,s,i));s[i:prevind(s,j)])
include_string(Main,s[1:prevind(s,first(findfirst("@testset \"the steady mode\" begin",s)))],F0);include_string(Main,cut("function blunt_case(","@testset \"a blunt trailing edge and a flap\""),F0)
Base.include(P,joinpath(@__DIR__,"linsolve_coarse.jl"));Base.include(P,joinpath(@__DIR__,"linsolve_recycle.jl"))
const ST=Ref{Any}(nothing);const TF=Ref(0.0);using Printf
# FGMRES from its own source, with the kept directions first in every cycle
let s=replace(read(joinpath(ARGS[1],"solvers","pbcav_s1030","src","pbcav","linsolve_coupled.jl"),String),"\r\n"=>"\n"),i=first(findfirst("function _cpl_fgmres!(",s)),j=last(findnext("\nend\n",s,i)),f=s[i:j]
    for (a,b) in ("Vj = view(cw.Vb, :, j); Zj"=>"Vj = view(cw.Vb, :, rc !== nothing && rc.n > 0 && j == rc.n + 1 ? 1 : j); Zj",   # after the kept directions: the residual
        "            precond!(Zj, cw.T2, cw, w, m, bc, cfg)\n"=>"            if rc !== nothing && j <= rc.n; copyto!(Zj, view(rc.U, :, j)); rc.used += 1; else precond!(Zj, cw.T2, cw, w, m, bc, cfg); end\n",
        "            for i in 1:j-1\n                t ="=>"            rc === nothing || (rc.H[:, j] .= 0.0; rc.H[1:j+1, j] .= cw.H[1:j+1, j])\n            for i in 1:j-1\n                t =",
        "    its = 0; beta = beta0;"=>"    rc = _recycle(cw)\n    its = 0; beta = beta0;",
        "        pb_sync(be)\n        apply!(cw.Y, cw.dx, cw, w, m, bc, cfg)"=>"        pb_sync(be); rc === nothing || _recycle_update!(rc, cw, jl, be)\n        apply!(cw.Y, cw.dx, cw, w, m, bc, cfg)")
        count(a,f)==1 || error("the loop has changed: "*a);f=replace(f,a=>b)
    end
    @eval P using LinearAlgebra
    include_string(P,f,"_cpl_fgmres! with kept directions")
end
@eval P function cpl_fgmres!(cw::CoupledWork,w,m::PBMesh,bc,cfg)
    c=_coarse(cw);c===nothing && return _cpl_fgmres!(cw,w,m,bc,cfg,cpl_apply!,cpl_precond!,cpl_dot)
    t=time();ok=coarse_freeze!(c,$(Main).ST[],m,bc,cfg,0.0);pb_sync(cfg.backend);$(Main).TF[]+=time()-t
    _cpl_fgmres!(cw,w,m,bc,cfg,cpl_apply!,ok ? cpl_precond_coarse! : cpl_precond!,cpl_dot)
end
new(kind)=kind=="sharp" ? case(;drop=0) : blunt_case(;baffle=kind=="flap" ? "gurney:side=lower,h=0.02" : "")
function one(kind,its;cap,quiet=false)
    c=new(kind);ST[]=c.st;plan=hasproperty(c,:plan) ? c.plan : nothing;k=nothing;its>0 && P.attach_recycle!(c.w,c.m,c.cfg,its)
    if k!==nothing && !quiet
        P.coarse_freeze!(k,c.st,c.m,c.bc,P.with_config(c.cfg;pseudo_ec=20.0,pseudo_ev=1000.0),0.0);F=P.lev(k.state.F,1);D=zeros(k.mesh.nc);P._launch!(P._k_cpl_div!,P.CPU(),k.mesh.nc,D,F,P.lev(k.state.Fb,1),k.mesh.cface,Int32(k.mesh.nf))
        e(a)=extrema(count(!=(0),a;dims=1));println("children of a cell ",e(k.child),", of a face ",e(k.fchild),", of a boundary face ",e(k.bchild),"; divergence of the coarse flux ",maximum(abs,D)," at cell ",(q=argmax(abs.(D));(k.mesh.cblk[q],k.mesh.ci[q],k.mesh.cj[q])),"; largest flux ",maximum(abs,F))
    end
    t=time();r=steady(c;wall_cap=cap);quiet || (@printf("%s kept %d: %s %d steps %d iterations %.1f s CL %.10f CD %.10f %s\n",kind,its,r.outcome,r.nstep,r.steady.krylov,time()-t,r.loads.CL,r.loads.CD,r.refusal);flush(stdout))
end
for a in parse.(Float64,split(ARGS[3],','))
    c=new(ARGS[2]);t=time();r=steady((;c...,cfg=P.with_config(c.cfg;cpl_au=a));wall_cap=90.0);it=[h.linear_its for h in r.hist]
    @printf("%s factor %.3f: %s %d steps %d iterations (%.0f a step) %.1f s CL %.10f CD %.10f\n",ARGS[2],a,r.outcome,r.nstep,r.steady.krylov,sum(it)/length(it),time()-t,r.loads.CL,r.loads.CD);flush(stdout)
end
