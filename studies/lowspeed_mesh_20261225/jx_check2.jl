# jx_check2.jl <section_alpha> <lift> <panels,...> <first angle>: jx_check.jl for any 4-digit section; the pressure on the front of the upper side against a panel method with a boundary layer (JXfoil): another method and another discretisation.
# Same lift as the reference, turbulent from 0.01 chord. For each stored flow: lowest pressure, and the difference in Cp for x 0.002 to 0.05: mean and scatter about the mean
using JXfoil,Printf
rd(f)=(L=[l for l in readlines(f) if !startswith(l,"#")];h=split(L[1],',');c(n)=[parse(Float64,split(l,',')[findfirst(==(n),h)]) for l in L[2:end]];(x=c("x"),y=c("y"),cp=c("Cp"),ds=c("ds")))
lin(xs,ys,x)=(i=clamp(searchsortedlast(xs,x),1,length(xs)-1);ys[i]+(ys[i+1]-ys[i])*(x-xs[i])/(xs[i+1]-xs[i]))
let cl=parse(Float64,ARGS[2]),J=nothing
    for n in parse.(Int,split(ARGS[3],','))
        af=naca4_airfoil(parse(Int,ARGS[1][1:4]);n=n+1);a=parse(Float64,ARGS[4]);r=nothing;for k in 1:6;r=solve_coupled_case_viscal(af,a;reynolds=3e6,ncrit=9.0,xtr_top=0.01,xtr_bot=0.01,viscal_max_iter=100);abs(r.cl-cl)<2e-5 && break;a+=(cl-r.cl)/0.108;end
        b=r.upper;I=[k for k in eachindex(b.x) if b.xc[k]<=1 && b.ue[k]>0];x=b.xc[I];cp=1 .-b.ue[I].^2;q=argmin(x);J=(x=x[q:end],cp=cp[q:end]);k=argmin(J.cp)
        @printf("JXfoil, %3d panels: alpha %.3f CL %.5f converged %s  lowest Cp %.4f at x %.4f; points up to x 0.05: %d\n",n,a,r.cl,r.provenance.converged,J.cp[k],J.x[k],count(<(0.05),J.x));flush(stdout)
    end
    for l in (1,2),m in ("old","nose","smooth","new","direct");f="flow/surface_$(ARGS[1])_$(m)_L$l.csv";isfile(f) || continue;d=rd(f);t=[sum(d.y)/length(d.y);];n0=argmin(d.x)
        I=[i for i in eachindex(d.x) if 0.002<=d.x[i]<0.05 && d.y[i]>0];e=[d.cp[i]-lin(J.x,J.cp,d.x[i]) for i in I];w=d.ds[I]./sum(d.ds[I]);μ=sum(w.*e)
        @printf("%-7s level %d   lowest %.4f   Cp minus JXfoil's: mean %+.4f  scatter %.4f  largest %.4f\n",m,l,minimum(d.cp),μ,sqrt(sum(w.*(e.-μ).^2)),maximum(abs,e))
    end
end
