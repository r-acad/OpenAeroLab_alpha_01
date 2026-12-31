# ratio2.jl <naca> <Re> <gap> <mach> <xtr> <angles>: the same ratio with a thick rear edge, compressible flow, forced transition
using JXfoil, Printf
code,Re,gap,M,xt=parse(Int,ARGS[1]),parse.(Float64,ARGS[2:5])...
f=JXfoil.naca4_airfoil(code); gap>=0 && (f=set_te_gap(f,gap))
sy(r)=(u=r.upper.primary[end];l=r.lower.primary[end];t=u.t+l.t;H=(u.d+l.d)/t;ue=(u.u*u.t+l.u*l.t)/t;2t*ue^((H+5)/2))
for a in parse.(Float64,split(ARGS[6],','))
  try
    r,_=JXfoil._solve_coupled_case_viscal_impl(f,a;reynolds=Re,ncrit=9.0,flow=JXfoil._viscal_trip_flow(nothing,Re,JXfoil.BLModelParams(),xt,xt,M),converged_branch_verify=false)
    @printf("%d %g gap=%g M=%g xtr=%g a=%g conv=%s cd=%.5f sy=%.5f ratio=%.3f cl=%.3f\n",code,Re,gap,M,xt,a,r.provenance.converged,r.cd,sy(r),r.cd/sy(r),r.cl)
  catch e; println("$code gap=$gap M=$M xtr=$xt a=$a ERROR ",first(sprint(showerror,e),160)); end
end
