# ratio.jl <naca> <Re>: far-wake drag over Squire-Young drag from the trailing edge, direct solves without the audit
using JXfoil, Printf
code,Re=parse(Int,ARGS[1]),parse(Float64,ARGS[2]); f=JXfoil.naca4_airfoil(code)
sy(r)=(u=r.upper.primary[end];l=r.lower.primary[end];t=u.t+l.t;H=(u.d+l.d)/t;ue=(u.u*u.t+l.u*l.t)/t;2t*ue^((H+5)/2))
for a in parse.(Float64,split(ARGS[3],','))
  r,_=JXfoil._solve_coupled_case_viscal_impl(f,a;reynolds=Re,ncrit=9.0,converged_branch_verify=false)
  @printf("%d %g a=%g conv=%s cd=%.5f sy=%.5f ratio=%.3f cl=%.3f\n",code,Re,a,r.provenance.converged,r.cd,sy(r),r.cd/sy(r),r.cl)
end
