# scan.jl <naca> <Re> <tag>: JXfoil's polar of a NACA section, one line per incidence
using JXfoil, Printf
code,Re,tag=parse(Int,ARGS[1]),parse(Float64,ARGS[2]),ARGS[3]
f=JXfoil.naca4_airfoil(code); n=@sprintf("n%04d.dat",code)
open(n,"w") do io; println(io,"NACA",code); for i in eachindex(f.x); @printf(io,"%.8f %.8f\n",f.x[i],f.y[i]); end; end
as=collect(-6.0:1.0:12.0)
open("$(tag)_$(code)_$(ARGS[2]).txt","w") do io
  for a in as
    r=JXfoil.solve_coupled_case(f,a;reynolds=Re,ncrit=9.0,viscal_max_iter=80)
    m=r.provenance.failure_message
    @printf(io,"%g %.5f %.6f %.5f %.4f %.4f %d %s %s\n",a,r.cl,r.cd,0.0,r.top_xtr,r.bot_xtr,r.coupling_iterations,r.provenance.converged,occursin("converged_audit=selected",m) ? "AUDIT" : "-")
  end
end
