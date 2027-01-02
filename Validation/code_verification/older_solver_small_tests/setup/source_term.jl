# source_term.jl <folder> : vapour forming and condensing in one cell with nothing flowing. The step in time of the older cavitation solver (first model) against an exact solution.
#   julia --startup-file=no --threads=1 --project=src Validation/code_verification/older_solver_small_tests/setup/source_term.jl my_results
# The solver's own two kernels are called; the reference is a formula (riccati) or a fine Runge-Kutta solution in 64 bit whose pressure is found by bisection.
const ROOT = normpath(joinpath(@__DIR__, "..", "..", "..", ".."))
const OUT = isempty(ARGS) ? pwd() : mkpath(ARGS[1])
include(joinpath(ROOT, "tools", "halt_guard.jl"))
using KernelAbstractions, Printf
include(joinpath(ROOT, "src", "cavitation", "cmesh_cav_tem.jl"))
const TEM=CMeshCavTEM
const BE=CPU()
const SWEEP=TEM._k_tem_sweep!(BE,(1,1))
const COMMIT_ALPHA=TEM._k_tem_commit!(BE,(1,1))

# All scalar inputs are Float32 solver types; independent reference uses their exact Float64 values.
function params(; local_eos=false,jac=3,omega=1f0)
    local_eos ? (rl=.975f0,rv=.01f0,pv=.0023333f0,a2l=.9333f0,a2v=.23333f0,
       rho=.5f0,kp=Float32(100*.193218/Float64(.0023333f0)),kd=Float32(5*.193218/Float64(.0023333f0)),
       psm=.000116665f0,vaploc=1f0,wallis=Int32(1),jac=Int32(jac),omega=omega) :
       (rl=1f0,rv=.1f0,pv=1f0,a2l=1f0,a2v=1f0,rho=.37f0,kp=1f0,kd=.1f0,
       psm=0f0,vaploc=0f0,wallis=Int32(0),jac=Int32(jac),omega=omega)
end
function pressure_ref(a,p)
    rl,rv,pv,a2l,rho,psm=Float64.((p.rl,p.rv,p.pv,p.a2l,p.rho,p.psm))
    rs=rl*(1-a)+rv*a
    if p.vaploc==0
        raw=pv+a2l*(rho-rs)
    else
        # Independent defining EOS residual is monotone on the positive branch.
        # Bisection does not reproduce the solver quadratic-root implementation.
        L=(1-a)/(rl*a2l)
        residual(x)=(x-pv)*rho*(x*L+a)-(rho-rs)*x
        lo=0.0; hi=max(pv,a2l,1.0)
        while residual(hi)<0; hi*=2; end
        for _=1:80
            mid=(lo+hi)/2
            if residual(mid)>0; hi=mid; else; lo=mid; end
        end
        raw=(lo+hi)/2
    end
    .5*(raw+hypot(raw,psm))
end
function rhs(a,p; omega=1.0)
    dv=Float64(p.pv)-pressure_ref(a,p)
    omega*(Float64(p.kp)*max(dv,0)*(1-a)-Float64(p.kd)*max(-dv,0)*a)
end
function ref_rk4(a0,p,horizon,n;omega=1.0)
    h=horizon/n; a=Float64(a0)
    f(x)=rhs(x,p;omega=omega)
    for _=1:n
        k1=f(a); k2=f(a+h*k1/2); k3=f(a+h*k2/2); k4=f(a+h*k3)
        a+=h*(k1+2k2+2k3+k4)/6
    end
    a
end
function riccati(a0,p,t;omega=1.0)
    ae=(Float64(p.rl)-Float64(p.rho))/(Float64(p.rl)-Float64(p.rv))
    K=Float64(p.kp)*Float64(p.a2l)*(Float64(p.rl)-Float64(p.rv))*omega
    q=(ae-Float64(a0))/(1-Float64(a0))*exp(-K*(1-ae)*t)
    (ae-q)/(1-q)
end
function actual(a0,p,horizon,n)
    alpha=fill(Float32(a0),5,5); an=copy(alpha); rho=fill(p.rho,5,5)
    z=zeros(Float32,5,5); Tf=fill(1.2f0,5,5); pexc=copy(z); am=copy(z)
    res=zeros(Float32,1,1); vol=ones(Float32,1,1); dtf=fill(Float32(horizon/n),1,1)
    oneface=ones(Float32,2,2); zeroface=zeros(Float32,2,2); hist=zeros(Float32,1,1)
    pressure_min=Inf; pressure_max=-Inf; alpha_min=Float64(a0); alpha_max=Float64(a0)
    for _=1:n
        # All transport velocities vanish. No ghost value or geometry approximation contributes.
        SWEEP(an,res,alpha,rho,z,z,oneface,zeroface,zeroface,oneface,vol,dtf,hist,hist,hist,
          p.rl,p.rv,p.kp,p.kd,p.pv,p.a2l,p.a2v,p.psm,p.wallis,0f0,0f0,0f0,
          0f0,p.jac,Int32(0),1f0,Int32(0),Int32(0),1f0,0f0,p.vaploc,
          1f0,0f0,Int32(0),0f0,
          0f0,z,z,z,z, 0f0,0f0,0f0,0f0,1.4f0,0f0,
          0f0,0f0,1f0, 0f0,0f0,0f0, 0f0,3f0,0f0,0f0,
          0f0,0f0,3f0,0f0,z,0f0,z,0f0,z,Tf,pexc,
          0f0,0f0,z,z,0f0,Int32(0),Int32(1),Int32(1),Int32(2);ndrange=(1,1))
        COMMIT_ALPHA(alpha,Tf,pexc,am,res,an,rho,p.omega,
          p.pv,p.a2l,p.rl,p.rv,p.a2v,p.psm,Int32(1),p.wallis,0f0,0f0,0f0,
          1f-4,0f0,p.vaploc,1.2f0,3f0,0f0,z,0f0,0f0,z,z,0f0,
          Int32(1),Int32(1),Int32(2);ndrange=(1,1))
        KernelAbstractions.synchronize(BE)
        a=Float64(alpha[3,3]); @assert isfinite(a) && 0<a<1
        pr=pressure_ref(a,p)
        pressure_min=min(pressure_min,pr); pressure_max=max(pressure_max,pr)
        alpha_min=min(alpha_min,a); alpha_max=max(alpha_max,a)
    end
    (alpha=Float64(alpha[3,3]),dt=Float64(dtf[1]),pressure_min=min(pressure_min,pressure_ref(Float64(a0),p)),
     pressure_max=max(pressure_max,pressure_ref(Float64(a0),p)),alpha_min=alpha_min,alpha_max=alpha_max)
end
function main()
    cases=[("riccati_jac0",params(jac=0),.1f0,1.0),
           ("riccati_jac1",params(jac=1),.1f0,1.0),
           ("riccati_jac3",params(),.1f0,1.0),
           ("vaploc_evap_jac3",params(local_eos=true),.1f0,.0125),
           ("vaploc_cond_jac3",params(local_eos=true),.6f0,.25),
           ("vaploc_kinkband_jac3",params(local_eos=true),.51f0,.05),
           ("vaploc_evap_omega02",params(local_eos=true,omega=.2f0),.1f0,.0125)]
    records=[]
    open(joinpath(OUT,"refinement.csv"),"w") do io
      println(io,"case,n,dt,alpha,reference,abs_error,observed_order,pressure_min,pressure_max,alpha_min,alpha_max,unrelaxed_reference")
      for (name,p,a0,horizon) in cases
        # Refinement compares to each exact represented dt * n; powers-of-two n share horizon.
        represented_horizon=Float64(Float32(horizon/8))*8
        w=Float64(p.omega)
        r1=ref_rk4(a0,p,represented_horizon,1024;omega=w)
        r2=ref_rk4(a0,p,represented_horizon,2048;omega=w)
        rr=p.vaploc==0 ? riccati(a0,p,represented_horizon;omega=w) : r2
        reference_delta=abs(r2-r1)
        exact_delta=p.vaploc==0 ? abs(r2-rr) : 0.0
        @assert reference_delta<2e-12 && exact_delta<2e-12
        unrelaxed=ref_rk4(a0,p,represented_horizon,2048)
        rec=Dict("case"=>name,"a0"=>Float64(a0),"horizon"=>represented_horizon,"params"=>Dict(string(k)=>v for (k,v) in pairs(p)),"reference"=>rr,"reference_refinement_delta"=>reference_delta,"reference_vs_exact_delta"=>exact_delta,"unrelaxed_reference"=>unrelaxed)
        push!(records,rec)
        @printf("CASE %s reference=%.15g ref_delta=%.3e exact_delta=%.3e physical_unrelaxed=%.15g\n",name,rr,reference_delta,exact_delta,unrelaxed)
        prev=NaN
        for n in (8,16,32,64,128,256,512)
            v=actual(a0,p,represented_horizon,n); err=abs(v.alpha-rr); order=log2(prev/err)
            @printf(io,"%s,%d,%.15g,%.15g,%.15g,%.15g,%.8g,%.15g,%.15g,%.15g,%.15g,%.15g\n",name,n,v.dt,v.alpha,rr,err,order,v.pressure_min,v.pressure_max,v.alpha_min,v.alpha_max,unrelaxed)
            @printf(" n=%4d error=%.6e order=%.4f alpha=%.9f p/pv=[%.6f,%.6f]\n",n,err,order,v.alpha,v.pressure_min/p.pv,v.pressure_max/p.pv)
            prev=err
        end
      end
    end
    println("DONE")
end
main()
