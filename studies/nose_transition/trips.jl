# Where the panel solver puts transition on the NACA 0012 (Re 6e6 by default) with the tunnel's strips at 5 % chord (natural transition may come first), and its loads.
#   trips.jl <foil.dat, Selig order> <alpha,alpha,...> [ncrit] [Re]        julia --project=<repo>/third_party/JXfoil
using JXfoil,Printf
L=[parse.(Float64,split(l)) for l in readlines(ARGS[1]) if length(split(l))==2 && all(x->tryparse(Float64,x)!==nothing,split(l))];x=first.(L);y=last.(L)
n=80;c=[0.5*(1-cospi(i/n)) for i in 0:n];up(q)=0.6*(0.2969*sqrt(q)-0.1260q-0.3516q^2+0.2843q^3-0.1015q^4)      # 160 panels on the equation contour (open edge), as XFOIL's usual run
af=Airfoil("NACA 0012",vcat(reverse(c),c[2:end]),vcat(up.(reverse(c)),-up.(c[2:end])));nc=length(ARGS)>2 ? parse(Float64,ARGS[3]) : 9.0
const RE=length(ARGS)>3 ? parse(Float64,ARGS[4]) : 6e6
for s in ((0.05,0.05),(1.0,1.0)),a in parse.(Float64,split(ARGS[2],','))
    r=try;solve_coupled_case_viscal(af,a;reynolds=RE,ncrit=nc,xtr_top=s[1],xtr_bot=s[2]);catch e;println(a," ",first(sprint(showerror,e),120));continue;end
    s[1]==0.05 && a==parse(Float64,split(ARGS[2],',')[1]) && println("fields: ",propertynames(r));f(k)=hasproperty(r,k) ? getproperty(r,k) : NaN
    @printf("strips %.2f alpha %5.1f CL %.4f CD %.5f transition upper %.4f lower %.4f\n",s[1],a,f(:cl),f(:cd),f(:top_xtr),f(:bot_xtr));flush(stdout)
end
