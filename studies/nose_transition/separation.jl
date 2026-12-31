# Where the panel solver's laminar layer separates (first station without friction ahead of its transition point), against the transition point itself.
#   separation.jl <Re:alpha,alpha;Re:alpha,...> [ncrit]        julia --project=<repo>/third_party/JXfoil     NACA 0012 as in trips.jl
using JXfoil,Printf
n=80;c=[0.5*(1-cospi(i/n)) for i in 0:n];up(q)=0.6*(0.2969*sqrt(q)-0.1260q-0.3516q^2+0.2843q^3-0.1015q^4)
af=Airfoil("NACA 0012",vcat(reverse(c),c[2:end]),vcat(up.(reverse(c)),-up.(c[2:end])));nc=length(ARGS)>1 ? parse(Float64,ARGS[2]) : 9.0
function sep(s,xtr);k=findfirst(i->s.secondary[i].cf<=0 && s.xc[i]<=xtr && s.xc[i]>1e-6,1:min(length(s.xc),length(s.secondary)));k===nothing ? NaN : Float64(s.xc[k]);end
for q in split(ARGS[1],';');re,as=split(q,':')
    for a in parse.(Float64,split(as,','))
        r=try;solve_coupled_case_viscal(af,a;reynolds=parse(Float64,re),ncrit=nc);catch e;println(re," ",a," ",first(sprint(showerror,e),120));continue;end
        @printf("Re %s alpha %6.2f CL %.4f CD %.5f transition upper %.4f lower %.4f; laminar separation upper %.4f lower %.4f\n",re,a,r.cl,r.cd,r.top_xtr,r.bot_xtr,sep(r.upper,r.top_xtr),sep(r.lower,r.bot_xtr));flush(stdout)
    end
end
