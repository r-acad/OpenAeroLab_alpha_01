# cp_tunnel.jl <wall.csv of wall_cp.jl> : pressures at 0 degrees beside the tunnel's (NASA CR-2443 Figure 39, 40-degree flap, read by eye from the page, about 0.05 on the main section and 0.1 on the flap)
using DelimitedFiles,Printf
a=readdlm(ARGS[1],',';header=true)[1];side(e)=(i=[k for k in axes(a,1) if a[k,1]==e];n=argmin(a[i,3]);(i,n))
i,n=side(1);u=i[n:end];println("main section, upper side:   x    ours  tunnel")
for (x,t) in ((.10,-3.0),(.15,-2.7),(.25,-2.35),(.35,-2.13),(.5,-2.1),(.6,-2.1),(.7,-1.9),(.8,-1.62),(.9,-1.48),(.95,-1.58));k=u[argmin(abs.(a[u,3].-x))];@printf("                          %.2f  %6.2f  %6.2f\n",x,a[k,5],t);end
i,n=side(2);x0,y0=a[i[n],3],a[i[n],4];d=[(a[k,3]-x0)*cosd(40)-(a[k,4]-y0)*sind(40) for k in i];up=[q for q in eachindex(i) if q>n && d[q]>0.004];S=maximum(d)
println("flap, upper side: part of its chord   ours  speed along the wall  tunnel");for (s,t) in ((.10,-2.55),(.17,-2.45),(.35,-1.9),(.52,-1.1),(.70,-.55),(.87,-.2),(.95,-.1));q=up[argmin(abs.(d[up].-s*S))];@printf("                          %.2f  %6.2f  %8.4f  %6.2f\n",s,a[i[q],5],a[i[q],6],t);end
sp=[q for q in up if a[i[q],6]*sign(a[i[up[5]],6])<0];isempty(sp) || @printf("the flow along the flap turns back at %.2f of its chord\n",d[minimum(sp)]/S);println("smallest: main ",minimum(a[a[:,1].==1,5]),", flap ",minimum(a[i,5]))
