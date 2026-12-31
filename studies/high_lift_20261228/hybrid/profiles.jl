# profiles.jl <flow> <gap> <incidence> <measured csv> : speed along the stream near the wall at the tunnel's stations, ours beside the measured one (30 % flap at 35 degrees, overlap 1.2 %, FAIR as the mesh); each height takes the cell that holds the point
include("case_gaw30.jl")
g=deserialize(ARGS[1]);gap=parse(Float64,ARGS[2]);al=parse(Float64,ARGS[3]);M=readdlm(ARGS[4],',';header=true,comments=true)[1];m,f0=geometry();f=in_slot(f0,at(m,0.),35.,gap,0.012);N=8000;pm=poly(m;n=N);p0=poly(f0;n=N);pf=poly(f;n=N)
up(p,x)=(k0=argmin(first.(p));k0+argmin(abs.(first.(p[k0:end]).-x))-1);t=(cosd(al),sind(al));n=(-sind(al),cosd(al))          # along and across the stream
inside(q,x,y)=all(1:4) do i;a,b=g.cnode[i,q],g.cnode[mod1(i+1,4),q];(g.xn[b]-g.xn[a])*(y-g.yn[a])-(g.yn[b]-g.yn[a])*(x-g.xn[a])>=-1e-14;end
function speed(x,y);for q in axes(g.cnode,2);a=g.cnode[1,q];abs(g.xn[a]-x)<.05 && abs(g.yn[a]-y)<.05 || continue;inside(q,x,y) && return g.u[q]*t[1]+g.v[q]*t[2];end;NaN;end
for s in unique(M[:,1]);x=parse(Float64,s[5:end]);w=startswith(s,"main") ? pm[up(pm,x)] : pf[min(up(p0,x),N-3)];println(s,"   height    ours  tunnel")
    for r in axes(M,1);M[r,1]==s || continue;z=M[r,2];@printf("            %.4f  %6.2f  %6.2f\n",z,speed(w[1]+z*n[1],w[2]+z*n[2]),M[r,3]);end
    e=[speed(w[1]+z*n[1],w[2]+z*n[2]) for z in (.012,.016,.022,.03)];@printf("            further out, ours at .012 .016 .022 .030: %5.2f %5.2f %5.2f %5.2f\n",e...);end
