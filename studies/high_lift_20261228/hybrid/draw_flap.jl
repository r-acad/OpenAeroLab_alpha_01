# draw_flap.jl <out.png> <title> <largest speed> <flow file> <x0,x1,y0,y1=label> ... : the speed (in free-stream speeds) of one flow in several windows side by side, the part that flows back hatched out in a dark line; blue slower, red faster than the free stream
using CairoMakie,Serialization
top=parse(Float64,ARGS[3]);g=deserialize(ARGS[4]);wins=[(q=split(a,'=');(parse.(Float64,split(q[1],',')),String(q[2]))) for a in ARGS[5:end]];N=length(g.xn);sp=hypot.(g.u,g.v)
at=Dict{NTuple{2,Float64},Int}();rep=collect(1:N);S=zeros(N);U=zeros(N);Q=zeros(N);for q in axes(g.cnode,2), i in 1:4;a=g.cnode[i,q];r=get!(at,(g.xn[a],g.yn[a]),a);rep[a]=r;S[r]+=sp[q];U[r]+=g.u[q];Q[r]+=1;end
col=[Q[rep[a]]>0 ? S[rep[a]]/Q[rep[a]] : 0. for a in 1:N];uu=[Q[rep[a]]>0 ? U[rep[a]]/Q[rep[a]] : 0. for a in 1:N];cm=cgrad(["#0b3c7a","#4f8fd0","#e9e9e6","#d9705f","#8e1b12"],[0,0.5/top,1/top,(1+top)/2top,1])
Hh=520;fig=Figure(backgroundcolor=:white,fontsize=24);Label(fig[0,1:length(wins)],ARGS[2];fontsize=28,color="#222222",halign=:left)
for (k,(b,lab)) in enumerate(wins)
    d=0.1*(b[2]-b[1]);keep=[q for q in axes(g.cnode,2) if (a=g.cnode[1,q];b[1]-d<g.xn[a]<b[2]+d && b[3]-d<g.yn[a]<b[4]+d)];F=zeros(Int,2length(keep),3);for (m,q) in enumerate(keep);v=g.cnode[:,q];F[2m-1,:].=(v[1],v[2],v[3]);F[2m,:].=(v[1],v[3],v[4]);end
    ax=Axis(fig[1,k];aspect=DataAspect(),limits=(b...,),title=lab,titlefont=:regular,titlealign=:left,height=Hh,width=round(Int,Hh*(b[2]-b[1])/(b[4]-b[3])));hidedecorations!(ax)
    mesh!(ax,[Point2f(g.xn[a],g.yn[a]) for a in 1:N],F;color=col,colormap=cm,colorrange=(0,top),shading=NoShading)
    s=Point2f[];for q in keep;v=g.cnode[:,q];for i in 1:4;a,c=v[i],v[mod1(i+1,4)];(uu[a]<0)!=(uu[c]<0) || continue;t=uu[a]/(uu[a]-uu[c]);push!(s,Point2f(g.xn[a]+t*(g.xn[c]-g.xn[a]),g.yn[a]+t*(g.yn[c]-g.yn[a])));end;isodd(length(s)) && pop!(s);end;linesegments!(ax,s;color="#101010",linewidth=2)
end
Colorbar(fig[1,length(wins)+1];colormap=cm,limits=(0,top),label="speed / free-stream speed");resize_to_layout!(fig);save(ARGS[1],fig;px_per_unit=1.5)
