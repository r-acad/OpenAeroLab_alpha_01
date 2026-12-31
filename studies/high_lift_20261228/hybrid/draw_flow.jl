# draw_flow.jl <out.png> <title> <x0,x1,y0,y1> <largest speed> <flow file>=<label> ...: the speed (in free-stream speeds) of flows saved by t3.jl or run_me.jl, side by side; blue slower, red faster than the free stream
using CairoMakie,Serialization
b=parse.(Float64,split(ARGS[3],','));top=parse(Float64,ARGS[4]);it=[rsplit(a,'=';limit=2) for a in ARGS[5:end]];w=(b[2]-b[1])/(b[4]-b[3]);H=min(700,round(Int,1000/w*1.0));fig=Figure(size=(1000*length(it)+140,H+150),backgroundcolor=:white,fontsize=24)
Label(fig[0,1:length(it)],ARGS[2];fontsize=28,color="#222222",halign=:left);cm=cgrad(["#0b3c7a","#4f8fd0","#e9e9e6","#d9705f","#8e1b12"],[0,0.5/top,1/top,(1+top)/2top,1])
for (k,(f,lab)) in enumerate(it)
    g=deserialize(f);N=length(g.xn);s=zeros(N);c=zeros(N);sp=hypot.(g.u,g.v);keep=Int[];d=0.1*(b[2]-b[1])
    for q in axes(g.cnode,2);a=g.cnode[1,q];(b[1]-d<g.xn[a]<b[2]+d && b[3]-d<g.yn[a]<b[4]+d) || continue;push!(keep,q);for i in 1:4;a=g.cnode[i,q];s[a]+=sp[q];c[a]+=1;end;end
    # nodes at the same place (wake cuts, joints) take the common mean
    at=Dict{NTuple{2,Float64},Int}();rep=collect(1:N);for q in keep, i in 1:4;a=g.cnode[i,q];r=get!(at,(g.xn[a],g.yn[a]),a);rep[a]=r;end;S=zeros(N);Q=zeros(N);seen=falses(N);for q in keep, i in 1:4;a=g.cnode[i,q];seen[a] && continue;seen[a]=true;S[rep[a]]+=s[a];Q[rep[a]]+=c[a];end
    F=zeros(Int,2length(keep),3);for (m,q) in enumerate(keep);v=g.cnode[:,q];F[2m-1,:].=(v[1],v[2],v[3]);F[2m,:].=(v[1],v[3],v[4]);end
    ax=Axis(fig[1,k];aspect=DataAspect(),limits=(b...,),title=String(lab),titlefont=:regular,titlealign=:left);hidedecorations!(ax);col=[seen[a] ? S[rep[a]]/Q[rep[a]] : 0. for a in 1:N];mesh!(ax,[Point2f(g.xn[a],g.yn[a]) for a in 1:N],F;color=col,colormap=cm,colorrange=(0,top),shading=NoShading)
end
Colorbar(fig[1,length(it)+1];colormap=cm,limits=(0,top),label="speed / free-stream speed",height=Relative(0.8));save(ARGS[1],fig)
