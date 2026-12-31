# draw_pair.jl <out.png> <title> <largest speed> <x0,x1,y0,y1> <flow>=<label> <flow>=<label> ... : the same window of several flows side by side (speed in free-stream speeds; the dark line bounds the part that flows back). H: height of a window, COLS: windows in a row
using CairoMakie,Serialization
top=parse(Float64,ARGS[3]);b=parse.(Float64,split(ARGS[4],','));cm=cgrad(["#0b3c7a","#4f8fd0","#e9e9e6","#d9705f","#8e1b12"],[0,0.5/top,1/top,(1+top)/2top,1]);Hh=parse(Int,get(ENV,"H","620"));COLS=parse(Int,get(ENV,"COLS","9"))
fig=Figure(backgroundcolor=:white,fontsize=26);Label(fig[0,1:min(COLS,length(ARGS)-4)],ARGS[2];fontsize=30,color="#222222",halign=:left)
for (k,arg) in enumerate(ARGS[5:end])
    file,lab=split(arg,'=';limit=2);g=deserialize(String(file));N=length(g.xn);sp=hypot.(g.u,g.v);at=Dict{NTuple{2,Float64},Int}();rep=collect(1:N);S=zeros(N);U=zeros(N);Q=zeros(N)
    for q in axes(g.cnode,2), i in 1:4;a=g.cnode[i,q];r=get!(at,(g.xn[a],g.yn[a]),a);rep[a]=r;S[r]+=sp[q];U[r]+=g.u[q];Q[r]+=1;end
    col=[Q[rep[a]]>0 ? S[rep[a]]/Q[rep[a]] : 0. for a in 1:N];uu=[Q[rep[a]]>0 ? U[rep[a]]/Q[rep[a]] : 0. for a in 1:N]
    d=0.1*(b[2]-b[1]);keep=[q for q in axes(g.cnode,2) if (a=g.cnode[1,q];b[1]-d<g.xn[a]<b[2]+d && b[3]-d<g.yn[a]<b[4]+d)];F=zeros(Int,2length(keep),3);for (m,q) in enumerate(keep);v=g.cnode[:,q];F[2m-1,:].=(v[1],v[2],v[3]);F[2m,:].=(v[1],v[3],v[4]);end
    ax=Axis(fig[1+(k-1)÷COLS,1+(k-1)%COLS];aspect=DataAspect(),limits=(b...,),title=String(lab),titlefont=:regular,titlealign=:left,height=Hh,width=round(Int,Hh*(b[2]-b[1])/(b[4]-b[3])));hidedecorations!(ax)
    mesh!(ax,[Point2f(g.xn[a],g.yn[a]) for a in 1:N],F;color=col,colormap=cm,colorrange=(0,top),shading=NoShading)
    s=Point2f[];for q in keep;v=g.cnode[:,q];p=Point2f[];for i in 1:4;a,c=v[i],v[mod1(i+1,4)];(uu[a]<0)!=(uu[c]<0) || continue;t=uu[a]/(uu[a]-uu[c]);push!(p,Point2f(g.xn[a]+t*(g.xn[c]-g.xn[a]),g.yn[a]+t*(g.yn[c]-g.yn[a])));end;iseven(length(p)) && append!(s,p);end;linesegments!(ax,s;color="#101010",linewidth=2.5)
end
Colorbar(fig[1:1+(length(ARGS)-5)÷COLS,1+min(COLS,length(ARGS)-4)];colormap=cm,limits=(0,top),label="speed / free-stream speed");resize_to_layout!(fig);save(ARGS[1],fig;px_per_unit=1.3)
