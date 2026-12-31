# draw2.jl <mesh .jls> <out.png> <title> x0,x1,y0,y1 x0,x1,y0,y1: two windows of a mesh of several elements side by side, sections filled
using CairoMakie,Serialization;struct ElementBlock;X::Matrix{Float64};Y::Matrix{Float64};nw::Int;Xs::Matrix{Float64};Ys::Matrix{Float64};end
m=deserialize(ARGS[1]);w=[parse.(Float64,split(a,',')) for a in ARGS[4:end]];fig=Figure(size=(2000,900),backgroundcolor=:white,fontsize=26);Label(fig[0,1:length(w)],ARGS[3];fontsize=30,color="#222222",halign=:left)
for (k,b) in enumerate(w)
    ax=Axis(fig[1,k];aspect=DataAspect(),limits=(b...,));hidedecorations!(ax);d=0.05(b[2]-b[1]);inb(x,y)=b[1]-d<=x<=b[2]+d && b[3]-d<=y<=b[4]+d;s=Point2f[]
    for q in m.c;any(inb(m.xn[a],m.yn[a]) for a in q) || continue;for i in 1:4;push!(s,Point2f(m.xn[q[i]],m.yn[q[i]]),Point2f(m.xn[q[mod1(i+1,4)]],m.yn[q[mod1(i+1,4)]]));end;end;linesegments!(ax,s;color="#555555",linewidth=.7)
    for g in m.blocks
        for (X,Y) in ((g.X,g.Y),(g.Xs,g.Ys));s=Point2f[];NI,NJ=size(X);for i in 1:NI,j in 1:NJ;inb(X[i,j],Y[i,j]) || continue;i<NI && push!(s,Point2f(X[i,j],Y[i,j]),Point2f(X[i+1,j],Y[i+1,j]));j<NJ && push!(s,Point2f(X[i,j],Y[i,j]),Point2f(X[i,j+1],Y[i,j+1]));end;isempty(s) || linesegments!(ax,s;color="#1757ac",linewidth=.6);end
        f=g.nw+1:size(g.X,1)-g.nw;poly!(ax,Point2f.(g.X[f,1],g.Y[f,1]);color="#d9dde2",strokecolor=:black,strokewidth=1.5)
    end
end
save(ARGS[2],fig)
