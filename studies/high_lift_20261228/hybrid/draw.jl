# draw.jl <mesh .jls> <out.png> x0,x1,y0,y1 ...: windows of a mixed mesh (wall blocks blue, cells outside black)
using CairoMakie,Serialization;struct ElementBlock;X::Matrix{Float64};Y::Matrix{Float64};nw::Int;Xs::Matrix{Float64};Ys::Matrix{Float64};end
m=deserialize(ARGS[1]);w=[parse.(Float64,split(a,',')) for a in ARGS[3:end]];n=length(w);bl=hasproperty(m,:blocks) ? m.blocks : Any[(m.X,m.Y,m.nw)];bl=reduce(vcat,[hasproperty(b,:Xs) ? [(b.X,b.Y,0),(b.Xs,b.Ys,0)] : [b] for b in bl])
fig=Figure(size=(1000*min(n,2),720*cld(n,2)),backgroundcolor=:white)
for (k,b) in enumerate(w)
    ax=Axis(fig[cld(k,2),mod1(k,2)];aspect=DataAspect(),limits=(b...,));hidedecorations!(ax);inb(x,y)=b[1]-.1<=x<=b[2]+.1 && b[3]-.1<=y<=b[4]+.1
    s=Point2f[];for q in m.c;any(inb(m.xn[a],m.yn[a]) for a in q) || continue;for i in 1:4;push!(s,Point2f(m.xn[q[i]],m.yn[q[i]]),Point2f(m.xn[q[mod1(i+1,4)]],m.yn[q[mod1(i+1,4)]]));end;end
    isempty(s) || linesegments!(ax,s;color=:black,linewidth=.6)
    for (X,Y,_) in bl;s=Point2f[];NI,NJ=size(X);for i in 1:NI,j in 1:NJ;inb(X[i,j],Y[i,j]) || continue;i<NI && push!(s,Point2f(X[i,j],Y[i,j]),Point2f(X[i+1,j],Y[i+1,j]));j<NJ && push!(s,Point2f(X[i,j],Y[i,j]),Point2f(X[i,j+1],Y[i,j+1]));end;linesegments!(ax,s;color="#1757ac",linewidth=.5);end
end
save(ARGS[2],fig)
