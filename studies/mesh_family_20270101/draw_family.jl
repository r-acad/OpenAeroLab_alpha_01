# draw_family.jl <out.png> <prefix of the mesh files> <title> : three meshes of a family, whole section, nose and trailing edge. Mesh files: size (2 Int64), wake and wall cells (2 Int64), x, y.
using CairoMakie,Printf
load(f)=open(f) do io;a,b,niw,nif=ntuple(_->read(io,Int64),4);X=Array{Float64}(undef,a,b);Y=similar(X);read!(io,X);read!(io,Y);(;X,Y,niw,nif);end
M=[load(ARGS[2]*"_$l.bin") for l in ("c","m","f")];names=["coarse","delivered","fine"];views=[("whole section",(-.08,1.12,-.2,.2)),("nose",(-.012,.05,-.0245,.0245)),("trailing edge",(.965,1.01,-.0165,.0185))]
fig=Figure(backgroundcolor=:white,fontsize=24);Label(fig[0,1:3],ARGS[3];fontsize=30,color="#222222",halign=:left)
for (r,(what,w)) in enumerate(views),(c,m) in enumerate(M)
    n=(size(m.X,1)-1)*(size(m.X,2)-1);ax=Axis(fig[r,c];limits=(w...,),aspect=DataAspect(),title=r==1 ? @sprintf("%s, %d,%03d cells",names[c],n÷1000,n%1000) : what,titlefont=:regular,titlealign=:left,width=620,height=round(Int,620*(w[4]-w[3])/(w[2]-w[1])));hidedecorations!(ax)
    dx,dy=w[2]-w[1],w[4]-w[3];near(x,y)=w[1]-.1dx<x<w[2]+.1dx && w[3]-.1dy<y<w[4]+.1dy;P=Point2f[]
    seg(i,j,k,l)=(near(m.X[i,j],m.Y[i,j])||near(m.X[k,l],m.Y[k,l])) && push!(P,Point2f(m.X[i,j],m.Y[i,j]),Point2f(m.X[k,l],m.Y[k,l]))
    step=r==1 ? 2 : 1
    for j in 1:step:size(m.X,2),i in 1:size(m.X,1)-1;seg(i,j,i+1,j);end
    for i in 1:step:size(m.X,1),j in 1:size(m.X,2)-1;seg(i,j,i,j+1);end
    linesegments!(ax,P;color=("#1d3a5f",r==1 ? .5 : .8),linewidth=r==1 ? .5 : .8);a,b=m.niw+1,m.niw+m.nif+1;poly!(ax,Point2f.(m.X[a:b,1],m.Y[a:b,1]);color="#f3e3d3",strokecolor="#d9580d",strokewidth=2.5)
end
resize_to_layout!(fig);save(ARGS[1],fig;px_per_unit=1)
