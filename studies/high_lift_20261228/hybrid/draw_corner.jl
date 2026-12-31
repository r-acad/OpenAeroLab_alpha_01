# draw_corner.jl <now.jls> <before.jls> <exact.txt> <out.png> : the finished mesh of a NACA 2412 with its control turned 20 degrees: around the hinge, and the corner on the closing side before and since 29 Dec 2026
# the two meshes come from TEMP_DELETEABLE/fx/mesh_out.jl (nodes X, Y; wall row 1); exact.txt: first line hinge x, hinge y, radius, then the exact outline. Run with a project that has CairoMakie
using CairoMakie,Printf,Serialization
now,old=deserialize(ARGS[1]),deserialize(ARGS[2]);L=readlines(ARGS[3]);H=parse.(Float64,split(L[1]));E=[Tuple(parse.(Float64,split(l))) for l in L[2:end]]
turn(k)=(a=E[k].-E[k-1];b=E[k+1].-E[k];atand(a[1]*b[2]-a[2]*b[1],a[1]*b[1]+a[2]*b[2]));near=[k for k in 2:length(E)-1 if hypot(E[k][1]-H[1],E[k][2]-H[2])<.05];K=E[near[argmax(abs.(turn.(near)))]]
function mesh!(ax,m,b;w=1.)
    pad=.01;wall=m.NIW+1:m.NIW+m.NIF+1;P=Point2f[];inb(x,y)=b[1]-pad<x<b[2]+pad && b[3]-pad<y<b[4]+pad;add(i,j,k,l)=(inb(m.X[i,j],m.Y[i,j]) || inb(m.X[k,l],m.Y[k,l])) && push!(P,Point2f(m.X[i,j],m.Y[i,j]),Point2f(m.X[k,l],m.Y[k,l]))
    for i in wall,j in 1:size(m.X,2)-1;add(i,j,i,j+1);end;for i in wall[1:end-1],j in 1:size(m.X,2);add(i,j,i+1,j);end
    linesegments!(ax,P;color="#5b7ea6",linewidth=w)
end
fig=Figure(backgroundcolor=:white,fontsize=26);Label(fig[0,1:2],"NACA 2412, control turned 20 degrees about a hinge at 0.75 of the chord: the finished mesh";fontsize=30,color="#222222",halign=:left)
b=(.700,.805,-.060,.080);ax=Axis(fig[1:2,1];aspect=DataAspect(),limits=(b...,),title=@sprintf("The control's nose: a circle about the hinge, radius %.2f %% of the chord",100H[3]),titlefont=:regular,titlealign=:left,width=840,height=round(Int,840*(b[4]-b[3])/(b[2]-b[1])));hidedecorations!(ax)
poly!(ax,Point2f.(E);color="#e8edf3");mesh!(ax,now,b;w=.9);w=now.NIW+1:now.NIW+now.NIF+1;lines!(ax,now.X[w,1],now.Y[w,1];color="#14263d",linewidth=3.5)
t=range(0,2pi;length=300);lines!(ax,H[1].+H[3].*cos.(t),H[2].+H[3].*sin.(t);color="#d9580d",linestyle=:dash,linewidth=3);scatter!(ax,[H[1]],[H[2]];color="#d9580d",markersize=16);text!(ax,H[1]+.002,H[2];text="hinge",align=(:left,:center),color="#333333")
h=.0011;hh=round(Int,(840*(b[4]-b[3])/(b[2]-b[1])-60)/2)
for (r,(m,name)) in enumerate(((old,"Corner on the lower side, before: the wall cut it off"),(now,"Now: a wall point exactly on the corner")))
    v=(K[1]-1.35h,K[1]+1.35h,K[2]-h,K[2]+h);a=Axis(fig[r,2];aspect=DataAspect(),limits=(v...,),title=name,titlefont=:regular,titlealign=:left,width=round(Int,1.35hh),height=hh);hidedecorations!(a)
    W=m.NIW+1:m.NIW+m.NIF+1;X=[m.X[i,1] for i in W];Y=[m.Y[i,1] for i in W];poly!(a,Point2f.(X,Y);color="#e8edf3");mesh!(a,m,v;w=1.4);lines!(a,first.(E),last.(E);color="#d9580d",linewidth=3,linestyle=:dash);lines!(a,X,Y;color="#14263d",linewidth=4)
    n=[k for k in eachindex(X) if v[1]<X[k]<v[2] && v[3]<Y[k]<v[4]];scatter!(a,X[n],Y[n];color=:white,strokecolor="#14263d",strokewidth=3,markersize=17)
    r==1 && text!(a,v[1]+.00008,v[4]-.00012;text="dashed: exact outline",align=(:left,:top),color="#333333")
end
resize_to_layout!(fig);save(ARGS[4],fig;px_per_unit=1.)
