# nose_picture.jl <in.jls> <out.png> <section name> <half height of the window>: the mesh at the nose, before and after
using CairoMakie,Serialization,Printf
const D=deserialize(ARGS[1]);const h=parse(Float64,ARGS[4]);const INK="#1c1f24";const GREY="#5b6169";const C=[Point2f(p) for p in D["curve"]];const LE=argmin(p->p[1],C)
fig=Figure(size=(2000,1180),backgroundcolor=:white);Label(fig[0,1:2],"$(ARGS[3]): the mesh at the nose, before and after";fontsize=40,font=:bold,halign=:left,tellwidth=false)
for (c,k,t) in ((1,"old","Before: the nose is a polygon"),(2,"new","After: every point lies on the section's curve"))
    m=D[k];X,Y=m.X,m.Y;W=m.NIW+1:m.NIW+m.NIF+1;z=(LE[1]-.55h,LE[1]+1.45h,LE[2]-h,LE[2]+h);a=Axis(fig[1,c];title=t*@sprintf(" (it turns by up to %.1f° at a point)",m.turn),titlealign=:left,titlefont=:regular,titlesize=29,aspect=DataAspect())
    near(i,j)=z[1]-h<=X[i,j]<=z[2]+h && z[3]-h<=Y[i,j]<=z[4]+h;S=Point2f[]
    for (di,dj) in ((1,0),(0,1)),j in 1:size(X,2)-dj,i in 1:size(X,1)-di;near(i,j) && push!(S,Point2f(X[i,j],Y[i,j]),Point2f(X[i+di,j+dj],Y[i+di,j+dj]));end
    foil=[Point2f(X[i,1],Y[i,1]) for i in W];poly!(a,foil;color="#e3e1dc");linesegments!(a,S;color=("#30343a",.45),linewidth=1.1)
    lines!(a,C;color="#d9541a",linewidth=3.5);lines!(a,foil;color=INK,linewidth=2.5);scatter!(a,foil;color=INK,markersize=9);limits!(a,z...);hidedecorations!(a)
end
Label(fig[2,1:2],"Orange: the true section. Black: the wall of the mesh and its points. Same number of cells in both (Standard mesh). Width of a picture: "*@sprintf("%.1f",200h)*" % of the chord.";fontsize=27,color=GREY,halign=:left,tellwidth=false)
save(ARGS[2],fig;px_per_unit=1)
