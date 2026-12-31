# picture_mesh_control.jl <repo> <out.png> <title> <note> <hinge x> <mesh folder>:<words> <mesh folder>:<words> : the page's C+H meshes of a section with its control deflected two ways: the section, every 4th line; the hinge, every line; the thick trailing edge, every 2nd line
#   julia --startup-file=no --project=<repo>/third_party/JXfoil picture_mesh_control.jl ...   (folders with mesh_full.msgpack)
using CairoMakie,Printf
include(joinpath(ARGS[1],"apps","airfoil_web","src","protocol.jl"));const IO_=AirfoilWire;const INK=colorant"#1a1a19";const LINE=colorant"#2a6fbb";const STRIP=colorant"#c2571a"
function rd(d)
    M=IO_.decode(read(joinpath(d,"mesh_full.msgpack")),:msgpack);g(id)=(b=only(q for q in M["blocks"] if q["id"]==id);(reshape(Float64.(b["x"]),b["ni"],b["nj"]),reshape(Float64.(b["y"]),b["ni"],b["nj"])))
    nw=M["wake_cells_per_side"];(;c=g("C"),h=g("H"),wall=nw+1:nw+M["foil_surface_cells"]+1)
end
function draw!(a,X,Y,w,s,col,lw)
    dx=.02*(w[2]-w[1]);inside(x,y)=w[1]-4dx<=x<=w[2]+4dx && w[3]-4dx<=y<=w[4]+4dx;P=Point2f[]
    add(I)=begin;on=false;for q in I;if inside(X[q],Y[q]);push!(P,Point2f(X[q],Y[q]));on=true;elseif on;push!(P,Point2f(NaN,NaN));on=false;end;end;on && push!(P,Point2f(NaN,NaN));end
    n,m=size(X);for j in [1:s:m-1;m];add([CartesianIndex(i,j) for i in 1:n]);end;for i in [1:s:n-1;n];add([CartesianIndex(i,j) for j in 1:m]);end;isempty(P) || lines!(a,P;color=col,linewidth=lw)
end
xh=parse(Float64,ARGS[5]);fig=Figure(size=(2000,1720),backgroundcolor=:white);Label(fig[0,1:2],ARGS[3];fontsize=38,font=:bold,halign=:left,tellwidth=false)
for c in 1:2
    k=findlast(':',ARGS[5+c]);d=rd(ARGS[5+c][1:k-1]);X,Y=d.c;W=d.wall;foil=[Point2f(X[i,1],Y[i,1]) for i in W];te=(X[W[1],1]+X[W[end],1])/2,(Y[W[1],1]+Y[W[end],1])/2
    yh=sum(Y[i,1] for i in W if abs(X[i,1]-xh)<.004)/count(i->abs(X[i,1]-xh)<.004,W);t=abs(Y[W[1],1]-Y[W[end],1])
    for (r,(w,s,l,h)) in enumerate(((((-.12,1.18,-.27,.27)),4,ARGS[5+c][k+1:end],480),((xh-.11,xh+.11,yh-.075,yh+.075),1,"The hinge, every line of the mesh",560),((te[1]-5t,te[1]+7t,te[2]-3.2t,te[2]+3.2t),2,"The trailing edge keeps its thickness (every second line)",480)))
        a=Axis(fig[r,c];title=l,titlealign=:left,titlefont=:regular,titlesize=28,aspect=DataAspect(),height=h);draw!(a,X,Y,w,s,(LINE,.85),r==1 ? .5 : .7);draw!(a,d.h...,w,s,(STRIP,.8),r==1 ? .5 : .7)
        poly!(a,foil;color="#d9d9d9",strokecolor=INK,strokewidth=1.8);limits!(a,w...);hidedecorations!(a);hidespines!(a)
    end
end
Label(fig[4,1:2],ARGS[4];fontsize=24,color="#5c5b57",halign=:left,tellwidth=false);rowgap!(fig.layout,14);resize_to_layout!(fig);save(ARGS[2],fig;px_per_unit=1);println("saved ",ARGS[2])
