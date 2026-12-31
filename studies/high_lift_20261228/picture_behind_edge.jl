# picture_behind_edge.jl <repo> <out.png> <case folder after> <snapshot before (.jls, where.jl)> <case folder before> : the region behind the thick trailing edge with the stall correction acting there (old rule) and only over the section (new rule):
# speed and eddy viscosity, cell by cell, and the course of the two marches
#   julia --startup-file=no --project=<repo>/third_party/JXfoil picture_behind_edge.jl ...
using CairoMakie,Printf,Serialization
include(joinpath(ARGS[1],"apps","airfoil_web","src","protocol.jl"));const IO_=AirfoilWire;const INK=colorant"#1a1a19";const SOFT=colorant"#5c5b57"
rd(d,f)=IO_.decode(read(joinpath(d,f)),:msgpack)
M=rd(ARGS[3],"mesh_full.msgpack");node(id)=(b=only(q for q in M["blocks"] if q["id"]==id);(reshape(Float64.(b["x"]),b["ni"],b["nj"]),reshape(Float64.(b["y"]),b["ni"],b["nj"])))
const N=(node("C"),node("H"));nw=M["wake_cells_per_side"];wall=nw+1:nw+M["foil_surface_cells"]+1
X,Y=N[1];foil=[Point2f(X[i,1],Y[i,1]) for i in wall];te=((X[wall[1],1]+X[wall[end],1])/2,(Y[wall[1],1]+Y[wall[end],1])/2);t=hypot(X[wall[1],1]-X[wall[end],1],Y[wall[1],1]-Y[wall[end],1])
const MU=1/2.2e6
after=map(("field_C_full.msgpack","field_H_full.msgpack")) do f;s=rd(ARGS[3],f);q=s["samples"];g(k)=reshape(Float64.(q[k]),s["ni"],s["nj"]);(speed=hypot.(g("u"),g("v")),nut=g("nut"));end
q=deserialize(ARGS[4]);before=map((0,1)) do b;n,m=size(N[b+1][1]).-1;A=zeros(n,m);B=zeros(n,m);for c in eachindex(q.ci);q.cblk[c]==b || continue;A[q.ci[c],q.cj[c]]=hypot(q.u[c],q.v[c]);B[q.ci[c],q.cj[c]]=q.mu[c]/MU;end;(speed=A,nut=B);end
println("largest ratio: after ",maximum(maximum(d.nut) for d in after),", before ",maximum(maximum(d.nut) for d in before));@assert all(size(after[b].speed)==size(N[b][1]).-1 for b in 1:2)
w=(te[1]-1.6t,te[1]+5.2t,te[2]-1.7t,te[2]+1.7t)
function cells!(a,D,f,cr,cm)
    P=Point2f[];C=Float64[];T=NTuple{3,Int}[]
    for b in 1:2;(U,V)=N[b];Z=getproperty(D[b],f);for j in axes(Z,2),i in axes(Z,1)
        w[1]-t/2<U[i,j]<w[2]+t/2 && w[3]-t/2<V[i,j]<w[4]+t/2 || continue;k=length(P);for (p,r) in ((i,j),(i+1,j),(i+1,j+1),(i,j+1));push!(P,Point2f(U[p,r],V[p,r]));push!(C,Z[i,j]);end;push!(T,(k+1,k+2,k+3),(k+1,k+3,k+4));end;end
    mesh!(a,P,[T[i][j] for i in eachindex(T),j in 1:3];color=C,colorrange=cr,colormap=cm,shading=NoShading)
end
blue=cgrad([colorant"#f4f8fc",colorant"#9cc3e6",colorant"#2a6fbb",colorant"#0c2f57"]);orange=cgrad([colorant"#fdf6f0",colorant"#f0b48a",colorant"#c2571a",colorant"#5a2205"])
fig=Figure(size=(2000,1500),backgroundcolor=:white);Label(fig[0,1:3],"Behind the thick trailing edge: the stall correction no longer acts where there is no wall";fontsize=36,font=:bold,color=INK,halign=:left,tellwidth=false)
for (c,D,h) in ((1,before,"Before: the correction acts in the wake as well (step 58, never settles)"),(2,after,"After: it acts over the section only (step 276, settled)"))
    for (r,f,cr,cm,l) in ((1,:speed,(0,1.1),blue,"speed / free stream"),(2,:nut,(0,130),orange,"eddy viscosity / viscosity"))
        a=Axis(fig[r,c];title=r==1 ? h : "",titlealign=:left,titlefont=:regular,titlesize=27,titlecolor=INK,aspect=DataAspect(),height=440);cells!(a,D,f,cr,cm);poly!(a,foil;color="#d9d9d9",strokecolor=INK,strokewidth=2);limits!(a,w...);hidedecorations!(a);hidespines!(a)
        c==2 && Colorbar(fig[r,3];colorrange=cr,colormap=cm,label=l,labelsize=24,ticklabelsize=22,labelcolor=INK,height=400)
    end
end
hist(d)=(L=split.(readlines(joinpath(d,"loads_history.csv"))[2:end],',');(1:length(L),[parse(Float64,x[6]) for x in L]))
a=Axis(fig[3,1:2];yscale=log10,xlabel="step of the calculation",title="Imbalance of forces left in the flow (stops at 0.000001)",titlealign=:left,titlefont=:regular,titlesize=27,titlecolor=INK,height=330,xlabelsize=24,xticklabelsize=22,yticklabelsize=22,
    yticks=([1e-6,1e-3,1,1e3],["0.000001","0.001","1","1,000"]),xgridvisible=false,ygridcolor=("#000000",.08),topspinevisible=false,rightspinevisible=false,xticks=0:100:400)
(x0,y0),(x1,y1)=hist(ARGS[5]),hist(ARGS[3]);lines!(a,x0,y0;color="#c2571a",linewidth=2.5);lines!(a,x1,y1;color="#2a6fbb",linewidth=3.5);text!(a,x0[end]+4,1.0;text="before",color=INK,fontsize=26,align=(:left,:bottom));text!(a,x1[end]+4,3e-6;text="after",color=INK,fontsize=26,align=(:left,:center));xlims!(a,0,x0[end]+45);ylims!(a,3e-8,3e5)
Label(fig[4,1:3],"GA(W)-1 section, 2 degrees, Reynolds number 2.2 million, 207,168 cells, each drawn with its own value. Lift 0.638, drag 0.0119.";fontsize=24,color=SOFT,halign=:left,tellwidth=false)
rowgap!(fig.layout,12);resize_to_layout!(fig);save(ARGS[2],fig;px_per_unit=1);println("saved ",ARGS[2])
