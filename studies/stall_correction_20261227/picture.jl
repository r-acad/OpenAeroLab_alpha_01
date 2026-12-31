# picture.jl: one section at one angle with the plain and the corrected turbulence model: the flow with streamlines, and the rear upper side with the mesh, the backward flow in orange.
#   julia --startup-file=no --project=<repo>/third_party/JXfoil picture.jl <repo> <out.png> <title> <folder 1> <name 1> <folder 2> <name 2> <note>
using CairoMakie,Printf,TOML
include(joinpath(ARGS[1],"apps","airfoil_web","src","protocol.jl"));const IO_=AirfoilWire
let s=replace(read(joinpath(@__DIR__,"..","steady_solver","plot_fields.jl"),String),"\r\n"=>"\n");a=first(findfirst("const INK",s));b=first(findfirst("struct Run",s));include_string(Main,s[a:b-1]);end
let s=replace(read(joinpath(@__DIR__,"..","nose_transition","nose_picture.jl"),String),"\r\n"=>"\n");a=first(findfirst("function load(D)",s));b=first(findfirst("const TURB=",s));include_string(Main,s[a:b-1]);end
const fig=Figure(size=(2120,1420),backgroundcolor=:white);Label(fig[0,1:2],ARGS[3];fontsize=40,font=:bold,halign=:left,tellwidth=false)
const BK=cgrad(["#b5430c","#f08a4b","#ffffff","#cfe3f8","#6aa8e6","#1757ac"],[0.,.18,.25,.45,.7,1.])          # zero at a quarter of -0.5 to 1.5
for c in 1:2
    d=load(ARGS[2c+2]);println(ARGS[2c+3],": ",d.outcome," CL ",d.cl," CD ",d.cd)
    a=Axis(fig[1,c];aspect=DataAspect(),title=@sprintf("%s: lift %.3f, drag %.4f",ARGS[2c+3],d.cl,d.cd),titlealign=:left,titlefont=:regular,titlesize=30)
    w=(-.25,1.45,-.45,.36);xs,ys,A=raster(d.x,d.y,(hypot.(d.u,d.v),d.u,d.v),w,1000);heatmap!(a,xs,ys,A[1];colormap=SPEED,colorrange=(0.,2.),nan_color=:white)
    for y0 in range(w[3],w[4],length=28)[2:end-1];lines!(a,streamline(xs,ys,A[2],A[3],w[1]+.004*(w[2]-w[1]),y0);color=(INK,.38),linewidth=1.3);end
    poly!(a,d.foil;color="#d9d9d9",strokecolor=INK,strokewidth=1.6);limits!(a,w...);hidedecorations!(a);hidespines!(a)
    z=(.48,1.23,-.25,.10);b=Axis(fig[2,c];title="Rear part with the mesh (every second line). Orange: the flow runs backwards",titlealign=:left,titlefont=:regular,titlesize=28,aspect=DataAspect())
    xs,ys,A=raster(d.x,d.y,(d.u,),z,1100);heatmap!(b,xs,ys,A[1];colormap=BK,colorrange=(-.5,1.5),nan_color=:white)
    S=Point2f[];near(i,j)=z[1]<=d.x[i,j]<=z[2] && z[3]<=d.y[i,j]<=z[4]
    for (di,dj) in ((2,0),(0,2)),j in 1:(dj>0 ? 1 : 2):size(d.x,2)-dj,i in 1:(di>0 ? 1 : 2):size(d.x,1)-di;near(i,j) && push!(S,Point2f(d.x[i,j],d.y[i,j]),Point2f(d.x[i+di,j+dj],d.y[i+di,j+dj]));end
    linesegments!(b,S;color=("#30343a",.28),linewidth=.5);poly!(b,d.foil;color="#d9d9d9",strokecolor=INK,strokewidth=1.6);limits!(b,z...);hidedecorations!(b)
end
bar(c,m,r,l;k...)=Colorbar(fig[3,c];vertical=false,colormap=m,colorrange=r,label=l,width=Relative(.8),height=22,labelcolor=GREY,ticklabelcolor=GREY,labelsize=26,ticklabelsize=24,k...)
bar(1,SPEED,(0.,2.),"Speed over the free-stream speed (top)");bar(2,BK,(-.5,1.5),"Speed along the stream over the free-stream speed (bottom)")
Label(fig[4,1:2],ARGS[8];fontsize=28,color=GREY,halign=:left,justification=:left,tellwidth=false);rowgap!(fig.layout,14);save(ARGS[2],fig;px_per_unit=1)
