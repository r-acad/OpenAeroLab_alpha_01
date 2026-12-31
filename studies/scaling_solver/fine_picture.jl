# One picture of one sharp-edged angle of the app: the whole flow, the nose and the trailing edge, each with its mesh beside it.
#   julia --startup-file=no --project=<repo>/third_party/JXfoil fine_picture.jl <repo> <the angle's folder> <out.png> <title> <note>
using CairoMakie,Printf,TOML
include(joinpath(ARGS[1],"apps","airfoil_web","src","protocol.jl"));const IO_=AirfoilWire;const D=ARGS[2]
const M=IO_.decode(read(joinpath(D,"mesh_full.msgpack")),:msgpack)
const NI,NJ=M["full_ni"]-1,M["full_nj"]-1;const X=reshape(Float64.(M["x"]),NI+1,NJ+1);const Y=reshape(Float64.(M["y"]),NI+1,NJ+1);const NW=M["wall_i_start"]-1;const NF=M["foil_surface_cells"];const WALL=NW+1:NW+NF+1
let s=replace(read(joinpath(@__DIR__,"..","steady_solver","plot_fields.jl"),String),"\r\n"=>"\n")
    a=first(findfirst("const INK",s));b=first(findfirst("struct Run",s));include_string(Main,s[a:b-1])
end
const Q=IO_.decode(read(joinpath(D,"field_full.msgpack")),:msgpack)["samples"];const R=TOML.parsefile(joinpath(D,"result.toml"));const AL=R["alpha_deg"]
const XY=turn.(X,Y,AL);const x=first.(XY);const y=last.(XY);const UV=turn.(nodes(reshape(Float64.(Q["u"]),NI,NJ)),nodes(reshape(Float64.(Q["v"]),NI,NJ)),AL);u=first.(UV);v=last.(UV);u[WALL,1].=0;v[WALL,1].=0
const FOIL=[Point2f(x[i,1],y[i,1]) for i in WALL];const TE=FOIL[1];const LE=argmin(p->p[1],FOIL)
const fig=Figure(size=(2120,1850),backgroundcolor=:white);Label(fig[0,1:2],ARGS[4];fontsize=40,font=:bold,halign=:left,tellwidth=false)
for (k,(t,w,every,nl)) in enumerate((("The whole section",(-.25,1.45,-.36,.36),4,22),("The nose",(LE[1]-.03,LE[1]+.09,LE[2]-.030,LE[2]+.0208),1,24),("The trailing edge",(TE[1]-.06,TE[1]+.06,TE[2]-.0254,TE[2]+.0254),1,24)))
    ax(c,s)=Axis(fig[k,c];aspect=DataAspect(),title=s,titlealign=:left,titlefont=:regular,titlesize=28)
    a=ax(1,t);xs,ys,A=raster(x,y,(hypot.(u,v),u,v),w,1000);heatmap!(a,xs,ys,A[1];colormap=SPEED,colorrange=(0.,2.),nan_color=:white)
    for y0 in range(w[3],w[4],length=nl+2)[2:end-1];lines!(a,streamline(xs,ys,A[2],A[3],w[1]+.004*(w[2]-w[1]),y0);color=(INK,.38),linewidth=1.3);end
    b=ax(2,every==1 ? "Its mesh, every line" : "Its mesh, every fourth line");S=Point2f[];mx=.1*(w[2]-w[1]);near(i,j)=w[1]-mx<=x[i,j]<=w[2]+mx && w[3]-mx<=y[i,j]<=w[4]+mx
    for (di,dj) in ((1,0),(0,1)),j in 1:size(x,2)-dj,i in 1:size(x,1)-di
        ((di==1 ? j-1 : i-1)%every==0 && (near(i,j) || near(i+di,j+dj))) && push!(S,Point2f(x[i,j],y[i,j]),Point2f(x[i+di,j+dj],y[i+di,j+dj]))
    end
    linesegments!(b,S;color=("#1b64be",.8),linewidth=.6)
    for q in (a,b);poly!(q,FOIL;color="#d9d9d9",strokecolor=INK,strokewidth=1.6);limits!(q,w...);hidedecorations!(q);end;hidespines!(a)
end
Colorbar(fig[4,1:2];vertical=false,colormap=SPEED,colorrange=(0.,2.),label="Speed over the free-stream speed",ticks=0:.5:2,width=Relative(.45),height=22,labelcolor=GREY,ticklabelcolor=GREY,labelsize=26,ticklabelsize=24)
Label(fig[5,1:2],ARGS[5];fontsize=26,color=GREY,halign=:left,justification=:left,tellwidth=false);rowgap!(fig.layout,14);save(ARGS[3],fig;px_per_unit=1);println("saved ",size(X,1)-1," x ",size(X,2)-1)
