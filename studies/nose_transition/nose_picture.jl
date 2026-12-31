# Two runs of the app at one angle, side by side: the whole flow, and the turbulence at the nose with the mesh (sharp section).
#   julia --startup-file=no --project=<repo>/third_party/JXfoil nose_picture.jl <repo> <out.png> <title> <folder 1> <name 1> <folder 2> <name 2> <note>
using CairoMakie,Printf,TOML
include(joinpath(ARGS[1],"apps","airfoil_web","src","protocol.jl"));const IO_=AirfoilWire
let s=replace(read(joinpath(@__DIR__,"..","steady_solver","plot_fields.jl"),String),"\r\n"=>"\n")
    a=first(findfirst("const INK",s));b=first(findfirst("struct Run",s));include_string(Main,s[a:b-1])
end
function load(D)
    global NI,NJ
    M=IO_.decode(read(joinpath(D,"mesh_full.msgpack")),:msgpack);NI,NJ=M["full_ni"]-1,M["full_nj"]-1;X=reshape(Float64.(M["x"]),NI+1,NJ+1);Y=reshape(Float64.(M["y"]),NI+1,NJ+1);NW=M["wall_i_start"]-1;W=NW+1:NW+M["foil_surface_cells"]+1
    Q=IO_.decode(read(joinpath(D,"field_full.msgpack")),:msgpack)["samples"];R=TOML.parsefile(joinpath(D,"result.toml"));al=R["alpha_deg"];XY=turn.(X,Y,al);f(k)=nodes(reshape(Float64.(Q[k]),NI,NJ))
    UV=turn.(f("u"),f("v"),al);u=first.(UV);v=last.(UV);u[W,1].=0;v[W,1].=0;t=f("nut");t[W,1].=0;x=first.(XY);y=last.(XY)
    (;x,y,u,v,t,foil=[Point2f(x[i,1],y[i,1]) for i in W],cl=R["cl"],cd=R["cd"],outcome=R["outcome"],al)
end
const TURB=cgrad([:white,"#f6d9a8","#e8954a","#b5432b","#5b1220"]);const fig=Figure(size=(2120,1500),backgroundcolor=:white);Label(fig[0,1:2],ARGS[3];fontsize=40,font=:bold,halign=:left,tellwidth=false)
for c in 1:2
    d=load(ARGS[2c+2]);LE=argmin(p->p[1],d.foil);println(ARGS[2c+3],": ",d.outcome," CL ",d.cl," CD ",d.cd)
    ax(r,s)=Axis(fig[r,c];aspect=DataAspect(),title=s,titlealign=:left,titlefont=:regular,titlesize=28)
    w=(-.25,1.45,-.40,.36);a=ax(1,@sprintf("%s: lift %.3f, drag %.4f",ARGS[2c+3],d.cl,d.cd));xs,ys,A=raster(d.x,d.y,(hypot.(d.u,d.v),d.u,d.v),w,1000);heatmap!(a,xs,ys,A[1];colormap=SPEED,colorrange=(0.,2.),nan_color=:white)
    for y0 in range(w[3],w[4],length=24)[2:end-1];lines!(a,streamline(xs,ys,A[2],A[3],w[1]+.004*(w[2]-w[1]),y0);color=(INK,.38),linewidth=1.3);end
    z=(LE[1]-.006,LE[1]+.064,LE[2]-.012,LE[2]+.030);b=ax(2,"Turbulence at the nose, with the mesh");xs,ys,A=raster(d.x,d.y,(d.t,),z,1000);heatmap!(b,xs,ys,A[1];colormap=TURB,colorrange=(0.,60.),nan_color=:white)
    S=Point2f[];near(i,j)=z[1]-.01<=d.x[i,j]<=z[2]+.01 && z[3]-.01<=d.y[i,j]<=z[4]+.01
    for (di,dj) in ((1,0),(0,1)),j in 1:size(d.x,2)-dj,i in 1:size(d.x,1)-di;near(i,j) && push!(S,Point2f(d.x[i,j],d.y[i,j]),Point2f(d.x[i+di,j+dj],d.y[i+di,j+dj]));end
    linesegments!(b,S;color=("#1b64be",.35),linewidth=.5)
    for (q,l) in ((a,w),(b,z));poly!(q,d.foil;color="#d9d9d9",strokecolor=INK,strokewidth=1.6);limits!(q,l...);hidedecorations!(q);end;hidespines!(a)
end
bar(c,m,r,l)=Colorbar(fig[3,c];vertical=false,colormap=m,colorrange=r,label=l,width=Relative(.8),height=22,labelcolor=GREY,ticklabelcolor=GREY,labelsize=26,ticklabelsize=24)
bar(1,SPEED,(0.,2.),"Speed over the free-stream speed (top)");bar(2,TURB,(0.,60.),"Turbulent over molecular viscosity (bottom)")
Label(fig[4,1:2],ARGS[8];fontsize=26,color=GREY,halign=:left,justification=:left,tellwidth=false);rowgap!(fig.layout,14);save(ARGS[2],fig;px_per_unit=1)
