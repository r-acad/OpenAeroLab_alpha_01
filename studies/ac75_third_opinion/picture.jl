# One hydrofoil section: the flow with streamlines, then the pressure at the nose and at the flap hinge with the mesh; the limit -sigma* as a line.
#   julia --startup-file=no --project=<repo>/third_party/JXfoil picture.jl <repo> <out.png> <title> <app run folder> <sigma*> <note>
using CairoMakie,Printf,TOML
include(joinpath(ARGS[1],"apps","airfoil_web","src","protocol.jl"));const IO_=AirfoilWire
let s=replace(read(joinpath(@__DIR__,"..","steady_solver","plot_fields.jl"),String),"\r\n"=>"\n");a=first(findfirst("const INK",s));b=first(findfirst("struct Run",s));include_string(Main,s[a:b-1]);end
const DIR=ARGS[4];const SIG=parse(Float64,ARGS[5]);const M=IO_.decode(read(joinpath(DIR,"mesh_full.msgpack")),:msgpack);const NI,NJ=M["full_ni"]-1,M["full_nj"]-1
const Q=IO_.decode(read(joinpath(DIR,"field_full.msgpack")),:msgpack)["samples"];const R=TOML.parsefile(joinpath(DIR,"result.toml"));const al=R["alpha_deg"]
X=reshape(Float64.(M["x"]),NI+1,NJ+1);Y=reshape(Float64.(M["y"]),NI+1,NJ+1);const NW=M["wall_i_start"]-1;const W=NW+1:NW+M["foil_surface_cells"]+1
f(k)=nodes(reshape(Float64.(Q[k]),NI,NJ));XY=turn.(X,Y,al);x=first.(XY);y=last.(XY);UV=turn.(f("u"),f("v"),al);u=first.(UV);v=last.(UV);u[W,1].=0;v[W,1].=0
cp=f("cp");wall=reshape(Float64.(Q["cp"]),NI,NJ)[:,1];for i in W;cp[i,1]=(wall[clamp(i-1,W[1],W[end]-1)]+wall[clamp(i,W[1],W[end]-1)])/2;end          # the wall's own row, not mixed with the second one
foil=[Point2f(x[i,1],y[i,1]) for i in W];println(R["outcome"]," CL ",R["cl"]," CD ",R["cd"]," lowest wall-row cp ",minimum(wall[W[1:end-1]]))
const PRES=cgrad(["#7a2c04","#d9541a","#f6b48f","#f4f1ea","#a9cbee","#3b86d6"],[0.,.18,.42,.65,.82,1.]);const RG=(-.65,.35);const GRID="#30343a"
fig=Figure(size=(2000,1720),backgroundcolor=:white);Label(fig[0,1:2],ARGS[3];fontsize=40,font=:bold,halign=:left,tellwidth=false)
w=(-.22,1.30,-.24,.24);a=Axis(fig[1,1:2];aspect=DataAspect(),title="Speed and streamlines",titlealign=:left,titlefont=:regular,titlesize=30);xs,ys,A=raster(x,y,(hypot.(u,v),u,v),w,1500)
heatmap!(a,xs,ys,A[1];colormap=SPEED,colorrange=(.4,1.6),nan_color=:white);for y0 in range(w[3],w[4],length=22)[2:end-1];lines!(a,streamline(xs,ys,A[2],A[3],w[1]+.004*(w[2]-w[1]),y0);color=(INK,.38),linewidth=1.3);end
poly!(a,foil;color="#d9d9d9",strokecolor=INK,strokewidth=1.6);limits!(a,w...);hidedecorations!(a);hidespines!(a)
Colorbar(fig[1,3];colormap=SPEED,colorrange=(.4,1.6),label="Speed over the free stream",labelsize=26,ticklabelsize=24,labelcolor=GREY,ticklabelcolor=GREY)
LE=argmin(p->p[1],foil);up=W[argmin([hypot(x[i,1]-LE[1],y[i,1]-LE[2]) for i in W]):end];h=up[argmin(abs.(first.([(x[i,1]-LE[1]-.74*cosd(al),) for i in up])))];H=(x[h,1],y[h,1])
for (c,t,z,st) in ((1,"Pressure at the nose, with the mesh",(LE[1]-.008,LE[1]+.052,LE[2]-.012,LE[2]+.030),1),(2,"Pressure over the flap hinge, with the mesh",(H[1]-.13,H[1]+.13,H[2]-.085,H[2]+.097),2))
    b=Axis(fig[2,c];title=t,titlealign=:left,titlefont=:regular,titlesize=30,aspect=DataAspect());xs2,ys2,B=raster(x,y,(cp,),z,1000);heatmap!(b,xs2,ys2,B[1];colormap=PRES,colorrange=RG,nan_color=:white)
    S=Point2f[];near(i,j)=z[1]-.01<=x[i,j]<=z[2]+.01 && z[3]-.01<=y[i,j]<=z[4]+.01
    for (di,dj) in ((1,0),(0,1)),j in 1:(dj>0 ? 1 : st):NJ+1-dj,i in 1:NI+1-di;near(i,j) && push!(S,Point2f(x[i,j],y[i,j]),Point2f(x[i+di,j+dj],y[i+di,j+dj]));end
    linesegments!(b,S;color=(GRID,.22),linewidth=.5);contour!(b,xs2,ys2,B[1];levels=[-SIG],color=INK,linewidth=3.5);poly!(b,foil;color="#d9d9d9",strokecolor=INK,strokewidth=1.6);limits!(b,z...);hidedecorations!(b)
end
Colorbar(fig[2,3];colormap=PRES,colorrange=RG,label=@sprintf("Pressure coefficient (black line: the limit, −%.2f)",SIG),labelsize=26,ticklabelsize=24,labelcolor=GREY,ticklabelcolor=GREY)
Label(fig[3,1:3],ARGS[6];fontsize=28,color=GREY,halign=:left,justification=:left,tellwidth=false);rowsize!(fig.layout,1,Relative(.40));rowgap!(fig.layout,14);save(ARGS[2],fig;px_per_unit=1)
