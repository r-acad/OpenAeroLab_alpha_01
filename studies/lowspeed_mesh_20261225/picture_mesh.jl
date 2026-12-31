# picture_mesh.jl <repo> <out.png> <app run before> <app run after> <surface.csv before> <surface.csv after> <surface.csv reference> <title> <note>
# the nose of NACA 2412 with the mesh and the pressure, before and after; below, the pressure along the front of the upper side
#   julia --startup-file=no --project=<repo>/third_party/JXfoil picture_mesh.jl ...
using CairoMakie,Printf,TOML
include(joinpath(ARGS[1],"apps","airfoil_web","src","protocol.jl"));const IO_=AirfoilWire
let s=replace(read(joinpath(@__DIR__,"..","steady_solver","plot_fields.jl"),String),"\r\n"=>"\n");a=first(findfirst("const INK",s));b=first(findfirst("struct Run",s));include_string(Main,s[a:b-1]);end
NI=0;NJ=0
function rd(d)
    M=IO_.decode(read(joinpath(d,"mesh_full.msgpack")),:msgpack);Q=IO_.decode(read(joinpath(d,"field_C_full.msgpack")),:msgpack)["samples"];C=M["blocks"][1];C["id"]=="C" || error("the first block is not the C block");R=TOML.parsefile(joinpath(d,"result.toml"))
    global NI,NJ=M["full_ni"]-1,M["full_nj"]-1;x=reshape(Float64.(C["x"]),NI+1,NJ+1);y=reshape(Float64.(C["y"]),NI+1,NJ+1);nw=M["wake_cells_per_side"];W=nw+1:nw+M["foil_surface_cells"]+1
    c=reshape(Float64.(Q["cp"]),NI,NJ);cp=nodes(c);for i in W;cp[i,1]=(c[clamp(i-1,W[1],W[end]-1),1]+c[clamp(i,W[1],W[end]-1),1])/2;end
    hypot(x[W[1],1]-M["wall_x"][1],y[W[1],1]-M["wall_y"][1])<1e-9 || error("the wall is not where it is looked for")
    println(d,": ",R["outcome"]," CL ",R["cl"]," CD ",R["cd"]," lowest wall-row cp ",minimum(c[W[1:end-1],1]));(;x,y,cp,W,ni=NI,nj=NJ,R)
end
sf(f)=(L=[l for l in readlines(f) if !startswith(l,"#")];h=split(L[1],',');c(n)=[parse(Float64,split(l,',')[findfirst(==(n),h)]) for l in L[2:end]];x=c("x");y=c("y");p=c("Cp");q=argmin(x);I=[i for i in eachindex(x) if x[i]<=.06 && (i>=q)==(y[min(q+20,end)]>y[max(q-20,1)])];o=sortperm(x[I]);(x[I][o],p[I][o]))
const PRES=cgrad(["#071f40","#1757ac","#519ced","#b6d5f8","#f4f1ea","#f47230"],[0.,.2,.4,.62,.78,1.]);const RG=(-3.6,1.)
fig=Figure(size=(2000,1900),backgroundcolor=:white);Label(fig[0,1:2],ARGS[8];fontsize=40,font=:bold,halign=:left,tellwidth=false)
for (c,d,t) in ((1,ARGS[3],"Before: straight pieces between the first mesh's points"),(2,ARGS[4],"Now: every point on the true curve, finer at the nose"))
    r=rd(d);global NI,NJ=r.ni,r.nj;z=(-.013,.015,-.012,.016);foil=[Point2f(r.x[i,1],r.y[i,1]) for i in r.W]
    b=Axis(fig[1,c];title=t,titlealign=:left,titlefont=:regular,titlesize=30,aspect=DataAspect());xs,ys,B=raster(r.x,r.y,(r.cp,),z,1100);heatmap!(b,xs,ys,B[1];colormap=PRES,colorrange=RG,nan_color=:white)
    S=Point2f[];near(i,j)=z[1]-.01<=r.x[i,j]<=z[2]+.01 && z[3]-.01<=r.y[i,j]<=z[4]+.01
    for (di,dj) in ((1,0),(0,1)),j in 1:NJ+1-dj,i in 1:NI+1-di;near(i,j) && push!(S,Point2f(r.x[i,j],r.y[i,j]),Point2f(r.x[i+di,j+dj],r.y[i+di,j+dj]));end
    linesegments!(b,S;color=("#30343a",.38),linewidth=.7);contour!(b,xs,ys,B[1];levels=-3.4:.2:.8,color=(INK,.75),linewidth=1.5);poly!(b,foil;color="#e4e4e4",strokecolor=INK,strokewidth=2);limits!(b,z...);hidedecorations!(b)
end
Colorbar(fig[1,3];colormap=PRES,colorrange=RG,label="Pressure coefficient (black lines every 0.2)",labelsize=26,ticklabelsize=24,labelcolor=GREY,ticklabelcolor=GREY)
g=Axis(fig[2,1:3];title="Pressure along the front of the upper side",titlealign=:left,titlefont=:regular,titlesize=30,xlabel="Distance from the nose, in chords",ylabel="Pressure coefficient",xlabelcolor=GREY,ylabelcolor=GREY,xgridvisible=false,ygridcolor="#ececec",yreversed=true,xticklabelsize=24,yticklabelsize=24,xlabelsize=26,ylabelsize=26);hidespines!(g,:t,:r)
for (f,col,lw,l) in ((ARGS[7],"#a8a8a8",7.,"Reference: another mesh, four times the cells"),(ARGS[5],"#f47230",3.,"Before"),(ARGS[6],"#257de0",3.,"Now"));x,p=sf(f);lines!(g,x,p;color=col,linewidth=lw,label=l);end
xlims!(g,0,.025);ylims!(g,-2.3,-3.5);axislegend(g;position=:rt,framevisible=false,labelsize=26)
Label(fig[3,1:3],replace(ARGS[9],"\\n"=>"\n");fontsize=28,color=GREY,halign=:left,justification=:left,tellwidth=false);rowsize!(fig.layout,1,Relative(.56));rowgap!(fig.layout,14);save(ARGS[2],fig;px_per_unit=1)
