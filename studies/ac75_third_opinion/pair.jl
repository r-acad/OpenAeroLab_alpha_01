# Two sections side by side at one point: pressure round the section, then the nose with the mesh; the limit -sigma* as a black line, one colour scale.
#   julia --startup-file=no --project=<repo>/third_party/JXfoil pair.jl <repo> <out.png> <title> <run folder 1> <label 1> <run folder 2> <label 2> <sigma*> <note>
using CairoMakie,Printf,TOML
include(joinpath(ARGS[1],"apps","airfoil_web","src","protocol.jl"));const IO_=AirfoilWire
let s=replace(read(joinpath(@__DIR__,"..","steady_solver","plot_fields.jl"),String),"\r\n"=>"\n");a=first(findfirst("const INK",s));b=first(findfirst("struct Run",s));include_string(Main,s[a:b-1]);end
let s=replace(read(joinpath(@__DIR__,"picture.jl"),String),"\r\n"=>"\n");for l in split(s,'\n');startswith(l,"turn(") && include_string(Main,first(split(l,"\nf(k)")));end;end
const SIG=parse(Float64,ARGS[8]);const PRES=cgrad(["#7a2c04","#d9541a","#f6b48f","#f4f1ea","#a9cbee","#3b86d6"],[0.,.18,.42,.65,.82,1.]);const RG=(-.65,.35)
function section(d)
    M=IO_.decode(read(joinpath(d,"mesh_full.msgpack")),:msgpack);NI,NJ=M["full_ni"]-1,M["full_nj"]-1;Q=IO_.decode(read(joinpath(d,"field_full.msgpack")),:msgpack)["samples"];R=TOML.parsefile(joinpath(d,"result.toml"));al=R["alpha_deg"]
    X=reshape(Float64.(M["x"]),NI+1,NJ+1);Y=reshape(Float64.(M["y"]),NI+1,NJ+1);n=M["wall_i_start"]-1;W=n+1:n+M["foil_surface_cells"]+1
    c=reshape(Float64.(Q["cp"]),NI,NJ);cp=zeros(NI+1,NJ+1);for j in 1:NJ+1,i in 1:NI+1;v=[c[a,b] for a in max(i-1,1):min(i,NI),b in max(j-1,1):min(j,NJ)];cp[i,j]=sum(v)/length(v);end
    for i in W;cp[i,1]=(c[clamp(i-1,W[1],W[end]-1),1]+c[clamp(i,W[1],W[end]-1),1])/2;end
    x=@. X*cosd(al)+Y*sind(al);y=@. -X*sind(al)+Y*cosd(al);foil=[Point2f(x[i,1],y[i,1]) for i in W];println(basename(d)," ",R["outcome"]," CL ",R["cl"]," CD ",R["cd"]," lowest wall cp ",minimum(c[W[1:end-1],1]))
    (;NI,NJ,x,y,cp,foil)
end
fig=Figure(size=(2000,1300),backgroundcolor=:white);Label(fig[0,1:2],ARGS[3];fontsize=40,font=:bold,halign=:left,tellwidth=false)
for (col,k) in ((1,4),(2,6));local s=section(ARGS[k]);global NI=s.NI;global NJ=s.NJ;local LE=argmin(p->p[1],s.foil)
    for (row,z,t) in ((1,(-.12,1.12,-.22,.26),ARGS[k+1]),(2,(LE[1]-.008,LE[1]+.052,LE[2]-.012,LE[2]+.030),"The nose, with the mesh"))
        b=Axis(fig[row,col];title=t,titlealign=:left,titlefont=:regular,titlesize=30,aspect=DataAspect());xs,ys,B=raster(s.x,s.y,(s.cp,),z,1000);heatmap!(b,xs,ys,B[1];colormap=PRES,colorrange=RG,nan_color=:white)
        if row==2;S=Point2f[];near(i,j)=z[1]-.01<=s.x[i,j]<=z[2]+.01 && z[3]-.01<=s.y[i,j]<=z[4]+.01
            for (di,dj) in ((1,0),(0,1)),j in 1:s.NJ+1-dj,i in 1:s.NI+1-di;near(i,j) && push!(S,Point2f(s.x[i,j],s.y[i,j]),Point2f(s.x[i+di,j+dj],s.y[i+di,j+dj]));end;linesegments!(b,S;color=("#30343a",.22),linewidth=.5);end
        contour!(b,xs,ys,B[1];levels=[-SIG],color=INK,linewidth=3.5);poly!(b,s.foil;color="#d9d9d9",strokecolor=INK,strokewidth=1.6);limits!(b,z...);hidedecorations!(b)
    end;end
Colorbar(fig[1:2,3];colormap=PRES,colorrange=RG,label=@sprintf("Pressure coefficient (black line: the limit, −%.2f)",SIG),labelsize=26,ticklabelsize=24,labelcolor=GREY,ticklabelcolor=GREY)
Label(fig[3,1:3],ARGS[9];fontsize=26,color=GREY,halign=:left,justification=:left,tellwidth=false);rowsize!(fig.layout,1,Relative(.34));rowgap!(fig.layout,14);save(ARGS[2],fig;px_per_unit=1)
