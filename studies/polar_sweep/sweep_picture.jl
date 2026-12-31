# One picture of a finished sweep of the app: speed and streamlines at every angle.
#   julia --startup-file=no --project=<repo>/third_party/JXfoil sweep_picture.jl <repo> <the job's lowspeed folder> <out.png> <title> <note>
using CairoMakie,Printf,TOML
include(joinpath(ARGS[1],"apps","airfoil_web","src","protocol.jl"));const IO_=AirfoilWire
const DIRS=filter(isdir,readdir(ARGS[2];join=true));const M=IO_.decode(read(joinpath(DIRS[1],"mesh_full.msgpack")),:msgpack)
const NI,NJ=M["full_ni"]-1,M["full_nj"]-1;const X=reshape(Float64.(M["x"]),NI+1,NJ+1);const Y=reshape(Float64.(M["y"]),NI+1,NJ+1);const NW=M["wall_i_start"]-1;const NF=M["foil_surface_cells"];const WALL=NW+1:NW+NF+1
# the picture functions of ../steady_solver/plot_fields.jl, by name
let s=replace(read(joinpath(@__DIR__,"..","steady_solver","plot_fields.jl"),String),"\r\n"=>"\n")
    a=first(findfirst("const INK",s));b=first(findfirst("struct Run",s));include_string(Main,s[a:b-1])
end
field(d)=(f=IO_.decode(read(joinpath(d,"field_full.msgpack")),:msgpack);q=f["samples"];(reshape(Float64.(q["u"]),NI,NJ),reshape(Float64.(q["v"]),NI,NJ)))
const WIN=(-.3,1.45,-.42,.36);const W=1000;fig=Figure(size=(2120,280+500cld(length(DIRS),2)),backgroundcolor=:white)
Label(fig[0,1:2],ARGS[4];fontsize=40,font=:bold,halign=:left,tellwidth=false)
for (k,d) in enumerate(DIRS)
    r=TOML.parsefile(joinpath(d,"result.toml"));al=r["alpha_deg"];xy=turn.(X,Y,al);x=first.(xy);y=last.(xy);u,v=field(d);uv=turn.(nodes(u),nodes(v),al);u=first.(uv);v=last.(uv);u[WALL,1].=0;v[WALL,1].=0
    xs,ys,A=raster(x,y,(hypot.(u,v),u,v),WIN,W)
    ax=Axis(fig[cld(k,2),mod1(k,2)];aspect=DataAspect(),title=@sprintf("%g°   lift %.3f   drag %.4f",al,abs(r["cl"])<5e-4 ? 0. : r["cl"],r["cd"]),titlealign=:left,titlefont=:regular,titlesize=30)
    heatmap!(ax,xs,ys,A[1];colormap=SPEED,colorrange=(0.,2.),nan_color=:white)
    for y0 in range(WIN[3]+.02,WIN[4]-.02,length=22);lines!(ax,streamline(xs,ys,A[2],A[3],WIN[1]+.02,y0);color=(INK,.38),linewidth=1.3);end
    poly!(ax,[Point2f(x[i,1],y[i,1]) for i in WALL];color="#d9d9d9",strokecolor=INK,strokewidth=1.5);limits!(ax,WIN...);hidedecorations!(ax);hidespines!(ax)
end
n=cld(length(DIRS),2);Colorbar(fig[n+1,1:2];vertical=false,colormap=SPEED,colorrange=(0.,2.),label="Speed over the free-stream speed",ticks=0:.5:2,width=Relative(.45),height=22,labelcolor=GREY,ticklabelcolor=GREY,labelsize=26,ticklabelsize=24)
Label(fig[n+2,1:2],ARGS[5];fontsize=26,color=GREY,halign=:left,justification=:left,tellwidth=false);rowgap!(fig.layout,14);save(ARGS[3],fig;px_per_unit=1);println("saved")
