# One picture of a finished flap sweep of the app: the mesh at the flap, and speed with streamlines at every angle.
#   julia --startup-file=no --project=<repo>/third_party/JXfoil flap_sweep_picture.jl <repo> <the job's lowspeed folder> <out.png> <title> <note>
using CairoMakie,Printf,TOML
include(joinpath(ARGS[1],"apps","airfoil_web","src","protocol.jl"));const IO_=AirfoilWire;rd(d,f)=IO_.decode(read(joinpath(d,f)),:msgpack)
let s=replace(read(joinpath(@__DIR__,"..","steady_solver","plot_ch.jl"),String),"\r\n"=>"\n")          # its functions, by name
    a=first(findfirst("const INK",s));include_string(Main,s[a:first(findnext("\nconst C4",s,1))])
end
const DIRS=filter(isdir,readdir(ARGS[2];join=true))
grid(b)=(reshape(Float64.(b["x"]),b["full_ni"],b["full_nj"]),reshape(Float64.(b["y"]),b["full_ni"],b["full_nj"]))
function load(d)
    m=rd(d,"mesh_full.msgpack");C,H=m["blocks"];X,Y=grid(C);Xs,Ys=grid(H);p=m["geometry_metadata"]["gurney_baffle"]["plates"][1];nf=m["foil_surface_cells"]
    D=Dict{String,Any}("X"=>X,"Y"=>Y,"Xs"=>Xs,"Ys"=>Ys,"NIF"=>nf,"NIW"=>(size(X,1)-1-nf)÷2,"flap"=>[(:i,p["column"],1,p["tip_row"]-1)])
    f=[rd(d,"field_$(k)_full.msgpack") for k in ("C","H")];c(q,k,A)=reshape(Float64.(f[k]["samples"][q]),size(A).-1);t=TOML.parsefile(joinpath(d,"result.toml"))
    prepare(D,Dict{String,Any}("alpha"=>Float64(t["alpha_deg"]),"u"=>[c("u",1,X),c("u",2,Xs)],"v"=>[c("v",1,X),c("v",2,Xs)],"CL"=>t["cl"],"CD"=>t["cd"]))
end
const RUNS=load.(DIRS);const N=length(RUNS);fig=Figure(size=(2120,420+560N),backgroundcolor=:white);ti(s)=(;title=s,titlealign=:left,titlefont=:regular,titlesize=28,aspect=DataAspect())
Label(fig[0,1:2],ARGS[4];fontsize=40,font=:bold,halign=:left,tellwidth=false)
function solid!(ax,R);poly!(ax,R.foil;color="#d9d9d9",strokecolor=INK,strokewidth=1.6);lines!(ax,R.flap;color=INK,linewidth=4);end
for (k,R) in enumerate(RUNS)
    for (c,win,n) in ((1,(-.25,1.45,-.36,.36),20),(2,(.93,1.13,-.0423-.03*0,.0424),0))
        te=(R.foil[1]+R.foil[end])/2;w=c==1 ? win : (te[1]-.05,te[1]+.12,te[2]-.045,te[2]+.027)
        sp(u,v)=hypot.(u,v);xs,ys,A=raster([(R.x,R.y,(sp(R.u,R.v),R.u,R.v)),(R.xs,R.ys,(sp(R.us,R.vs),R.us,R.vs))],w,1000)
        ax=Axis(fig[k,c];ti(c==1 ? @sprintf("%g°   lift %.3f   drag %.4f",R.al,R.r["CL"],R.r["CD"]) : "The flap, close up")...)
        heatmap!(ax,xs,ys,A[1];colormap=SPEED,colorrange=(0.,2.),nan_color=:white)
        if c==1;for y0 in range(w[3]+.02,w[4]-.02,length=n);lines!(ax,streamline(xs,ys,A[2],A[3],w[1]+.02,y0);color=(INK,.38),linewidth=1.3);end
        else
            for y0 in range(w[3]+.002,w[4]-.002,length=22);lines!(ax,streamline(xs,ys,A[2],A[3],w[1]+.001,y0);color=(INK,.4),linewidth=1.3);end
            for (dx,dy) in ((.004,-.004),(.007,-.004),(.004,-.008),(.010,-.006),(.003,-.002),(.013,-.004));lines!(ax,streamline(xs,ys,A[2],A[3],te[1]+dx,te[2]+dy);color=(INK,.75),linewidth=1.6);end
        end
        solid!(ax,R);limits!(ax,w...);hidedecorations!(ax);hidespines!(ax)
    end
end
let R=RUNS[1],te=(R.foil[1]+R.foil[end])/2
    for (c,w,s,t) in ((1,(-.25,1.45,-.20,.20),4,"The mesh (every fourth line)"),(2,(te[1]-.05,te[1]+.12,te[2]-.025,te[2]+.015),1,"The mesh at the flap (every line)"))
        ax=Axis(fig[N+1,c];ti(t)...);P=Point2f[];near(x,y)=w[1]-.02<=x<=w[2]+.02 && w[3]-.02<=y<=w[4]+.02
        for (x,y) in ((R.x,R.y),(R.xs,R.ys)),(di,dj) in ((1,0),(0,1)),j in 1:size(x,2)-dj,i in 1:size(x,1)-di
            ((di==1 ? (j-1)%s : (i-1)%s)==0 && (near(x[i,j],y[i,j]) || near(x[i+di,j+dj],y[i+di,j+dj]))) && push!(P,Point2f(x[i,j],y[i,j]),Point2f(x[i+di,j+dj],y[i+di,j+dj]))
        end
        linesegments!(ax,P;color=("#1b64be",.85),linewidth=.7);solid!(ax,R);limits!(ax,w...);hidedecorations!(ax)
    end
end
rowsize!(fig.layout,N+1,Relative(.17))
Colorbar(fig[N+2,1:2];vertical=false,colormap=SPEED,colorrange=(0.,2.),label="Speed over the free-stream speed",ticks=0:.5:2,width=Relative(.45),height=22,labelcolor=GREY,ticklabelcolor=GREY,labelsize=26,ticklabelsize=24)
Label(fig[N+3,1:2],ARGS[5];fontsize=26,color=GREY,halign=:left,justification=:left,tellwidth=false);rowgap!(fig.layout,14);save(ARGS[3],fig;px_per_unit=1);println("saved")
