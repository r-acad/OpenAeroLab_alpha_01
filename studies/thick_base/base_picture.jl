# The flow behind thick rear edges with the mesh, two runs of the app side by side.
#   julia --startup-file=no --project=<repo>/third_party/JXfoil base_picture.jl <repo> <out.png> <title> <folder 1> <name 1> <folder 2> <name 2> <note>
using CairoMakie,Printf,TOML
include(joinpath(ARGS[1],"apps","airfoil_web","src","protocol.jl"));const IO_=AirfoilWire
let s=replace(read(joinpath(@__DIR__,"..","steady_solver","plot_ch.jl"),String),"\r\n"=>"\n")            # the colours, the node averages, the raster, the streamline
    a=first(findfirst("const INK",s));b=first(findfirst("wall(D)=",s));include_string(Main,s[a:b-1])
end
function load(D)
    R=TOML.parsefile(joinpath(D,"result.toml"));al=R["alpha_deg"];M=IO_.decode(read(joinpath(D,"mesh_full.msgpack")),:msgpack);N=M["foil_surface_cells"];W=M["wake_cells_per_side"]
    B=map(M["blocks"]) do b
        ni,nj=b["ni"],b["nj"];Q=IO_.decode(read(joinpath(D,"field_$(b["id"])_full.msgpack")),:msgpack)["samples"];g(k)=reshape(Float64.(b[k]),ni,nj);f(k)=nodes(reshape(Float64.(Q[k]),ni-1,nj-1))
        xy=turn.(g("x"),g("y"),al);uv=turn.(f("u"),f("v"),al);u,v=first.(uv),last.(uv);wall=b["id"]=="C" ? CartesianIndices((W+1:W+N+1,1:1)) : CartesianIndices((1:1,1:nj));u[wall].=0;v[wall].=0
        (;id=b["id"],x=first.(xy),y=last.(xy),u,v)
    end
    C=B[findfirst(b->b.id=="C",B)];foil=[Point2f(C.x[i,1],C.y[i,1]) for i in W+1:W+N+1];(;B,foil,cl=R["cl"],cd=R["cd"],outcome=R["outcome"],al)
end
const fig=Figure(size=(2120,1560),backgroundcolor=:white);Label(fig[0,1:2],ARGS[3];fontsize=40,font=:bold,halign=:left,tellwidth=false)
for c in 1:2
    d=load(ARGS[2c+2]);println(ARGS[2c+3],": ",d.outcome," CL ",d.cl," CD ",d.cd);bl=[(b.x,b.y,(hypot.(b.u,b.v),b.u,b.v)) for b in d.B]
    ax(r,s)=Axis(fig[r,c];aspect=DataAspect(),title=s,titlealign=:left,titlefont=:regular,titlesize=28)
    w=(-.25,1.45,-.42,.36);a=ax(1,@sprintf("%s: lift %.3f, drag %.4f",ARGS[2c+3],d.cl,d.cd));xs,ys,A=raster(bl,w,1000);heatmap!(a,xs,ys,A[1];colormap=SPEED,colorrange=(0.,2.),nan_color=:white)
    for y0 in range(w[3],w[4],length=24)[2:end-1];lines!(a,streamline(xs,ys,A[2],A[3],w[1]+.004*(w[2]-w[1]),y0);color=(INK,.38),linewidth=1.3);end
    m=(d.foil[1]+d.foil[end])/2;z=(m[1]-.025,m[1]+.055,m[2]-.024,m[2]+.024);b=ax(2,"Behind the rear edge, with every eighth mesh line");xs,ys,A=raster(bl,z,1000);heatmap!(b,xs,ys,A[1];colormap=SPEED,colorrange=(0.,2.),nan_color=:white)
    for q in d.B,(k,X) in ((1,1:8:size(q.x,1)),(2,1:8:size(q.x,2))),n in X
        P=k==1 ? Point2f.(q.x[n,:],q.y[n,:]) : Point2f.(q.x[:,n],q.y[:,n]);any(p->z[1]-.02<p[1]<z[2]+.02 && z[3]-.02<p[2]<z[4]+.02,P) && lines!(b,P;color=("#123a6b",.30),linewidth=.7)
    end
    for (x0,y0) in Iterators.product((m[1]+.004,m[1]+.009,m[1]+.03),range(d.foil[1][2],d.foil[end][2],length=6)[2:5]);lines!(b,streamline(xs,ys,A[2],A[3],x0,y0);color=INK,linewidth=1.6);end
    for (q,l) in ((a,w),(b,z));poly!(q,d.foil;color="#d9d9d9",strokecolor=INK,strokewidth=1.8);limits!(q,l...);hidedecorations!(q);end;hidespines!(a)
end
Colorbar(fig[3,1:2];colormap=SPEED,colorrange=(0.,2.),vertical=false,label="Speed over the free-stream speed",width=Relative(.5),flipaxis=true,labelcolor="#666666");Label(fig[4,1:2],ARGS[8];color="#666666",halign=:left,tellwidth=false)
rowsize!(fig.layout,1,Auto(false,.78));rowgap!(fig.layout,18);save(ARGS[2],fig;px_per_unit=1);println(ARGS[2])
