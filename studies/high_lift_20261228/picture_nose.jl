# picture_nose.jl <repo> <out.png> <title> <note> <section.dat> <hinge> <height> <mesh folder>:<angle> <mesh folder>:<angle> : a section with its control turned two ways, the control drawn whole with its round nose, and the mesh on the part of the nose that comes into view
#   julia --startup-file=no --project=<repo>/third_party/JXfoil picture_nose.jl ...   (LUDWIG_PRIVATE_ROOT as for the page; folders with mesh_full.msgpack)
include(joinpath(ARGS[1],"apps","airfoil_web","src","server.jl")); using CairoMakie,Printf; const A=AirfoilWeb; const C=A.ControlSurface; const IO_=A.AirfoilWire
const INK=colorant"#1a1a19"; const LINE=colorant"#2a6fbb"; const FIX=colorant"#dcdcda"; const CTL=colorant"#a9c9ec"; const ARC=colorant"#c2571a"
r=[parse.(Float64,split(l)) for l in readlines(ARGS[5])[2:end] if !isempty(strip(l))]; const XH=parse(Float64,ARGS[6]); const HT=parse(Float64,ARGS[7])
const FOIL=C.section(Dict{String,Any}("kind"=>"dat","id"=>basename(ARGS[5]),"coordinates"=>Dict("x"=>first.(r),"y"=>last.(r))))
rot(p,H,d)=((s,c)=sincosd(-d); Point2f(H[1]+c*(p[1]-H[1])-s*(p[2]-H[2]),H[2]+s*(p[1]-H[1])+c*(p[2]-H[2])))
fig=Figure(size=(2100,1560),backgroundcolor=:white); Label(fig[0,1:2],ARGS[3];fontsize=40,font=:bold,halign=:left,tellwidth=false)
for c in 1:2
    a=ARGS[7+c]; i=findlast(':',a); D=a[1:i-1]; d=parse(Float64,a[i+1:end]); ct=Dict{String,Any}("hinge"=>XH,"angle_deg"=>d,"height"=>HT); f,q,_=C.deflected(FOIL,ct); X,Y=C.outline(FOIL,ct); H=q.hinge
    x,y=C.refined(C.JX._ensure_counterclockwise(Float64.(FOIL.x),Float64.(FOIL.y))...); le=argmin(x); up=[(x[k],y[k]) for k in 1:le if x[k]>q.upper_foot[1]]; lo=[(x[k],y[k]) for k in le:length(x) if x[k]>q.lower_foot[1]]
    au=atan(q.upper_foot[2]-H[2],q.upper_foot[1]-H[1]); al=atan(q.lower_foot[2]-H[2],q.lower_foot[1]-H[1])+2pi; t=range(au,al,length=181); R(s)=(w=(s-au)/(al-au); q.upper_radius*(1-w)+q.lower_radius*w)     # the two radii are equal with the hinge midway
    nose=[(H[1]+R(s)*cos(s),H[2]+R(s)*sin(s)) for s in t]; ctl=[rot(p,H,d) for p in vcat(up,nose,lo)]; ns=[rot(p,H,d) for p in nose]
    foot=d>0 ? q.upper_foot : q.lower_foot; rr=d>0 ? q.upper_radius : q.lower_radius; a0=atan(foot[2]-H[2],foot[1]-H[1]); view_=[Point2f(H[1]+rr*cos(s),H[2]+rr*sin(s)) for s in range(a0,a0-deg2rad(d),length=60)]
    e=2.6*max(q.upper_radius,q.lower_radius); b=Axis(fig[1,c];aspect=DataAspect(),title=@sprintf("Control %g degrees %s: round nose, radius %.1f %% of the chord",abs(d),d>0 ? "down" : "up",100rr),titlealign=:left,titlefont=:regular,titlesize=28)
    poly!(b,Point2f.(X,Y);color=FIX,strokecolor=INK,strokewidth=2.5); poly!(b,ctl;color=CTL,strokecolor=INK,strokewidth=1.2); lines!(b,ns;color=INK,linewidth=2.5); lines!(b,view_;color=ARC,linewidth=8); scatter!(b,[Point2f(H...)];color=INK,markersize=16)
    text!(b,H[1],H[2];text="  hinge",fontsize=24,align=(:left,:center),color=INK); limits!(b,H[1]-1.35e,H[1]+1.75e,H[2]-1.05e,H[2]+.95e); hidedecorations!(b); hidespines!(b)
    M=IO_.decode(read(joinpath(D,"mesh_full.msgpack")),:msgpack); g=only(z for z in M["blocks"] if z["id"]=="C"); ni,nj=g["ni"],g["nj"]; GX=reshape(Float64.(g["x"]),ni,nj); GY=reshape(Float64.(g["y"]),ni,nj); nw=M["wake_cells_per_side"]; W=nw+1:nw+M["foil_surface_cells"]+1
    m=view_[30]; z=.0125; p=Axis(fig[2,c];aspect=DataAspect(),title="The part of the nose in view, every line of the mesh",titlealign=:left,titlefont=:regular,titlesize=28); P=Point2f[]; inn(i,j)=abs(GX[i,j]-m[1])<1.6z && abs(GY[i,j]-m[2])<1.3z
    I=[i for i in 1:ni if any(j->inn(i,j),1:nj)]; J=[j for j in 1:nj if any(i->inn(i,j),1:ni)]
    for j in J; for i in minimum(I):maximum(I); push!(P,Point2f(GX[i,j],GY[i,j])); end; push!(P,Point2f(NaN,NaN)); end; for i in I; for j in minimum(J):maximum(J); push!(P,Point2f(GX[i,j],GY[i,j])); end; push!(P,Point2f(NaN,NaN)); end
    lines!(p,P;color=LINE,linewidth=.8); poly!(p,[Point2f(GX[i,1],GY[i,1]) for i in W];color=FIX,strokecolor=INK,strokewidth=2.5); lines!(p,view_;color=ARC,linewidth=7); on=[Point2f(GX[i,1],GY[i,1]) for i in W if abs(hypot(GX[i,1]-H[1],GY[i,1]-H[2])-rr)<3e-5 && (GY[i,1]-H[2])*d>0]
    scatter!(p,on;color=:white,strokecolor=INK,strokewidth=2.5,markersize=17); limits!(p,m[1]-1.5z,m[1]+1.5z,m[2]-(d>0 ? .75z : 1.15z),m[2]+(d>0 ? 1.15z : .75z)); hidedecorations!(p); hidespines!(p); println(basename(D),": ",length(on)," wall points on the arc")
end
rowsize!(fig.layout,2,Relative(.47)); Label(fig[3,1:2],ARGS[4];fontsize=26,color=colorant"#5a5a58",halign=:left,justification=:left,tellwidth=false); save(ARGS[2],fig)
