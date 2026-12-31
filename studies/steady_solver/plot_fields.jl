# Mesh and flow-field pictures from export_fields.jl's file. The flow comes from the left: the section is turned nose-up by its angle.
#   julia --startup-file=no --project=<repo>/third_party/JXfoil plot_fields.jl <fields.jls> <output folder> <stamp>
using CairoMakie,Serialization,Printf
const D=open(deserialize,ARGS[1]);const OUT=ARGS[2];const STAMP=ARGS[3];const X=D["X"];const Y=D["Y"];const NI,NJ=size(X).-1
const NW=D["NIW"];const NF=D["NIF"];const WALL=NW+1:NW+NF+1
const INK,GREY="#191919","#666666";set_theme!(fontsize=22,textcolor=INK,fonts=(regular="Segoe UI",bold="Segoe UI Bold"))
const BLUES=cgrad(["#ffffff","#cce3fd","#84b9f3","#338ced","#1b64be","#0e3d7e","#071f40"],[0.,.02,.08,.2,.45,.75,1.])      # steeper at the low end
const SPEED=cgrad(["#8a2f05","#d9541a","#f6a47d","#efefef","#84b9f3","#257de0","#0e3d7e"])          # slower than the stream | the stream | faster
const Z=.1/1.3;const REV=cgrad(["#a83a08","#f47230","#ffffff","#b6d5f8","#519ced","#1757ac"],[0.,.5Z,Z,.35,.65,1.]);const REV2=cgrad(["#a83a08","#f47230","#b9b9b9","#84b9f3","#338ced","#0f4a96"],[0.,.6Z,Z,.35,.65,1.])      # zero at Z
"Cell values to nodes (the mean of the cells around a node)."
function nodes(c)
    n=zeros(NI+1,NJ+1);w=zeros(NI+1,NJ+1)
    for j in 1:NJ,i in 1:NI,(a,b) in ((i,j),(i+1,j),(i,j+1),(i+1,j+1));n[a,b]+=c[i,j];w[a,b]+=1;end
    n./w
end
turn(x,y,al)=(x*cosd(al)+y*sind(al),-x*sind(al)+y*cosd(al))
"Node fields F on the picture's grid of W x H points over the window (x0,x1,y0,y1), linear on two triangles per cell; NaN off the mesh."
function raster(xn,yn,F,win,W)
    x0,x1,y0,y1=win;h=(x1-x0)/W;H=round(Int,(y1-y0)/h);out=[fill(NaN,W,H) for _ in F]
    function tri(a,b,c)
        xa,ya=xn[a],yn[a];xb,yb=xn[b],yn[b];xc,yc=xn[c],yn[c];det=(xb-xa)*(yc-ya)-(xc-xa)*(yb-ya);det==0 && return
        for q in max(1,ceil(Int,(min(ya,yb,yc)-y0)/h+.5)):min(H,floor(Int,(max(ya,yb,yc)-y0)/h+.5)),p in max(1,ceil(Int,(min(xa,xb,xc)-x0)/h+.5)):min(W,floor(Int,(max(xa,xb,xc)-x0)/h+.5))
            x=x0+(p-.5)*h;y=y0+(q-.5)*h;s=((x-xa)*(yc-ya)-(xc-xa)*(y-ya))/det;t=((xb-xa)*(y-ya)-(x-xa)*(yb-ya))/det
            (s>=-1e-9 && t>=-1e-9 && s+t<=1+1e-9) || continue
            for k in eachindex(F);out[k][p,q]=(1-s-t)*F[k][a]+s*F[k][b]+t*F[k][c];end
        end
    end
    for j in 1:NJ,i in 1:NI
        a,b,c,d=CartesianIndex(i,j),CartesianIndex(i+1,j),CartesianIndex(i+1,j+1),CartesianIndex(i,j+1)
        (max(xn[a],xn[b],xn[c],xn[d])<x0 || min(xn[a],xn[b],xn[c],xn[d])>x1 || max(yn[a],yn[b],yn[c],yn[d])<y0 || min(yn[a],yn[b],yn[c],yn[d])>y1) && continue
        tri(a,b,c);tri(a,c,d)
    end
    range(x0+h/2,step=h,length=W),range(y0+h/2,step=h,length=H),out
end
"A streamline through (x,y) both ways on the rastered velocity."
function streamline(xs,ys,u,v,x,y)
    h=step(xs);at(A,p,q)=(a=(p-xs[1])/h+1;b=(q-ys[1])/h+1;i=floor(Int,a);j=floor(Int,b);(1<=i<length(xs) && 1<=j<length(ys)) || return NaN;s=a-i;t=b-j;(1-s)*(1-t)*A[i,j]+s*(1-t)*A[i+1,j]+(1-s)*t*A[i,j+1]+s*t*A[i+1,j+1])
    function go(sg)
        pts=Point2f[];p,q=x,y
        for _ in 1:40length(xs)
            a,b=at(u,p,q),at(v,p,q);r=hypot(a,b);(isfinite(r) && r>1e-4) || break
            pm,qm=p+sg*h*a/r/2*1.0,q+sg*h*b/r/2;a,b=at(u,pm,qm),at(v,pm,qm);r=hypot(a,b);(isfinite(r) && r>1e-4) || break
            p+=sg*h*a/r;q+=sg*h*b/r;push!(pts,Point2f(p,q))
            length(pts)>30 && hypot(p-x,q-y)<4h && break          # a closed path: once round
        end
        pts
    end
    vcat(reverse(go(-1)),[Point2f(x,y)],go(1))
end
struct Run;al;r;x;y;foil;end
function prepare(r)
    al=r["alpha"];xy=turn.(X,Y,al);x=first.(xy);y=last.(xy);Run(al,r,x,y,[Point2f(x[i,1],y[i,1]) for i in WALL])
end
const RUNS=[prepare(r) for r in D["runs"]]
bare!(ax)=(hidedecorations!(ax);hidespines!(ax))
"One field of every run, one above the other."
function stack(name,title,note,field,cmap,range_,cblabel,ticks;win=(-.45,1.75,-.5,.42),lines=true)
    W=1500;fig=Figure(size=(1640,2230),backgroundcolor=:white);Label(fig[0,1:2],title;fontsize=36,font=:bold,halign=:left,tellwidth=false)
    for (k,R) in enumerate(RUNS)
        u=nodes(R.r["u"]);v=nodes(R.r["v"]);uv=turn.(u,v,R.al);u=first.(uv);v=last.(uv);u[WALL,1].=0;v[WALL,1].=0
        xs,ys,A=raster(R.x,R.y,(field(R),u,v),win,W)
        ax=Axis(fig[k,1];aspect=DataAspect(),title=@sprintf("%g degrees:  lift coefficient %.3f,  drag coefficient %.4f",R.al,R.r["CL"],R.r["CD"]),titlealign=:left,titlefont=:regular,titlesize=25)
        heatmap!(ax,xs,ys,A[1];colormap=cmap,colorrange=range_,nan_color=:white)
        if lines
            for y0 in range(win[3]+.02,win[4]-.02,length=30);s=streamline(xs,ys,A[2],A[3],win[1]+.02,y0);lines!(ax,s;color=(INK,.38),linewidth=1.3);end
        end
        poly!(ax,R.foil;color="#d9d9d9",strokecolor=INK,strokewidth=1.5);limits!(ax,win...);bare!(ax)
    end
    Colorbar(fig[1:length(RUNS),2];colormap=cmap,colorrange=range_,label=cblabel,ticks,height=Relative(.6),width=26,labelcolor=GREY,ticklabelcolor=GREY)
    Label(fig[length(RUNS)+1,1:2],note;fontsize=21,color=GREY,halign=:left,justification=:left,tellwidth=false);rowgap!(fig.layout,12)
    save(joinpath(OUT,"$(name)_$STAMP.png"),fig;px_per_unit=1);println(name)
end
"Mesh lines inside a window, every `s`-th one."
function drawmesh!(ax,win,s;lw=.7)
    x0,x1,y0,y1=win;P=Point2f[];near(x,y)=x0-.05(x1-x0)<=x<=x1+.05(x1-x0) && y0-.05(y1-y0)<=y<=y1+.05(y1-y0)
    for j in 1:s:NJ+1,i in 1:NI;(near(X[i,j],Y[i,j]) || near(X[i+1,j],Y[i+1,j])) && push!(P,Point2f(X[i,j],Y[i,j]),Point2f(X[i+1,j],Y[i+1,j]));end
    for i in 1:s:NI+1,j in 1:NJ;(near(X[i,j],Y[i,j]) || near(X[i,j+1],Y[i,j+1])) && push!(P,Point2f(X[i,j],Y[i,j]),Point2f(X[i,j+1],Y[i,j+1]));end
    linesegments!(ax,P;color=("#1b64be",.85),linewidth=lw);poly!(ax,[Point2f(X[i,1],Y[i,1]) for i in WALL];color="#d9d9d9",strokecolor=INK,strokewidth=1.6);limits!(ax,win...);hidedecorations!(ax)
end
let fig=Figure(size=(1800,1960),backgroundcolor=:white)
    Label(fig[0,1:2],@sprintf("The Lab mesh: %d by %d, %s cells",NI,NJ,replace(string(NI*NJ),r"(?<=\d)(?=(\d{3})+$)"=>","));fontsize=36,font=:bold,halign=:left,tellwidth=false)
    ti(s)=(;title=s,titlealign=:left,titlefont=:regular,titlesize=25,aspect=DataAspect())
    drawmesh!(Axis(fig[1,1:2];ti("Whole section (every second line)")...),(-.35,1.6,-.45,.45),2;lw=.6)
    drawmesh!(Axis(fig[2,1];ti("Leading edge (every line)")...),(-.02,.08,-.05,.05),1);drawmesh!(Axis(fig[2,2];ti("Trailing edge and the wake (every line)")...),(.93,1.03,-.05,.05),1)
    Label(fig[3,1:2],@sprintf("NACA 0012 with a closed trailing edge. %d cells round the section, %d along each side of the wake, %d outwards.",NF,NW,NJ);fontsize=21,color=GREY,halign=:left,tellwidth=false)
    rowsize!(fig.layout,1,Relative(.44));save(joinpath(OUT,"mesh_$STAMP.png"),fig;px_per_unit=1);println("mesh")
end
stack("speed","Speed and streamlines","White-grey is the free-stream speed, blue is faster, orange is slower. Reynolds number 6 million, turbulent from the nose.",R->(s=nodes(hypot.(R.r["u"],R.r["v"]));s[WALL,1].=0;s),SPEED,(0.,2.),"Speed over the free-stream speed",0:.5:2)
stack("pressure","Pressure","Blue is suction, orange is above the free-stream pressure. The suction peak at the nose goes beyond the scale.",R->nodes(-2 .*R.r["p"]),SPEED,(-1.5,1.50),"Minus the pressure coefficient",-1.5:.5:1.5;lines=false)
const MUTMAX=let q=0.;for R in RUNS,j in 1:NJ,i in 1:NI;x,y=R.x[i,j],R.y[i,j];-.45<=x<=1.75 && -.5<=y<=.42 && (q=max(q,R.r["mut"][i,j]/D["mu"]));end;println("largest eddy viscosity ratio in the window ",q);1000round(q/1000);end
stack("turbulence","Turbulence: boundary layer and wake","The turbulent mixing in the boundary layer and the wake. It grows quickly once the flow starts to separate from the upper side.",R->nodes(R.r["mut"])./D["mu"],BLUES,(0.,MUTMAX),"Eddy viscosity over the viscosity of the fluid",0:1000:MUTMAX;lines=false)
# the separated region of the last run, close up
let R=RUNS[end],win=(.42,1.32,-.42,-.06),fig=Figure(size=(1800,1660),backgroundcolor=:white)
    Label(fig[0,1:2],@sprintf("The separated flow at %g degrees, close up",R.al);fontsize=36,font=:bold,halign=:left,tellwidth=false)
    u=nodes(R.r["u"]);v=nodes(R.r["v"]);uv=turn.(u,v,R.al);u=first.(uv);v=last.(uv);u[WALL,1].=0;v[WALL,1].=0
    xs,ys,A=raster(R.x,R.y,(u,u,v),win,1700)
    ax=Axis(fig[1,1];aspect=DataAspect(),title="Speed along the stream, with streamlines",titlealign=:left,titlefont=:regular,titlesize=25)
    heatmap!(ax,xs,ys,A[1];colormap=REV,colorrange=(-.1,1.2),nan_color=:white)
    for y0 in range(win[3]+.01,win[4]-.005,length=22);lines!(ax,streamline(xs,ys,A[2],A[3],win[1]+.01,y0);color=(INK,.45),linewidth=1.4);end
    te=R.foil[1];for (dx,dy) in ((.0,.015),(.0,.022),(-.01,.03),(.0,.04),(-.03,.055),(-.05,.075),(.06,.035));lines!(ax,streamline(xs,ys,A[2],A[3],te[1]+dx,te[2]+dy);color=(INK,.8),linewidth=1.6);end
    poly!(ax,R.foil;color="#d9d9d9",strokecolor=INK,strokewidth=1.6);limits!(ax,win...);bare!(ax)
    Colorbar(fig[1,2];colormap=REV,colorrange=(-.1,1.2),label="Stream-wise speed over the free-stream speed",ticks=[-.1,0,.2,.4,.6,.8,1.,1.2],height=Relative(.8),width=24,labelcolor=GREY,ticklabelcolor=GREY)
    ax=Axis(fig[2,1];aspect=DataAspect(),title="The mesh there (every line), coloured by the same speed",titlealign=:left,titlefont=:regular,titlesize=25)
    P=Point2f[];C=Float64[];near(i,j)=win[1]-.03<=R.x[i,j]<=win[2]+.03 && win[3]-.03<=R.y[i,j]<=win[4]+.03
    for (di,dj) in ((1,0),(0,1)),j in 1:NJ+1-dj,i in 1:NI+1-di;near(i,j) || continue;push!(P,Point2f(R.x[i,j],R.y[i,j]),Point2f(R.x[i+di,j+dj],R.y[i+di,j+dj]));push!(C,u[i,j],u[i+di,j+dj]);end
    linesegments!(ax,P;color=C,colormap=REV2,colorrange=(-.1,1.2),linewidth=.7);poly!(ax,R.foil;color="#d9d9d9",strokecolor=INK,strokewidth=1.6);limits!(ax,win...);hidedecorations!(ax)
    Label(fig[3,1:2],@sprintf("Orange flows backwards. The strongest backward speed is %.2f of the free stream.",-minimum(filter(isfinite,A[1])));fontsize=21,color=GREY,halign=:left,tellwidth=false)
    save(joinpath(OUT,"separation_$STAMP.png"),fig;px_per_unit=1);println("separation, least stream-wise speed ",minimum(filter(isfinite,A[1])))
end
