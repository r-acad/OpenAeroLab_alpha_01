# Mesh and flow-field pictures of the blunt-edge and flap solutions (export_ch.jl).
#   julia --startup-file=no --project=<repo>/third_party/JXfoil plot_ch.jl <clean.jls> <flap.jls> <output folder> <stamp>
using CairoMakie,Serialization,Printf
const CLEAN=open(deserialize,ARGS[1]);const FLAP=open(deserialize,ARGS[2]);const OUT=ARGS[3];const STAMP=ARGS[4]
const INK,GREY="#191919","#666666";set_theme!(fontsize=22,textcolor=INK,fonts=(regular="Segoe UI",bold="Segoe UI Bold"))
const SPEED=cgrad(["#8a2f05","#d9541a","#f6a47d","#efefef","#84b9f3","#257de0","#0e3d7e"])
const Z=.4/1.6;const REV=cgrad(["#a83a08","#f47230","#ffffff","#b6d5f8","#519ced","#1757ac"],[0.,.5Z,Z,.45,.72,1.])
turn(x,y,al)=(x*cosd(al)+y*sind(al),-x*sind(al)+y*cosd(al))
function nodes(c)
    NI,NJ=size(c);n=zeros(NI+1,NJ+1);w=zeros(NI+1,NJ+1)
    for j in 1:NJ,i in 1:NI,(a,b) in ((i,j),(i+1,j),(i,j+1),(i+1,j+1));n[a,b]+=c[i,j];w[a,b]+=1;end
    n./w
end
"Node fields of both blocks on the picture's grid over the window, linear on two triangles per cell; NaN off the mesh."
function raster(blocks,win,W)
    x0,x1,y0,y1=win;h=(x1-x0)/W;H=round(Int,(y1-y0)/h);nf=length(blocks[1][3]);out=[fill(NaN,W,H) for _ in 1:nf]
    for (xn,yn,F) in blocks
        function tri(a,b,c)
            xa,ya=xn[a],yn[a];xb,yb=xn[b],yn[b];xc,yc=xn[c],yn[c];det=(xb-xa)*(yc-ya)-(xc-xa)*(yb-ya);det==0 && return
            for q in max(1,ceil(Int,(min(ya,yb,yc)-y0)/h+.5)):min(H,floor(Int,(max(ya,yb,yc)-y0)/h+.5)),p in max(1,ceil(Int,(min(xa,xb,xc)-x0)/h+.5)):min(W,floor(Int,(max(xa,xb,xc)-x0)/h+.5))
                x=x0+(p-.5)*h;y=y0+(q-.5)*h;s=((x-xa)*(yc-ya)-(xc-xa)*(y-ya))/det;t=((xb-xa)*(y-ya)-(x-xa)*(yb-ya))/det
                (s>=-1e-9 && t>=-1e-9 && s+t<=1+1e-9) || continue
                for k in 1:nf;out[k][p,q]=(1-s-t)*F[k][a]+s*F[k][b]+t*F[k][c];end
            end
        end
        for j in 1:size(xn,2)-1,i in 1:size(xn,1)-1
            a,b,c,d=CartesianIndex(i,j),CartesianIndex(i+1,j),CartesianIndex(i+1,j+1),CartesianIndex(i,j+1)
            (max(xn[a],xn[b],xn[c],xn[d])<x0 || min(xn[a],xn[b],xn[c],xn[d])>x1 || max(yn[a],yn[b],yn[c],yn[d])<y0 || min(yn[a],yn[b],yn[c],yn[d])>y1) && continue
            tri(a,b,c);tri(a,c,d)
        end
    end
    range(x0+h/2,step=h,length=W),range(y0+h/2,step=h,length=H),out
end
function streamline(xs,ys,u,v,x,y)
    h=step(xs);at(A,p,q)=(a=(p-xs[1])/h+1;b=(q-ys[1])/h+1;i=floor(Int,a);j=floor(Int,b);(1<=i<length(xs) && 1<=j<length(ys)) || return NaN;s=a-i;t=b-j;(1-s)*(1-t)*A[i,j]+s*(1-t)*A[i+1,j]+(1-s)*t*A[i,j+1]+s*t*A[i+1,j+1])
    function go(sg)
        pts=Point2f[];p,q=x,y;last_=NaN;turned=0.0
        for _ in 1:12length(xs)
            a,b=at(u,p,q),at(v,p,q);r=hypot(a,b);(isfinite(r) && r>1e-3) || break
            pm,qm=p+sg*h*a/r/2,q+sg*h*b/r/2;a,b=at(u,pm,qm),at(v,pm,qm);r=hypot(a,b);(isfinite(r) && r>1e-3) || break
            p+=sg*h*a/r;q+=sg*h*b/r;push!(pts,Point2f(p,q))
            g=atan(b,a);isnan(last_) || (turned+=rem2pi(g-last_,RoundNearest));last_=g;abs(turned)>1.02pi && break          # at most half a turn each way
            length(pts)>30 && hypot(p-x,q-y)<2h && break
        end
        pts
    end
    vcat(reverse(go(-1)),[Point2f(x,y)],go(1))
end
wall(D)=D["NIW"]+1:D["NIW"]+D["NIF"]+1
struct Run;D;r;al;x;y;xs;ys;foil;flap;u;v;us;vs;end
function prepare(D,r)
    al=r["alpha"];t(X,Y)=(q=turn.(X,Y,al);(first.(q),last.(q)));x,y=t(D["X"],D["Y"]);xs,ys=t(D["Xs"],D["Ys"])
    f=D["flap"]===nothing ? Point2f[] : [Point2f(x[c[2],j],y[c[2],j]) for c in D["flap"] for j in c[3]:c[4]+1]
    vel(k)=(q=turn.(nodes(r["u"][k]),nodes(r["v"][k]),al);(first.(q),last.(q)));u,v=vel(1);us,vs=vel(2);u[wall(D),1].=0;v[wall(D),1].=0;us[1,:].=0;vs[1,:].=0
    if D["flap"]!==nothing;for c in D["flap"];u[c[2],c[3]:c[4]+1].=0;v[c[2],c[3]:c[4]+1].=0;end;end
    # the shared lines of the two blocks: one value (the strip's first and last line and the C block's first, on each side of the wake)
    n=D["NIW"];for i in 2:size(xs,1),(js,ic) in ((1,n+1-(i-1)),(size(xs,2),n+D["NIF"]+i))
        ok=1<=ic<=size(x,1);ok || continue
        jj=hypot(x[ic,1]-xs[i,js],y[ic,1]-ys[i,js])<1e-9 ? js : hypot(x[ic,1]-xs[i,end+1-js],y[ic,1]-ys[i,end+1-js])<1e-9 ? size(xs,2)+1-js : 0;jj==0 && continue
        for (A,B) in ((u,us),(v,vs));q=(A[ic,1]+B[i,jj])/2;A[ic,1]=q;B[i,jj]=q;end
    end
    Run(D,r,al,x,y,xs,ys,[Point2f(x[i,1],y[i,1]) for i in wall(D)],f,u,v,us,vs)
end
const C4,C14,C16=[prepare(CLEAN,r) for r in CLEAN["runs"]];const G4=prepare(FLAP,FLAP["runs"][1])
bare!(ax)=(hidedecorations!(ax);hidespines!(ax))
body!(ax,R;lw=3.5)=(poly!(ax,R.foil;color="#d9d9d9",strokecolor=INK,strokewidth=1.6);isempty(R.flap) || lines!(ax,R.flap;color=INK,linewidth=lw))
blocks(R,f,g)=((R.x,R.y,(f,R.u,R.v)),(R.xs,R.ys,(g,R.us,R.vs)))
save_(name,fig)=(save(joinpath(OUT,"$(name)_$STAMP.png"),fig;px_per_unit=1);println(name))
# ---- meshes
function mesh!(ax,D,win;s=1,lw=.7)
    x0,x1,y0,y1=win
    for (X,Y,c) in ((D["X"],D["Y"],"#1b64be"),(D["Xs"],D["Ys"],"#d9541a"))
        P=Point2f[];mx=.05(x1-x0);near(a,b)=!(max(X[a],X[b])<x0-mx || min(X[a],X[b])>x1+mx || max(Y[a],Y[b])<y0-mx || min(Y[a],Y[b])>y1+mx);A,B=size(X)
        for j in 1:s:B,i in 1:A-1;a,b=CartesianIndex(i,j),CartesianIndex(i+1,j);near(a,b) && push!(P,Point2f(X[a],Y[a]),Point2f(X[b],Y[b]));end
        for i in 1:s:A,j in 1:B-1;a,b=CartesianIndex(i,j),CartesianIndex(i,j+1);near(a,b) && push!(P,Point2f(X[a],Y[a]),Point2f(X[b],Y[b]));end
        linesegments!(ax,P;color=(c,.85),linewidth=lw)
    end
    W=wall(D);poly!(ax,[Point2f(D["X"][i,1],D["Y"][i,1]) for i in W];color="#d9d9d9",strokecolor=INK,strokewidth=1.6)
    D["flap"]===nothing || for c in D["flap"];lines!(ax,[Point2f(D["X"][c[2],j],D["Y"][c[2],j]) for j in c[3]:c[4]+1];color=INK,linewidth=5);end
    limits!(ax,win...);hidedecorations!(ax)
end
ti(s)=(;title=s,titlealign=:left,titlefont=:regular,titlesize=25,aspect=DataAspect())
let D=FLAP,W=wall(D),n=replace(string(D["nc"]),r"(?<=\d)(?=(\d{3})+$)"=>","),fig=Figure(size=(1800,2020),backgroundcolor=:white)
    x1=D["X"][W[1],1];y1=D["Y"][W[1],1]
    Label(fig[0,1:2],"The mesh round a wing section with a Gurney flap: $n cells";fontsize=36,font=:bold,halign=:left,tellwidth=false)
    mesh!(Axis(fig[1,1:2];ti("Whole section (every fourth line)")...),D,(-.3,1.5,-.4,.43);s=4,lw=.6)
    mesh!(Axis(fig[2,1];ti("Trailing edge and flap (every second line)")...),D,(x1-.035,x1+.045,y1-.042,y1+.038);s=2,lw=.6)
    mesh!(Axis(fig[2,2];ti("The flap and the blunt edge, closer (every line)")...),D,(x1-.006,x1+.010,y1-.012,y1+.004);s=1,lw=.6)
    Label(fig[3,1:2],"NACA 4412 with its real blunt edge (0.25 % of the chord thick). Black: a flap 1 % of the chord high, as a thin plate.\nBlue: the mesh round the section. Orange: the separate block of cells behind the blunt edge.";fontsize=21,color=GREY,halign=:left,justification=:left,tellwidth=false)
    rowsize!(fig.layout,1,Relative(.43));save_("ch_mesh",fig)
end
# ---- speed, clean and with the flap, at the same angle
function field!(fig,k,R,f,g,cmap,rg,title;win,W=1500,seeds=30,lines=true)
    xs,ys,A=raster(blocks(R,f,g),win,W);ax=Axis(fig[k...];ti(title)...);heatmap!(ax,xs,ys,A[1];colormap=cmap,colorrange=rg,nan_color=:white)
    lines && for y0 in range(win[3]+.01(win[4]-win[3]),win[4]-.01(win[4]-win[3]),length=seeds);lines!(ax,streamline(xs,ys,A[2],A[3],win[1]+.01(win[2]-win[1]),y0);color=(INK,.38),linewidth=1.3);end
    body!(ax,R);limits!(ax,win...);bare!(ax);ax,xs,ys,A
end
cap(R,s)=@sprintf("%s, %g degrees:  lift coefficient %.3f,  drag coefficient %.4f",s,R.al,R.r["CL"],R.r["CD"])
let fig=Figure(size=(1640,1640),backgroundcolor=:white),win=(-.4,1.7,-.45,.4)
    Label(fig[0,1:2],"What a small flap does: speed and streamlines";fontsize=36,font=:bold,halign=:left,tellwidth=false)
    for (k,R,s) in ((1,C4,"Plain section"),(2,G4,"With a 1 % flap"));field!(fig,(k,1),R,hypot.(R.u,R.v),hypot.(R.us,R.vs),SPEED,(0.,2.),cap(R,s);win);end
    Colorbar(fig[1:2,2];colormap=SPEED,colorrange=(0.,2.),label="Speed over the free-stream speed",ticks=0:.5:2,height=Relative(.6),width=26,labelcolor=GREY,ticklabelcolor=GREY)
    Label(fig[3,1:2],@sprintf("NACA 4412, Reynolds number 3 million, turbulent from the nose. The flap adds %.2f of lift at the same angle.",G4.r["CL"]-C4.r["CL"]);fontsize=21,color=GREY,halign=:left,tellwidth=false);save_("ch_speed",fig)
end
# ---- behind the edge and the flap
let fig=Figure(size=(1800,1130),backgroundcolor=:white)
    Label(fig[0,1:3],"Behind the edge, close up: the flow turns back on itself";fontsize=36,font=:bold,halign=:left,tellwidth=false)
    for (k,R,s) in ((1,C4,"Plain blunt edge"),(2,G4,"With the 1 % flap"))
        te=R.foil[1];win=(te[1]-.022,te[1]+.038,te[2]-.034,te[2]+.026)
        ax,xs,ys,A=field!(fig,(1,k),R,R.u,R.us,REV,(-.4,1.2),s*" ($(round(Int,R.al)) degrees)";win,W=1100,seeds=26)
        if !isempty(R.flap)
            for (dx,dy) in ((.0095,-.0045),(.0095,-.0063),(.0095,-.0080),(.006,-.0035),(.014,-.0115),(.017,-.0125),(.010,-.0125),(-.003,-.0015),(-.006,-.0012),(-.004,-.004),(-.009,-.002));lines!(ax,streamline(xs,ys,A[2],A[3],te[1]+dx,te[2]+dy);color=(INK,.75),linewidth=1.5);end
        else
            for (dx,dy) in ((.0008,.0006),(.0012,.0018),(.0018,.0012));lines!(ax,streamline(xs,ys,A[2],A[3],te[1]+dx,te[2]+dy);color=(INK,.75),linewidth=1.5);end
        end
        println(s," least stream-wise speed ",minimum(filter(isfinite,A[1])))
    end
    Colorbar(fig[1,3];colormap=REV,colorrange=(-.4,1.2),label="Stream-wise speed over the free-stream speed",ticks=-.4:.2:1.2,height=Relative(.8),width=24,labelcolor=GREY,ticklabelcolor=GREY)
    Label(fig[2,1:3],"Orange flows backwards. Both pictures show 6 % of the chord.";fontsize=21,color=GREY,halign=:left,tellwidth=false);save_("ch_edge",fig)
end
# ---- towards stall
let fig=Figure(size=(1640,1700),backgroundcolor=:white),win=(-.4,1.7,-.55,.4)
    Label(fig[0,1:2],"Close to stall: the flow leaves the upper side";fontsize=36,font=:bold,halign=:left,tellwidth=false)
    for (k,R) in ((1,C14),(2,C16))
        ax,xs,ys,A=field!(fig,(k,1),R,R.u,R.us,REV,(-.4,1.2),cap(R,"NACA 4412");win);te=R.foil[1]
        for (dx,dy) in ((.0,.02),(-.02,.03),(-.05,.05),(-.08,.05),(.03,.03));lines!(ax,streamline(xs,ys,A[2],A[3],te[1]+dx,te[2]+dy);color=(INK,.7),linewidth=1.5);end
        println(R.al," least stream-wise speed ",minimum(filter(isfinite,A[1])))
    end
    Colorbar(fig[1:2,2];colormap=REV,colorrange=(-.4,1.2),label="Stream-wise speed over the free-stream speed (the scale ends at 1.2)",ticks=-.4:.2:1.2,height=Relative(.7),width=24,labelcolor=GREY,ticklabelcolor=GREY)
    Label(fig[3,1:2],"Orange flows backwards. From 14 to 16 degrees the lift stops growing and the drag rises by about 60 %.";fontsize=21,color=GREY,halign=:left,tellwidth=false);save_("ch_stall",fig)
end
