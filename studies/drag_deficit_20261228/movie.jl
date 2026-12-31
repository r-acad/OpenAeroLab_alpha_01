# movie.jl <field file> <out.png> <title> <note> <t1> <t2> ...: the flow at up to six times from unsteady_fields.jl, speed with streamlines, the stream horizontal, and the lift against time with the moments marked.
#   julia --startup-file=no --project=TEMP_DELETEABLE/st2/third_party/JXfoil movie.jl ...
using CairoMakie,Printf
let s=replace(read(joinpath(@__DIR__,"..","steady_solver","plot_fields.jl"),String),"\r\n"=>"\n");a=first(findfirst("const INK",s));b=first(findfirst("struct Run",s));include_string(Main,s[a:b-1]);end
const io=open(ARGS[1]);const nn,nc,nw=read!(io,zeros(Int64,3));const al=read(io,Float64);const X=read!(io,zeros(nn));const Y=read!(io,zeros(nn));const C=reshape(read!(io,zeros(Int32,4nc)),4,nc);const A=read!(io,zeros(Int32,nw));const B=read!(io,zeros(Int32,nw))
const FR=[];while !eof(io);t=try;read!(io,zeros(3));catch;break;end;(length(t)==3 && bytesavailable(io)>=0) || break;u=zeros(Float32,nc);v=zeros(Float32,nc);m=zeros(Float32,nc);try;read!(io,u);read!(io,v);read!(io,m);catch;break;end;push!(FR,(t=t[1],cl=t[2],cd=t[3],u,v));end
const ca,sa=cosd(al),sind(al);const x=ca .* X .+ sa .* Y;const y=ca .* Y .- sa .* X;const wall=falses(nn);wall[A].=true;wall[B].=true
nodal(q)=(s=zeros(nn);w=zeros(nn);for c in 1:nc,k in 1:4;n=C[k,c];s[n]+=q[c];w[n]+=1;end;s./=max.(w,1);s[wall].=0;s)
function rast(F,win,W);x0,x1,y0,y1=win;h=(x1-x0)/W;H=round(Int,(y1-y0)/h);o=[fill(NaN,W,H) for _ in F]
    for c in 1:nc,(i,j,k) in ((1,2,3),(1,3,4));a,b,d=C[i,c],C[j,c],C[k,c];xa,ya,xb,yb,xc,yc=x[a],y[a],x[b],y[b],x[d],y[d];(max(xa,xb,xc)<x0 || min(xa,xb,xc)>x1 || max(ya,yb,yc)<y0 || min(ya,yb,yc)>y1) && continue;D=(xb-xa)*(yc-ya)-(xc-xa)*(yb-ya);D==0 && continue
        for q in max(1,ceil(Int,(min(ya,yb,yc)-y0)/h+.5)):min(H,floor(Int,(max(ya,yb,yc)-y0)/h+.5)),p in max(1,ceil(Int,(min(xa,xb,xc)-x0)/h+.5)):min(W,floor(Int,(max(xa,xb,xc)-x0)/h+.5));px=x0+(p-.5)*h;py=y0+(q-.5)*h;s=((px-xa)*(yc-ya)-(xc-xa)*(py-ya))/D;t=((xb-xa)*(py-ya)-(px-xa)*(yb-ya))/D
            (s>=-1e-9 && t>=-1e-9 && s+t<=1+1e-9) || continue;for m in eachindex(F);o[m][p,q]=(1-s-t)*F[m][a]+s*F[m][b]+t*F[m][d];end;end;end
    range(x0+h/2,step=h,length=W),range(y0+h/2,step=h,length=H),o;end
# the foil's outline: the wall faces in order
const nx_=Dict(zip(A,B));const foil=(p=[A[1]];while haskey(nx_,p[end]) && length(p)<=nw && nx_[p[end]]!=p[1];push!(p,nx_[p[end]]);end;[Point2f(x[n],y[n]) for n in p])
T=parse.(Float64,ARGS[5:end]);pick=[argmin([abs(f.t-t) for f in FR]) for t in T];println(length(FR)," moments kept, ",FR[1].t," to ",FR[end].t,"; shown ",[round(FR[k].t;digits=2) for k in pick],"; outline ",length(foil)," of ",nw," wall faces")
nr=ceil(Int,length(T)/2);fig=Figure(size=(2120,300+560nr+420),backgroundcolor=:white);Label(fig[0,1:2],ARGS[3];fontsize=40,font=:bold,halign=:left,tellwidth=false);const HIST=replace(ARGS[1],".bin"=>".csv");const L=isfile(HIST) ? [Point2f(parse.(Float64,split(l,",")[1:2])...) for l in readlines(HIST)[2:end]] : Point2f.([f.t for f in FR],[f.cl for f in FR])
for (n,k) in enumerate(pick);f=FR[k];r,c=fldmod1(n,2);u=nodal(f.u);v=nodal(f.v);U=ca .* u .+ sa .* v;V=ca .* v .- sa .* u;w=(-.3,2.0,-.62,.46);xs,ys,Q=rast((hypot.(U,V),U,V),w,1000)
    a=Axis(fig[r,c];aspect=DataAspect(),title=@sprintf("%c  after %.1f chord lengths: lift %.2f, drag %.3f",'A'+n-1,f.t,f.cl,f.cd),titlealign=:left,titlefont=:regular,titlesize=30);heatmap!(a,xs,ys,Q[1];colormap=SPEED,colorrange=(0.,2.),nan_color=:white)
    for y0 in range(w[3],w[4],length=30)[2:end-1];lines!(a,streamline(xs,ys,Q[2],Q[3],w[1]+.004*(w[2]-w[1]),y0);color=(INK,.38),linewidth=1.3);end
    for px in .15:.12:1.9,py in -.15:.1:.4;q=streamline(xs,ys,Q[2],Q[3],px,py);length(q)>30 && hypot(q[1][1]-q[end][1],q[1][2]-q[end][2])<.03 && lines!(a,q;color=(INK,.38),linewidth=1.3);end
    poly!(a,foil;color="#d9d9d9",strokecolor=INK,strokewidth=1.6);limits!(a,w...);hidedecorations!(a);hidespines!(a);end
Colorbar(fig[nr+1,1:2];vertical=false,colormap=SPEED,colorrange=(0.,2.),label="Speed over the free-stream speed",width=Relative(.5),height=22,labelcolor=GREY,ticklabelcolor=GREY,labelsize=26,ticklabelsize=24)
b=Axis(fig[nr+2,1:2];height=300,xlabel="Time in chord lengths travelled",ylabel="Lift",xlabelsize=26,ylabelsize=26,xticklabelsize=24,yticklabelsize=24,xgridcolor=(INK,.08),ygridcolor=(INK,.08));lines!(b,L;color="#1757ac",linewidth=3)
for (n,k) in enumerate(pick);p=Point2f(FR[k].t,FR[k].cl);scatter!(b,p;color="#1757ac",markersize=16,strokecolor=:white,strokewidth=2);text!(b,p;text=string('A'+n-1),fontsize=26,offset=(0,12),align=(:center,:bottom),color=INK);end;ylims!(b,min(.6,minimum(p[2] for p in L)-.1),maximum(p[2] for p in L)+.35)
Label(fig[nr+3,1:2],ARGS[4];fontsize=28,color=GREY,halign=:left,justification=:left,tellwidth=false);rowgap!(fig.layout,14);save(ARGS[2],fig;px_per_unit=1)
