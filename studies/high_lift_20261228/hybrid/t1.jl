# t1.jl <mesh .jls>: the mixed mesh round one section: counts, quality
include("hybrid.jl");using Serialization,Printf
m=deserialize(ARGS[1]);t0=time();X,Y,nw=wall_block(m.X,m.Y,m.NIW,m.NIF);@printf("wall block %d x %d, wake %d columns\n",size(X,1)-1,size(X,2)-1,nw)
x1,y1=X[end,1],Y[end,1];src=wake_sources(x1,y1;h0=0.012,slope=0.06,L=20.,w0=0.03,spread=0.01)
b=[(X,Y,nw)];xn,yn,c,far=fill_quads(b;sources=src,smooth=parse(Int,get(ENV,"SM","30")));println("not located ",Tri.DBG[]," not inserted ",Tri.DBG2[]);@printf("%.1f s: %d wall cells, %d cells outside, %d far edges\n",time()-t0,(size(X,1)-1)*(size(X,2)-1),length(c),length(far))
serialize(ARGS[2],(;X,Y,nw,xn,yn,c,far))
# quality: the angle between the line of the two centres and the face normal, the corner angles
cen(q)=(A=0.;cx=0.;cy=0.;for k in 1:4;a=q[k];b=q[mod1(k+1,4)];w=xn[a]*yn[b]-xn[b]*yn[a];A+=w;cx+=(xn[a]+xn[b])*w;cy+=(yn[a]+yn[b])*w;end;(cx/3A,cy/3A,A/2))
g=cen.(c);println("smallest cell ",minimum(q[3] for q in g),"  turned over ",count(q->q[3]<=0,g));e=Dict{NTuple{2,Int},Int}();th=Float64[];sk=Float64[];gr=Float64[];wh=NTuple{2,Float64}[]
for (k,q) in enumerate(c), s in 1:4;a=q[s];b2=q[mod1(s+1,4)];o=get(e,Tri.ek(a,b2),0);if o==0;e[Tri.ek(a,b2)]=k;else;p=g[k];r=g[o];nx=yn[b2]-yn[a];ny=xn[a]-xn[b2];dx=r[1]-p[1];dy=r[2]-p[2];push!(th,acosd(clamp(abs(nx*dx+ny*dy)/hypot(nx,ny)/hypot(dx,dy),-1,1)));push!(gr,max(p[3],r[3])/min(p[3],r[3]));push!(wh,((xn[a]+xn[b2])/2,(yn[a]+yn[b2])/2));end;end
ang=Float64[];for q in c, s in 1:4;a,b2,d=q[mod1(s-1,4)],q[s],q[mod1(s+1,4)];push!(ang,acosd(clamp(((xn[a]-xn[b2])*(xn[d]-xn[b2])+(yn[a]-yn[b2])*(yn[d]-yn[b2]))/hypot(xn[a]-xn[b2],yn[a]-yn[b2])/hypot(xn[d]-xn[b2],yn[d]-yn[b2]),-1,1)));end
q(v,p)=sort(v)[max(1,round(Int,p*length(v)))];@printf("face angle: median %.1f, 95 %% %.1f, worst %.1f at (%.3f, %.3f); corner angles %.0f to %.0f; growth 95 %% %.2f, worst %.2f\n",q(th,.5),q(th,.95),maximum(th),wh[argmax(th)]...,minimum(ang),maximum(ang),q(gr,.95),maximum(gr))
