# make_65415.jl : NACA 65(2)-415 with a 25 % plain flap at 0, 10, 15 and 20 degrees, from Table 1 of NACA TN 2149 (typed 11 Dec 2026 in validation/jxfoil_battery_20261211).
# A spline through the table's few nose points gives a nose radius of 0.97 % (report: 1.505), so the section is built as NACA builds it: the thickness from the table's pairs of upper and lower points,
# y/sqrt(x) splined over sqrt(x) with sqrt(2 r) at the nose, laid on the mean line a = 1, design lift 0.4 (its slope is infinite at both ends: ahead of 0.5 % it is held at the value there, 0.168, the report's slope of the radius through the leading edge; behind 95 % a cubic with the same value, slope and curvature there).
# Hinge on the lower surface at 0.75 c (Figure 3a of the report), the upper side closed by an arc about it. Run from the private root with --project=<public>/third_party/JXfoil
using JXfoil,Printf
const V="validation/high_lift_20261228"
r=[parse.(Float64,split(l)) for l in readlines("validation/jxfoil_battery_20261211/sections/n652415.dat")[2:end] if !isempty(strip(l))]
r=unique(r);i0=findfirst(p->p==[0.0,0.0],r)
up=sort([p for p in r[1:(i0===nothing ? argmin(first.(r)) : i0)]];by=first);lo=sort([p for p in r[(i0===nothing ? argmin(first.(r)) : i0):end]];by=first);table(p)=0<p[1]<1 && all(q->abs(1e5q-round(1e5q))<1e-6,p);filter!(table,up);filter!(table,lo)      # without the nose-circle points added on 11 Dec
stn=[0.005,0.0075,0.0125,0.025,0.05,0.075,(0.10:0.05:0.95)...]
near(v,q,yc)=v[argmin([hypot(p[1]-q,0.0) for p in v])]
function slopes(s,v)                                                     # cubic spline, level at the nose (the thickness is odd in sqrt(x)), not-a-knot at the edge
    n=length(s);A=zeros(n,n);b=zeros(n);h=diff(s);d=diff(v)./h
    for i in 2:n-1;A[i,i-1]=h[i];A[i,i]=2(h[i-1]+h[i]);A[i,i+1]=h[i-1];b[i]=3(h[i]*d[i-1]+h[i-1]*d[i]);end
    A[1,1]=1.0;A[n,n]=h[end-1];A[n,n-1]=h[end]+h[end-1];b[n]=(h[end]^2*d[end-1]+(2(h[end]+h[end-1])+h[end])*h[end-1]*d[end])/(h[end]+h[end-1]);A\b
end
ev(s,v,m,t)=(i=clamp(searchsortedlast(s,t),1,length(s)-1);h=s[i+1]-s[i];q=(t-s[i])/h;(1+2q)*(1-q)^2*v[i]+q*(1-q)^2*h*m[i]+q^2*(3-2q)*v[i+1]+q^2*(q-1)*h*m[i+1])
const C=0.4/(4pi);yc0(x)=x<=0 || x>=1 ? 0.0 : -C*((1-x)*log(1-x)+x*log(x));d0(x)=C*(log(1-x)-log(x));const X0=0.005
cub(X)=[X X^2 X^3;1 2X 3X^2;0 2 6X]\[yc0(X),d0(X),-C/(X*(1-X))];const X1=0.05;const KE=cub(X1)      # the mean line is the same from both ends; its slope is infinite at them
yc(x)=x<X0 ? yc0(X0)-d0(X0)*(X0-x) : x>1-X1 ? (z=1-x;KE[1]*z+KE[2]*z^2+KE[3]*z^3) : yc0(x);dc(x)=x<X0 ? d0(X0) : x>1-X1 ? (z=1-x;-(KE[1]+2KE[2]*z+3KE[3]*z^2)) : d0(x)
th=map(stn) do x;s=sin(atan(dc(x)));a=up[argmin([abs(p[1]-(x-0.02s*0-0)) + abs(p[2]) *0 for p in up])];k=argmin([abs((p[1]+q[1])/2-x)+0.01abs(p[1]-q[1]) for p in up,q in lo]);p=up[k[1]];q=lo[k[2]];((p[1]+q[1])/2,hypot(p[1]-q[1],p[2]-q[2])/2,(p[2]+q[2])/2);end
for (x,t) in zip(stn,th);abs(x-t[1])<1e-5 && abs(t[3]-yc(x))<2.5e-5 || println("  table pair off: x ",x," ",t," camber ",yc(x));end
u=[0;sqrt.(stn);1.0];v=[sqrt(2*0.01505);[t[2]/sqrt(x) for (x,t) in zip(stn,th)];0.0];m=slopes(u,v);yt(x)=sqrt(x)*ev(u,v,m,sqrt(x))
side(x,g)=(a=atan(dc(x));(x-g*yt(x)*sin(a),yc(x)+g*yt(x)*cos(a)))
w=[(1-cospi(k/200))/2 for k in 0:200];pts=[[side(q^2,1) for q in reverse(w)];[side(q^2,-1) for q in w[2:end]]];X=first.(pts);Y=last.(pts);X[[1,end]].=1.0;Y[[1,end]].=0.0
k=[(a=(X[i]-X[i-1],Y[i]-Y[i-1]);b=(X[i+1]-X[i],Y[i+1]-Y[i]);2(a[1]*b[2]-a[2]*b[1])/(hypot(a...)*hypot(b...)*hypot(X[i+1]-X[i-1],Y[i+1]-Y[i-1]))) for i in 2:length(X)-1]
err=maximum(minimum(((X[i+1]-X[i])*(Y[i]-p[2])-(X[i]-p[1])*(Y[i+1]-Y[i]))/hypot(X[i+1]-X[i],Y[i+1]-Y[i])|>abs for i in 1:length(X)-1 if min(X[i],X[i+1])-1e-3<=p[1]<=max(X[i],X[i+1])+1e-3 && (Y[i]-p[2])^2<1e-3) for p in [up;lo])
@printf("nodes %d, nose at x %.5f, nose radius %.3f %% (report 1.505), changes of the sign of curvature %d, largest distance of a table point %.1e chord\n",length(X),minimum(X),100/maximum(abs,k[[i for i in 1:length(k) if X[i+1]<0.01]]),count(i->k[i]*k[i+1]<0,1:length(k)-1),err)
for p in [up;lo];e=minimum(abs(((X[i+1]-X[i])*(Y[i]-p[2])-(X[i]-p[1])*(Y[i+1]-Y[i]))/hypot(X[i+1]-X[i],Y[i+1]-Y[i])) for i in 1:length(X)-1 if min(X[i],X[i+1])-1e-3<=p[1]<=max(X[i],X[i+1])+1e-3 && (Y[i]-p[2])^2<1e-3);e>3e-5 && println("  table point ",p," is ",round(e;sigdigits=2)," off");end
af=Airfoil("NACA 65(2)-415",X,Y)
for d in (0,10,15,20)
    g=d==0 ? af : deflect_flap(af,0.75,d;arc=:xfoil,yhinge=0.0,narc=24,close=:intersect);f="$V/sections/n65415_d$d.dat"
    open(f,"w") do io;println(io,"NACA 65(2)-415 flap $d");for (a,b) in zip(g.x,g.y);@printf(io,"%.10f %.10f\n",a,b);end;end
    q=hypot.(diff(g.x),diff(g.y));t=[abs(atand((g.x[i]-g.x[i-1])*(g.y[i+1]-g.y[i])-(g.y[i]-g.y[i-1])*(g.x[i+1]-g.x[i]),(g.x[i]-g.x[i-1])*(g.x[i+1]-g.x[i])+(g.y[i]-g.y[i-1])*(g.y[i+1]-g.y[i]))) for i in 2:length(g.x)-1];j=argmax(t)+1
    @printf("%2d deg: %d nodes, shortest side %.1e, edge at (%.4f, %.4f), sharpest corner %.1f deg at (%.4f, %.4f)\n",d,length(g.x),minimum(q),g.x[1],g.y[1],maximum(t),g.x[j],g.y[j])
end
