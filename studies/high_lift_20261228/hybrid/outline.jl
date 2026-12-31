# outline.jl: outlines as smoothing splines (Reinsch), placed as a slot (gap, overlap, deflection)
using LinearAlgebra
"A section's outline from the lower corner of its trailing edge round the nose to the upper corner: cubic splines of the chord length t, with second derivatives gx, gy at the knots."
struct Outline;t::Vector{Float64};x::Vector{Float64};y::Vector{Float64};gx::Vector{Float64};gy::Vector{Float64};s::Vector{Float64};u::Vector{Float64};end    # s, u: arc length and parameter, fine table
function _reinsch(t,y,lam,slack=ones(length(t)))                                                             # smoothing with the end points held
    n=length(t);h=diff(t);R=SymTridiagonal([(h[i]+h[i+1])/3 for i in 1:n-2],[h[i]/6 for i in 2:n-2]);Q=zeros(n,n-2);for j in 1:n-2;Q[j,j]=1/h[j];Q[j+1,j]=-1/h[j]-1/h[j+1];Q[j+2,j]=1/h[j+1];end
    w=copy(slack);w[1]=w[n]=0.;g=(Matrix(R)+lam*Q'*(w.*Q))\(Q'*y);y.-lam.*w.*(Q*g),[0;g;0]
end
"The outline through the points within `tol` (root mean square); a point with `slack` s may lie sqrt(s) times as far off (for fairing rounded tables)."
function outline(x,y;tol=2e-5,slack=ones(length(x)))
    t=[0;cumsum(hypot.(diff(x),diff(y)))];lo,hi=1e-16,1e-2;X=x;Y=y;gx=gy=zeros(length(t))
    for _ in 1:60;l=sqrt(lo*hi);X,gx=_reinsch(t,x,l,slack);Y,gy=_reinsch(t,y,l,slack);e=sqrt(sum((X.-x).^2 ./slack)/length(x)+sum((Y.-y).^2 ./slack)/length(y));e>tol ? (hi=l) : (lo=l);end
    o=Outline(t,X,Y,gx,gy,Float64[],Float64[]);u=reduce(vcat,[collect(range(t[k],t[k+1];length=201))[1:end-1] for k in 1:length(t)-1]);push!(u,t[end]);p=[_at(o,v) for v in u];s=[0;cumsum(hypot.(diff(first.(p)),diff(last.(p))))]
    Outline(t,X,Y,gx,gy,s,u)
end
function _at(o,u,d=0)
    k=clamp(searchsortedlast(o.t,u),1,length(o.t)-1);h=o.t[k+1]-o.t[k];b=(u-o.t[k])/h;a=1-b
    f(v,g)=d==0 ? a*v[k]+b*v[k+1]+((a^3-a)*g[k]+(b^3-b)*g[k+1])*h*h/6 : d==1 ? (v[k+1]-v[k])/h+((1-3a^2)*g[k]+(3b^2-1)*g[k+1])*h/6 : a*g[k]+b*g[k+1]
    (f(o.x,o.gx),f(o.y,o.gy))
end
param(o,s)=(k=clamp(searchsortedlast(o.s,s),1,length(o.s)-1);o.u[k]+(s-o.s[k])/(o.s[k+1]-o.s[k])*(o.u[k+1]-o.u[k]))
at(o,s)=_at(o,param(o,s))
"The outward normal (left of the way from the lower corner to the upper one) and the curvature (positive: convex) at arc length s."
function frame(o,s);u=param(o,s);d=_at(o,u,1);e=_at(o,u,2);l=hypot(d...);((-d[2]/l,d[1]/l),-(d[1]*e[2]-d[2]*e[1])/l^3);end
"Turned by `deg` (trailing edge down) about the origin, moved by (dx, dy)."
function placed(o,deg,dx,dy);c,s=cosd(deg),sind(deg);X=c.*o.x.+s.*o.y.+dx;Y=-s.*o.x.+c.*o.y.+dy;Outline(o.t,X,Y,c.*o.gx.+s.*o.gy,-s.*o.gx.+c.*o.gy,o.s,o.u);end
poly(o;n=4000)=[at(o,o.s[end]*k/n) for k in 0:n]
"The flap turned by `deg`, its nose `overlap` ahead of the point te, its nearest point `gap` from te, below it."
function in_slot(o,te,deg,gap,overlap)
    r=placed(o,deg,0.,0.);p=poly(r);dx=te[1]-overlap-minimum(first,p);d(dy)=minimum(hypot(q[1]+dx-te[1],q[2]+dy-te[2]) for q in p)
    top=maximum(q[2] for q in p if abs(q[1]+dx-te[1])<0.02);hi=te[2]-top;lo=hi-3gap-0.1;for _ in 1:60;m=(lo+hi)/2;d(m)>gap ? (lo=m) : (hi=m);end;placed(o,deg,dx,(lo+hi)/2)
end
