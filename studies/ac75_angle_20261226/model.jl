# model.jl: potential flow over the flapped sections of ac75g with the angle AND the lift given, corrected to Airfoil Lab's low-speed solver (26 December 2026)
# The boundary layer takes 20 to 30 % of the potential-flow lift at the steep closing trailing edge, and JXfoil cannot say how much (jxfoil/panels.txt).
# So the circulation is prescribed: at point k the lift is  CL = LAM[k] CLi(angle, shape) - LOSS[k], fitted to the solver's stored runs of iteration 62,
# and in each stretch of the wall the lowest pressure gets the difference solver minus model found at the required lift. The aft 7 % are left out.
using Printf,LinearAlgebra,DelimitedFiles
const RES=joinpath(@__DIR__,"../ac75_third_opinion/results"); const SEC=joinpath(@__DIR__,"../ac75_third_opinion/sections/g62")
const CL0=[.50,.26,.19,.37,.18,.13]; const SIG0=[.52,.38,.33,.44,.33,.32]; const XH=.75; const BL=.09
const NB=5; const NM=2(NB+1); const SC=2e-3; const FLAP0=[.4094,-4.3710,-4.6949,-2.3833,-5.2275,-6.0757]
ramp(x)=(s=clamp((x-XH+BL)/2BL,0,1);s^3*(10-15s+6s^2))                      # the design tool's flap (flapfield)
function turn(x,y,deg,yh);X=similar(x);Y=similar(y);s,c=sincosd(deg);for i in eachindex(x);w=ramp(x[i]);X[i]=x[i]+w*(XH+(x[i]-XH)*c+(y[i]-yh)*s-x[i]);Y[i]=y[i]+w*(yh-(x[i]-XH)*s+(y[i]-yh)*c-y[i]);end;X,Y;end
lin(xs,ys,x)=(i=clamp(searchsortedlast(xs,x),1,length(xs)-1);ys[i]+(ys[i+1]-ys[i])*(x-xs[i])/(xs[i+1]-xs[i]))
sides(x,y)=(l=argmin(x);((x[l:-1:1],y[l:-1:1]),(x[l:end],y[l:end])))
mid(x,y)=(s=sides(x,y);(lin(s[1]...,XH)+lin(s[2]...,XH))/2)
function ownframe(x,y);l=argmin(x);tx=(x[1]+x[end])/2-x[l];ty=(y[1]+y[end])/2-y[l];c=hypot(tx,ty);co=tx/c;si=-ty/c;((x.-x[l]).*co.-(y.-y[l]).*si)./c,((x.-x[l]).*si.+(y.-y[l]).*co)./c;end
function readsec(k);P=readdlm(joinpath(SEC,"p$k.dat");skipstart=1);x=Float64.(P[:,1]);y=Float64.(P[:,2]);y[2]<y[end-1] && (reverse!(x);reverse!(y));x,y;end
const XF,YF=(p=readsec(1);turn(p...,-FLAP0[1],mid(p...)))                     # every point of the file, no flap
# the panel nodes: a fixed subset of the file's points (so a small change of shape is a small change of the answer), close at the nose
const NPAN=220
const NODES=let s=vcat(0.,cumsum(hypot.(diff(XF),diff(YF)))),l=argmin(XF),sl=s[l];want=Float64[]
    for (a,n) in ((-sl,NPAN÷2),(s[end]-sl,NPAN-NPAN÷2));L=abs(a);for i in 0:n-1;t=i/n;f=.008t+.992*(1-cos(pi*t^1.15))/2;push!(want,sl+sign(a)*L*f);end;push!(want,sl+a);end
    unique(sort([clamp(searchsortedfirst(s,w),1,length(s)) for w in want]));end
const X0=XF[NODES]; const Y0=YF[NODES]; const IL=argmin(X0)
bern(i,x)=binomial(NB,i)*x^i*(1-x)^(NB-i); mode(i,x)=(x=clamp(x,0,1);sqrt(x)*(1-x)*bern(i,x))
modes(x,l)=[[(j<=NB+1)==(k<=l) ? mode((j-1)%(NB+1),x[k]) : 0. for k in eachindex(x)] for j in 1:NM]
const MODES=modes(X0,IL)
outline(z)=(X0,Y0.+SC.*sum(z[j].*MODES[j] for j in 1:NM))
section(z,k)=(o=outline(z);ownframe(turn(o...,z[NM+k],mid(o...))...))
# linear vorticity on the panels, stream function zero inside (XFOIL's formulation); the sharp trailing edge. Returns the surface speeds of three flows:
# along x and along y, both with a smooth trailing edge, and a pure unit circulation; the circulations of the first two; the nodes
function basis(x,y);n=length(x);M=zeros(n+1,n+1);R=zeros(n+1,2);q=1/4pi
    @inbounds for j in 1:n-1;s=hypot(x[j+1]-x[j],y[j+1]-y[j]);sx,sy=(x[j+1]-x[j])/s,(y[j+1]-y[j])/s
        for i in 1:n;r1x,r1y=x[i]-x[j],y[i]-y[j];r2x,r2y=x[i]-x[j+1],y[i]-y[j+1];X1=sx*r1x+sy*r1y;X2=sx*r2x+sy*r2y;Y=sx*r1y-sy*r1x;a=r1x^2+r1y^2;b=r2x^2+r2y^2
            ona=i==j||(j==1&&i==n);onb=i==j+1||(j+1==n&&i==1);G1=ona ? 0. : log(a);G2=onb ? 0. : log(b);T1=ona ? 0. : atan(X1,Y);T2=onb ? 0. : atan(X2,Y)
            (i==j||i==j+1||ona||onb) && (Y=0.);ps=.5X1*G1-.5X2*G2+X2-X1+Y*(T1-T2);pd=((X1+X2)*ps+.5*(b*G2-a*G1+X1^2-X2^2))/(X1-X2)
            M[i,j]+=q*(ps-pd);M[i,j+1]+=q*(ps+pd);end;end
    for i in 1:n;M[i,n+1]=-1;R[i,1]=-y[i];R[i,2]=x[i];end
    w=zeros(n);for j in 1:n-1;s=hypot(x[j+1]-x[j],y[j+1]-y[j]);w[j]+=s/2;w[j+1]+=s/2;end
    H=copy(M);M[n,:].=0;M[n,1]=1;M[n,2]=-2;M[n,3]=1;M[n,n]=-1;M[n,n-1]=2;M[n,n-2]=-1;R[n,:].=0;M[n+1,:].=0;M[n+1,1]=1;M[n+1,n]=1
    U=M\R;H[n,:].=0;H[n,1]=1;H[n,n]=-1;H[n+1,:].=0;H[n+1,1:n].=w;h=H\vcat(zeros(n),1.)
    (u0=U[1:n,1],u9=U[1:n,2],uh=h[1:n],g0=dot(w,U[1:n,1]),g9=dot(w,U[1:n,2]),x=x)
end
cli(b,a)=2abs(cosd(a)*b.g0+sind(a)*b.g9)*sign((cosd(a)*b.g0+sind(a)*b.g9)*SGN[])
const SGN=Ref(1.)
speed(b,a,cl)=(g=cosd(a)*b.g0+sind(a)*b.g9;cosd(a).*b.u0.+sind(a).*b.u9.+(SGN[]*cl/2-g).*b.uh)
const EDGE=[0,.006,.012,.02,.035,.07,.13,.21,.32,.45,.58,.68,.76,.84,.93]; const NW=2(length(EDGE)-1)
function lows(x,y,cp);out=fill(1.,NW);l=argmin(x)                              # the lowest pressure in each stretch: upper, then lower; a parabola through the lowest node
    for i in 2:length(x)-1;(0<=x[i]<.93) || continue;w=searchsortedlast(EDGE,x[i])+(i<=l ? 0 : NW÷2);v=cp[i]
        if cp[i]<=cp[i-1] && cp[i]<=cp[i+1];d1=hypot(x[i]-x[i-1],y[i]-y[i-1]);d2=hypot(x[i+1]-x[i],y[i+1]-y[i]);s1=(cp[i]-cp[i-1])/d1;s2=(cp[i+1]-cp[i])/d2;c=(s2-s1)/(d1+d2);sl=(s1*d2+s2*d1)/(d1+d2);c>0 && (v=cp[i]-sl^2/4c);end
        out[w]=min(out[w],v);end;out;end
# the solver's stored runs of iteration 62: angle (file frame), lift, lowest pressures by stretch
function stored(k);A=Tuple{Float64,Float64,Vector{Float64},Vector{Float64},Vector{Float64},Vector{Float64}}[]
    for f in filter(f->occursin(Regex("^g62r?_p$(k)(_\\d+)?\\.txt\$"),f),readdir(RES)),l in eachline(joinpath(RES,f));m=match(r"^CASE alpha\s+(\S+) Re \S+ ncrit \S+(?: \S+/\S+)?\s+STEADY\s+\d+ steps\s+\S+ s\s+CL (\S+) CD (\S+)",l);m===nothing && continue
        d=joinpath(RES,f[1:end-4]);for s in filter(s->startswith(s,"surface"),readdir(d));a=parse(Float64,split(s,'_')[2]);abs(a-parse(Float64,m[1]))<.0051 || continue
            any(q->abs(q[1]-a)<1e-6,A) && continue;T,h=readdlm(joinpath(d,s),',';comments=true,header=true);c(n)=Float64.(T[:,findfirst(==(n),vec(h))]);x,y,cp=c("x"),c("y"),c("Cp")
            x[1]>.5 || (p=argmax(x);x=circshift(x,1-p);y=circshift(y,1-p);cp=circshift(cp,1-p));i=argmin(x);sum(y[1:i])/i<sum(y[i:end])/(length(x)-i+1) && (reverse!(x);reverse!(y);reverse!(cp))
            push!(A,(a,parse(Float64,m[2]),lows(x,y,cp),x,y,cp));end;end;sort!(A;by=first);end
