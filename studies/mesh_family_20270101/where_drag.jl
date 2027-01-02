# where_drag.jl [case] [angle, degrees] : on which part of the section the pressure drag of the meshes differs (counts). Closed integral of cp along the wall; the wall nodes follow from the face centres.
using Printf
c=isempty(ARGS) ? "N4g" : ARGS[1];al=deg2rad(length(ARGS)>1 ? parse(Float64,ARGS[2]) : 4.0)
function rd(l)
    L=readlines(joinpath(@__DIR__,"results",c,l*".surface.csv"));R=[parse.(Float64,split(q,",")) for q in L[2:end]];x=[r[3] for r in R];y=[r[4] for r in R];ds=[r[5] for r in R];cp=[r[6] for r in R];n=length(x)
    X=zeros(n+1);Y=zeros(n+1);X[1]=1.;for i in 1:n;X[i+1]=2x[i]-X[i];Y[i+1]=2y[i]-Y[i];end
    err=maximum(abs.(hypot.(diff(X),diff(Y)).-ds));s=sum((X[i+1]-X[i])*(Y[i+1]+Y[i])/2 for i in 1:n)                       # s>0: clockwise
    dx=diff(X);dy=diff(Y);o=sign(s);fx=-o.*cp.*(-dy);fy=-o.*cp.*dx                                                          # force of the pressure on the wall: -cp n ds, n outward
    d=(fx.*cos(al).+fy.*sin(al)).*1e4;up=argmin(x);(;x,d,up,err,cl=sum(fy.*cos(al).-fx.*sin(al)),cp,ds)
end
M=Dict(l=>rd(l) for l in ("s","c","m","f"));for l in ("s","c","m","f");m=M[l];@printf("%s pressure drag %.3f counts, lift %.5f, last node error %.1e\n",l,sum(m.d),m.cl,m.err);end
edges=[0,.0005,.002,.005,.01,.02,.05,.1,.2,.3,.4,.5,.6,.7,.8,.9,.95,.98,.99,1.0001]
for (side,name) in ((1,"first half of the wall"),(2,"second half of the wall"))
    println(name);println("   x from     to |  f share      s-f      c-f      m-f  (counts)")
    # the sum up to a fixed x, a face that is cut counted in proportion
    part(m,a,b)=(idx=side==1 ? (1:m.up) : (m.up+1:length(m.x));t=0.;for i in idx;h=abs(i<length(m.x) ? m.x[min(i+1,end)]-m.x[max(i-1,1)] : 1e-3)/2;lo,hi=m.x[i]-h/2,m.x[i]+h/2;f=hi>lo ? clamp((min(b,hi)-max(a,lo))/(hi-lo),0,1) : float(a<=m.x[i]<b);t+=f*m.d[i];end;t)
    tot=zeros(4);for k in 1:length(edges)-1;a,b=edges[k],edges[k+1];v=[part(M[l],a,b) for l in ("f","s","c","m")];tot.+=v;@printf("%9.4f %6.3f | %8.2f %8.2f %8.2f %8.2f\n",a,min(b,1),v[1],v[2]-v[1],v[3]-v[1],v[4]-v[1]);end
    @printf("%16s | %8.2f %8.2f %8.2f %8.2f\n","sum",tot[1],tot[2]-tot[1],tot[3]-tot[1],tot[4]-tot[1])
end
