# cp_diff.jl <surface a.csv> <surface b.csv> <angle> : where along the surface two runs on the same surface points differ in pressure drag and lift
using Printf
rd(f)=[parse.(Float64,split(l,',')) for l in readlines(f)[2:end]]
a,b=rd(ARGS[1]),rd(ARGS[2]);al=parse(Float64,ARGS[3]);n=length(a);@assert n==length(b) && maximum(abs(a[i][3]-b[i][3]) for i in 1:n)<1e-12
# faces in order from the lower trailing edge round the nose; the outward normal from the neighbours' positions
function parts(q)
    X=[r[3] for r in q];Y=[r[4] for r in q];d=zeros(n);l=zeros(n);f=zeros(n)
    for i in 1:n;t=(X[min(i+1,n)]-X[max(i-1,1)],Y[min(i+1,n)]-Y[max(i-1,1)]);h=hypot(t...);nx,ny=-t[2]/h,t[1]/h;cp=q[i][6];ds=q[i][5];fx=-cp*nx*ds;fy=-cp*ny*ds;d[i]=fx*cosd(al)+fy*sind(al);l[i]=-fx*sind(al)+fy*cosd(al);f[i]=q[i][8]*ds*cosd(al)+q[i][9]*ds*sind(al);end
    X,Y,d,l,f
end
X,Y,da,la,fa=parts(a);_,_,db,lb,fb=parts(b);@printf("sum: pressure drag %.6f %.6f, lift %.5f %.5f, friction %.6f %.6f\n",sum(da),sum(db),sum(la),sum(lb),sum(fa),sum(fb))
in0=argmin(X);@printf("%-6s %-12s %10s %10s %10s %10s\n","side","x","dCDp e-6","dCL e-6","dCDf e-6","max |dCp|")
for (side,R) in (("lower",1:in0-1),("upper",in0:n)),(p,q) in ((0,.002),(.002,.01),(.01,.03),(.03,.1),(.1,.3),(.3,.6),(.6,.9),(.9,.98),(.98,1.01))
    i=[k for k in R if p<=X[k]<q];isempty(i) && continue;@printf("%-6s %.3f-%.3f %10.1f %10.1f %10.1f %10.5f  mean dCp %.5f\n",side,p,q,1e6*sum(db[i]-da[i]),1e6*sum(lb[i]-la[i]),1e6*sum(fb[i]-fa[i]),maximum(abs(b[k][6]-a[k][6]) for k in i),sum(b[k][6]-a[k][6] for k in i)/length(i))
end
@printf("faces by tag: %s\n",string([(t,count(r->r[2]==t,a)) for t in unique(r[2] for r in a)]));@printf("Cp max %.5f %.5f, min %.5f %.5f\n",maximum(r[6] for r in a),maximum(r[6] for r in b),minimum(r[6] for r in a),minimum(r[6] for r in b))
