using Printf
function rd(f);L=[l for l in readlines(f) if !startswith(l,"#")];h=split(L[1],',');c(n)=[parse(Float64,split(l,',')[findfirst(==(n),h)]) for l in L[2:end]];(x=c("x"),y=c("y"),cp=c("Cp"),ds=c("ds"),cf=c("Cf"));end
"Signed arc length from the node nearest the nose, following the file's order (lower side negative)."
function arc(d);s=cumsum(d.ds).-d.ds./2;i=argmin(d.x);s.-s[i];end
lin(xs,ys,x)=(i=clamp(searchsortedlast(xs,x),1,length(xs)-1);ys[i]+(ys[i+1]-ys[i])*(x-xs[i])/(xs[i+1]-xs[i]))
"Lowest pressure of the parabola through the lowest value and its neighbours (takes out where the cell centres happen to lie)."
function peak(s,cp);i=argmin(cp);i=clamp(i,2,length(cp)-1);a,b,c=s[i-1]-s[i],0.0,s[i+1]-s[i];p,q,r=cp[i-1],cp[i],cp[i+1];A=((p-q)/a-(r-q)/c)/(a-c);B=(p-q)/a-A*a;A<=0 ? q : q-B^2/(4A);end
