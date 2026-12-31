# against_ref.jl <section_alpha>: each stored flow against the reference mesh (`direct`, Fine's cells): lowest pressure, and the pressure along the surface (reference interpolated by arc length from the lowest-x point, per side)
using Printf
function rd(f);L=[l for l in readlines(f) if !startswith(l,"#")];h=split(L[1],',');c(n)=[parse(Float64,split(l,',')[findfirst(==(n),h)]) for l in L[2:end]];(x=c("x"),y=c("y"),cp=c("Cp"),ds=c("ds"),cf=c("Cf"));end
"Signed arc length from the node nearest the nose, following the file's order (lower side negative)."
function arc(d);s=cumsum(d.ds).-d.ds./2;i=argmin(d.x);s.-s[i];end
lin(xs,ys,x)=(i=clamp(searchsortedlast(xs,x),1,length(xs)-1);ys[i]+(ys[i+1]-ys[i])*(x-xs[i])/(xs[i+1]-xs[i]))
"Lowest pressure of the parabola through the lowest value and its neighbours (takes out where the cell centres happen to lie)."
function peak(s,cp);i=argmin(cp);i=clamp(i,2,length(cp)-1);a,b,c=s[i-1]-s[i],0.0,s[i+1]-s[i];p,q,r=cp[i-1],cp[i],cp[i+1];A=((p-q)/a-(r-q)/c)/(a-c);B=(p-q)/a-A*a;A<=0 ? q : q-B^2/(4A);end
let t=ARGS[1],R=rd("flow/surface_$(t)_direct_L2.csv"),sR=arc(R),pR=peak(sR,R.cp)
    @printf("reference: lowest value %.5f, parabola %.5f\n",minimum(R.cp),pR)
    println("mesh    level  lowest value (error)     parabola (error)       within 0.05 chord of the nose: rms error of Cp, largest (where x)      0.05 to 0.95 chord: rms")
    for l in (1,2),m in ("old","nose","smooth","new","direct")
        f="flow/surface_$(t)_$(m)_L$l.csv";(isfile(f) && !(m=="direct" && l==2)) || continue;d=rd(f);s=arc(d)
        # align the arc origin: the surface point of smallest x differs by up to a cell, so arcs are matched at the trailing edge ends of the foil faces through the total length
        e=[d.cp[i]-lin(sR,R.cp,s[i]*(s[i]>0 ? sR[end]/s[end] : sR[1]/s[1])) for i in eachindex(s)];n=findall(i->d.x[i]<0.05,eachindex(s));o=findall(i->0.05<=d.x[i]<0.95,eachindex(s));k=n[argmax(abs.(e[n]))];p=peak(s,d.cp)
        w(I)=sqrt(sum(e[I].^2 .*d.ds[I])/sum(d.ds[I]))
        @printf("%-7s %d      %.5f (%+.5f)     %.5f (%+.5f)      %.5f   %+.4f (%.4f)      %.5f\n",m,l,minimum(d.cp),minimum(d.cp)-minimum(R.cp),p,p-pR,w(n),e[k],d.x[k],w(o))
    end
end
