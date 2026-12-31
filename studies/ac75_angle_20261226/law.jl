# law.jl: does one law in the tail's shape give the lift law (lam, loss) of every shape and point? Least squares, and each shape predicted without itself
include("renew.jl")
ang(S,a,c)=rad2deg(atan(lin(S...,a)-lin(S...,c),c-a))
function feat(z,k);x,y=section(z,k);u,l=sides(x,y);(t1=ang(u,.97,.995),t2=ang(u,.9,.97),t3=ang(u,.8,.9),b=-ang(l,.9,.97),t9=100(lin(u...,.9)-lin(l...,.9)),t7=100(lin(u...,.7)-lin(l...,.7)),cl=CL0[k]);end
D=[(s=s,k=k,q=recal(s,z,k),f=feat(z,k)) for (s,z) in SETS for k in 1:6 if length(runs(s,k))==3 || s=="g62"]
sets=[("t1 t2",f->[1,f.t1,f.t2]),("t1 b",f->[1,f.t1,f.b]),("t1 t9",f->[1,f.t1,f.t9]),("t1 t2 t9",f->[1,f.t1,f.t2,f.t9]),("t1 t2 t9 cl",f->[1,f.t1,f.t2,f.t9,f.cl]),("t1 t3 t7 cl",f->[1,f.t1,f.t3,f.t7,f.cl]),("t1 b t9 cl",f->[1,f.t1,f.b,f.t9,f.cl])]
for (n,g) in sets
    lost(d)=(CL0[d.k]*(1/d.q.lam-1)+d.q.loss/d.q.lam);fit(E,v)=reduce(vcat,[permutedims(g(d.f)) for d in E])\[v(d) for d in E];c=fit(D,lost);r=[dot(g(d.f),c)-lost(d) for d in D]
    o=Float64[];w=String[];for s in ["g62","a30","a50t","b50"];c1=fit([d for d in D if d.s!=s],lost);for d in D;d.s==s || continue;e=dot(g(d.f),c1)-lost(d);push!(o,e);push!(w,"$(s)$(d.k):$(round(e,digits=4))");end;end
    @printf("%-12s fit: worst %.4f rms %.4f | predicted without the shape: worst %.4f rms %.4f | %s\n",n,maximum(abs.(r)),norm(r)/sqrt(length(r)),maximum(abs.(o)),norm(o)/sqrt(length(o)),join(w," "));end
