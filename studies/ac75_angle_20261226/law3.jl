# law3.jl: the law of law2.jl hung up at one shape's own runs: lost lift = law(target) + (runs - law)(base), point by point. How well does it foretell a shape it has not seen, against the bare law?
const KEEP=copy(ARGS);include("law2.jl");println("\n== anchored at a base shape (target left out of the fit)")
for (n,g) in F[[1,2,5,6,13]];println(n);for b in ("g62","a30","a50t","c50","c25","l50"),(tset,name) in ((("a30","c25","l50"),"present thickness"),(("a50t","b50","c50"),"thinner"))
    w=String[];e2=Float64[];for d in D;(d.s in tset && d.s!=b) || continue;i=findfirst(q->q.s==b && q.k==d.k,D);i===nothing && continue
        E=[q for q in D if q.s!=d.s];c=fit(E,g);e=dot(g(d),c)-d.lost-(dot(g(D[i]),c)-D[i].lost);push!(e2,e);push!(w,@sprintf("%s%d %+.4f",d.s,d.k,e));end
    isempty(w) || @printf("   base %-5s %-18s worst %.4f  %s\n",b,name,maximum(abs.(e2)),join(w," "));end;end
