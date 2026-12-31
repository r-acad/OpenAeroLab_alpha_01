# convex.jl <mesh .jls>: the cells with a corner of 180 degrees or more, and the sharpest corners
using Serialization,Printf;struct ElementBlock;X::Matrix{Float64};Y::Matrix{Float64};nw::Int;Xs::Matrix{Float64};Ys::Matrix{Float64};end
function check(f)
    g=deserialize(f);L=Tuple{Float64,String,Float64,Float64}[];function one(w,p);m=Inf;for k in 1:4;a=p[mod1(k-1,4)];b=p[k];c=p[mod1(k+1,4)];u=(b[1]-a[1],b[2]-a[2]);v=(c[1]-b[1],c[2]-b[2]);m=min(m,(u[1]*v[2]-u[2]*v[1])/hypot(u...)/hypot(v...));end;push!(L,(m,w,sum(first,p)/4,sum(last,p)/4));end
    for (e,b) in enumerate(g.blocks), (n,X,Y) in (("rows",b.X,b.Y),("strip",b.Xs,b.Ys)), i in 1:size(X,1)-1, j in 1:size(X,2)-1;one("element $e $n ($i,$j)",((X[i,j],Y[i,j]),(X[i+1,j],Y[i+1,j]),(X[i+1,j+1],Y[i+1,j+1]),(X[i,j+1],Y[i,j+1])));end
    for (k,q) in enumerate(g.c);one("free $k",Tuple((g.xn[a],g.yn[a]) for a in q));end;sort!(L);println(count(l->l[1]<=0,L)," not convex of ",length(L));for l in L[1:8];@printf("  sine %.3f  %s at (%.5f, %.5f)\n",l...);end
end
check(ARGS[1])
