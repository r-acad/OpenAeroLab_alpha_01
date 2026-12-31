# case_30p30n.jl <repo> <out .jls> : McDonnell Douglas 30P-30N (cases/30p30n/SOURCE.md), the mesh by the solver's own maker; env FINE, DN1, ROWS
filter!(p->p!="@v#.#",LOAD_PATH);include(joinpath(ARGS[1],"solvers","pbcav_s1030","src","pbcav","PBCav.jl"));const P=PBCav;const E=P.ElementMesh;using Serialization,Printf
function parts();L=readlines(joinpath(@__DIR__,"..","cases","30p30n","sources","uiuc_30p-30n.dat"));D=Dict{String,Vector{NTuple{2,Float64}}}();k="";for l in L;if startswith(l,"#");m=match(r"^# (Slat|Main|Flap)( Element)?\s*$",l);m===nothing || (k=String(m[1]);D[k]=[]);elseif !isempty(strip(l));push!(D[k],Tuple(parse.(Float64,split(l))));end;end;D;end
"Natural cubic spline through points: length, point and direction at the chord length t."
function through(p);x=first.(p);y=last.(p);t=[0;cumsum(hypot.(diff(x),diff(y)))];n=length(t);X,gx=E._reinsch(t,x,0.0,ones(n));Y,gy=E._reinsch(t,y,0.0,ones(n));o=E.ElementOutline(t,X,Y,gx,gy,t,t);t[end],u->E._at(o,u),u->(d=E._at(o,u,1);l=hypot(d...);(d[1]/l,d[2]/l));end
"Stations from a to L, crowded at both ends."
function stations(a,L,h0,h1);v=[a];h=h0;while v[end]+h<L;push!(v,v[end]+h);h=min(0.012,1.35h,max(h1,0.3(L-v[end])));end;L-v[end]<0.4h1 && length(v)>1 && pop!(v);[v;L];end
"The points p, whose corners (index => radius) are rounded, as a smooth outline with an edge opened to `edge` on the upper side (the slot stays) over the last `over` of length."
function rounded(p,corners;edge=0.0,over=0.03,tol=5e-5)
    if edge>0;s=[0;cumsum([hypot(p[k+1][1]-p[k][1],p[k+1][2]-p[k][2]) for k in 1:length(p)-1])];d=(p[end-3][1]-p[end][1],p[end-3][2]-p[end][2]);l=hypot(d...);n=(-d[2]/l,d[1]/l);n[2]<0 && (n=(-n[1],-n[2]));u=s[end].-s;p=[u[k]<over ? (p[k][1]+n[1]*edge*(1-u[k]/over)^2,p[k][2]+n[2]*edge*(1-u[k]/over)^2) : p[k] for k in eachindex(p)];end
    c=[1;first.(corners);length(p)];q=NTuple{2,Float64}[];sl=Float64[];S=[through(p[c[k]:c[k+1]]) for k in 1:length(c)-1];cut=zeros(length(c));arcs=Any[]
    for (k,(i,r)) in enumerate(corners);e=S[k][3](S[k][1]);f=S[k+1][3](0.0);w=(pi-acos(clamp(e[1]*f[1]+e[2]*f[2],-1,1)))/2;t=r/tan(w);b=(f[1]-e[1],f[2]-e[2]);l=hypot(b...);m=(p[i][1]+b[1]/l*r/sin(w),p[i][2]+b[2]/l*r/sin(w));cut[k+1]=t
        a1=S[k][2](S[k][1]-t);a2=S[k+1][2](t);u=atan(a1[2]-m[2],a1[1]-m[1]);v=atan(a2[2]-m[2],a2[1]-m[1]);da=mod(v-u+pi,2pi)-pi;push!(arcs,[(m[1]+r*cos(u+da*j/10),m[2]+r*sin(u+da*j/10)) for j in 1:9]);end
    for k in eachindex(S);L=S[k][1];h(j)=j==1 || j==length(c) ? 0.002 : max(0.0002,0.4corners[j-1][2]);for u in stations(cut[k],L-cut[k+1],h(k),h(k+1));push!(q,S[k][2](u));push!(sl,1.0);end;k<length(S) && (append!(q,arcs[k]);append!(sl,fill(0.04,9)));end
    P.element_outline(first.(q),last.(q);tol,slack=sl)
end
corner(p,x,y)=argmin([hypot(q[1]-x,q[2]-y) for q in p])
function main()
    D=parts();s=D["Slat"];m=D["Main"];f=D["Flap"];lip=corner(s,-0.0267,-0.1087);inn=corner(m,0.70,0.032);out=corner(m,0.70,-0.017)
    els=[rounded(s,[lip=>0.0005];edge=0.0006),rounded(m,[inn=>0.008,out=>0.001];edge=0.0006),rounded(f,Pair{Int,Float64}[])]
    for (n,o,p) in zip(("slat","main","flap"),els,(s,m,f));k=[E.frame(o,q)[2] for q in range(0,o.s[end];length=4001)];g=E.polygon(o);d=[minimum(hypot(a[1]-b[1],a[2]-b[2]) for b in g) for a in p];w=argmax(d);@printf("%s: length %.4f, edge %.5f thick, largest curvature %.0f, hollow %.0f; farthest table point %.5f at (%.4f, %.4f), the others' mean %.6f\n",n,o.s[end],hypot((E.at(o,o.s[end]).-E.at(o,0.0))...),maximum(k),minimum(k),d[w],p[w]...,sum(sort(d)[1:end-3])/(length(d)-3));end
    gap(a,b)=(t=E.at(a,0.0);minimum(hypot(t[1]-q[1],t[2]-q[2]) for q in E.polygon(b)));@printf("gaps %.4f (published 0.0295), %.4f (0.0127)\n",gap(els[1],els[2]),gap(els[2],els[3]))
    t=time();b=P.elements_mesh(els;label="30p30n",fine=parse(Float64,get(ENV,"FINE","1")),dn1=parse(Float64,get(ENV,"DN1","2e-6")),settings=fill((rows=parse(Int,get(ENV,"ROWS","56")),),3));g=P.build_faces(b);@printf("%d cells, %.1f s; largest face angle %.0f, smallest volume %.1e\n",g.nc,time()-t,maximum(g.theta),minimum(g.vol))
    for c in b.c;println("  ",c.label,": ",c.NIF," wall faces, ",c.NIW," x ",c.NS," behind the edge, ",c.NJ," rows");end;@printf("  faces over 60 deg: %d, over 70: %d\n",count(>(60),g.theta),count(>(70),g.theta));for q in sortperm(g.theta;rev=true)[1:4];@printf("  %.0f deg at (%.4f, %.4f)\n",g.theta[q],g.xf[q],g.yf[q]);end
    n=reduce(vcat,[[vec(permutedims(c.X));vec(permutedims(c.Xs))] for c in b.c]);v=reduce(vcat,[[vec(permutedims(c.Y));vec(permutedims(c.Ys))] for c in b.c])
    serialize(ARGS[2],(;blocks=[(;c.X,c.Y,nw=c.NIW,c.Xs,c.Ys) for c in b.c],xn=[n;b.xn],yn=[v;b.yn],c=b.cells,far=b.far))
end
Base.invokelatest(main)
