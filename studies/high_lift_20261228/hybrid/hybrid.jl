# hybrid.jl: today's wall layers and a short wake strip round a section, four-sided cells (each triangle of tri.jl cut in three) from there to the far field
include("tri.jl");include("outline.jl");include("block.jl")
"""
    wall_block(X, Y, NIW, NIF; jm, Lw, ds1, dsm, dse, grow, power) -> (X, Y, NIW)

Rows 1 to `jm` of a C mesh round the section, and a new wake strip of length `Lw` along the old cut: spacing from the wall's own at the trailing edge, at most `dsm`, `dse` at its end;
the rows open from the wall's spacing at the trailing edge to equal heights at the end.
"""
function wall_block(X,Y,NIW,NIF;jm=65,Lw=0.4,dsm=0.012,dse=0.004,grow=0.1,power=1.5)
    f=NIW+1:NIW+NIF+1;iu=NIW+NIF+1;il=NIW+1;cx=X[iu:end,1];cy=Y[iu:end,1];s=[0;cumsum(hypot.(diff(cx),diff(cy)))];ds1=min(hypot(X[iu,1]-X[iu-1,1],Y[iu,1]-Y[iu-1,1]),hypot(X[il+1,1]-X[il,1],Y[il+1,1]-Y[il,1]))
    at(q)=(k=clamp(searchsortedlast(s,q),1,length(s)-1);w=(q-s[k])/(s[k+1]-s[k]);(cx[k]+w*(cx[k+1]-cx[k]),cy[k]+w*(cy[k+1]-cy[k])))
    size(q)=min(ds1+grow*q,dsm,dse+grow*(Lw-q));N=20000;u=range(0,Lw;length=N+1);c=[0;cumsum([Lw/N/size((u[k]+u[k+1])/2) for k in 1:N])];nw=2round(Int,c[end]/2);c.*=nw/c[end]
    q=[(k=clamp(searchsortedlast(c,Float64(m)),1,N);u[k]+(m-c[k])/(c[k+1]-c[k])*(u[k+1]-u[k])) for m in 0:nw];q[end]=Lw
    NI=2nw+NIF;A=zeros(NI+1,jm);B=zeros(NI+1,jm);A[nw+1:nw+NIF+1,:]=X[f,1:jm];B[nw+1:nw+NIF+1,:]=Y[f,1:jm]
    for (i0,sg,side) in ((iu,1,1),(il,-1,-1))
        d=[hypot(X[i0,j]-X[i0,1],Y[i0,j]-Y[i0,1]) for j in 1:jm];e=[(X[i0,j]-X[i0,1],Y[i0,j]-Y[i0,1])./max(d[j],1e-300) for j in 1:jm];e[1]=e[2]
        for m in 1:nw
            b=(q[m+1]/Lw)^power;x0,y0=at(q[m+1]);a=at(max(q[m+1]-1e-3,0.));z=at(min(q[m+1]+1e-3,Lw));l=hypot(z[1]-a[1],z[2]-a[2]);nx=-sg*(z[2]-a[2])/l;ny=sg*(z[1]-a[1])/l;t=min(1.,q[m+1]/(0.25Lw));t=t*t*(3-2t)
            for j in 1:jm;h=(1-b)*d[j]+b*d[end]*(j-1)/(jm-1);vx=(1-t)*e[j][1]+t*nx;vy=(1-t)*e[j][2]+t*ny;v=hypot(vx,vy);i=side>0 ? nw+NIF+1+m : nw+1-m;A[i,j]=x0+h*vx/v;B[i,j]=y0+h*vy/v;end
        end
    end
    A,B,nw
end
"""
    fill_quads(blocks; R, nfar, g, sources) -> (xn, yn, cells, far)

Four-sided cells between the outer edges of the wall blocks (X, Y, NIW), or ElementBlocks with a strip behind the edge, and a circle of radius `R` about (0.5, 0). Nodes: those of the blocks first
(block by block, (i-1)*jm + j, then the strip's (st-1)*(ns+1) + js), then new ones.
Every second node of an outer edge is a corner of a triangle, the one between the middle of its side. `g`: growth of the triangles' sides with the distance; `sources`: (x, y, side) of further points.
"""
function fill_quads(blocks;R=40.,nfar=48,g=0.2,sources=NTuple{3,Float64}[],smooth=30,center=(0.5,0.))
    xn=Float64[];yn=Float64[];loops=Vector{NTuple{2,Float64}}[];ids=Int[];mid=Dict{NTuple{2,Int},Int}()
    for b in blocks
        X,Y=b isa Tuple ? (b[1],b[2]) : (b.X,b.Y);Xs,Ys=b isa Tuple ? (zeros(0,0),zeros(0,0)) : (b.Xs,b.Ys);NI,jm=size(X).-(1,0);n1,ns=size(Xs).-(0,1);(iseven(NI) && isodd(jm) && (n1==0 || iseven(ns))) || error("even numbers of cells are needed along the outer edge")
        o=length(xn);n(i,j)=o+(i-1)*jm+j;e(js)=o+(NI+1)*jm+(n1-1)*(ns+1)+js;append!(xn,vec(permutedims(X)));append!(yn,vec(permutedims(Y)));append!(xn,vec(permutedims(Xs)));append!(yn,vec(permutedims(Ys)))
        ring=[[n(i,jm) for i in 1:NI];[n(NI+1,j) for j in jm:-1:2];[n(NI+1,1)];(n1==0 ? Int[] : [[e(js) for js in ns:-1:2];[n(1,1)]]);[n(1,j) for j in 2:jm-1]]
        push!(loops,[(xn[k],yn[k]) for k in ring[1:2:end]]);append!(ids,ring[1:2:end]);for q in 1:2:length(ring);mid[Tri.ek(ring[q],ring[mod1(q+2,length(ring))])]=ring[q+1];end
    end
    nb=length(ids);sx=Float64[];sy=Float64[];sh=Float64[]
    for l in loops, k in eachindex(l);p=l[k];a=l[mod1(k+1,length(l))];b=l[mod1(k-1,length(l))];push!(sx,p[1]);push!(sy,p[2]);push!(sh,(hypot(a[1]-p[1],a[2]-p[2])+hypot(b[1]-p[1],b[2]-p[2]))/2);end
    for s in sources;push!(sx,s[1]);push!(sy,s[2]);push!(sh,s[3]);end
    hf=2pi*R/nfar;h(x,y)=(m=hf;@inbounds @simd for k in eachindex(sx);m=min(m,sh[k]+g*sqrt((x-sx[k])^2+(y-sy[k])^2));end;m)
    far=[(center[1]+R*cos(2pi*k/nfar),center[2]+R*sin(2pi*k/nfar)) for k in 0:nfar-1];push!(loops,far)
    tx,ty,tv,_,bid=Tri.mesh(loops,h;smooth);map_=Dict{Int,Int}();for k in 1:nb;map_[bid[k]]=ids[k];end;fk=Dict{Int,Int}();for k in 1:nfar;fk[bid[nb+k]]=k;end
    node(p)=get!(map_,p) do;push!(xn,tx[p]);push!(yn,ty[p]);length(xn);end
    fe=NTuple{2,Int}[];cells=NTuple{4,Int}[]
    side(a,b,pa,pb)=get!(mid,Tri.ek(a,b)) do
        if haskey(fk,pa) && haskey(fk,pb) && mod(fk[pb]-fk[pa],nfar) in (1,nfar-1);t=2pi*((mod(fk[pb]-fk[pa],nfar)==1 ? fk[pa] : fk[pb])-1+0.5)/nfar;push!(xn,center[1]+R*cos(t));push!(yn,center[2]+R*sin(t))
        else;push!(xn,(xn[a]+xn[b])/2);push!(yn,(yn[a]+yn[b])/2);end;length(xn);end
    for v in tv
        a=node.(v);m=(side(a[1],a[2],v[1],v[2]),side(a[2],a[3],v[2],v[3]),side(a[3],a[1],v[3],v[1]));push!(xn,sum(xn[q] for q in (a...,m...))/6);push!(yn,sum(yn[q] for q in (a...,m...))/6);c=length(xn)
        push!(cells,(a[1],m[1],c,m[3]),(a[2],m[2],c,m[1]),(a[3],m[3],c,m[2]))
        for s in 1:3;p=v[s];r=v[mod1(s+1,3)];(haskey(fk,p) && haskey(fk,r) && mod(fk[r]-fk[p],nfar)==1) && push!(fe,(a[s],m[s]),(m[s],a[mod1(s+1,3)]));end
    end
    (xn,yn,cells,fe)
end
"Sources of size `h0 + slope*s` along the wake behind (x0, y0), direction `e`, to `L`; half width w0 + spread*s."
wake_sources(x0,y0;h0,slope,L,e=(1.,0.),w0=0.,spread=0.)=NTuple{3,Float64}[(x0+s*e[1]-w*e[2],y0+s*e[2]+w*e[1],h0+slope*s) for s in (k=0.;v=Float64[];while k<L;push!(v,k);k+=(h0+slope*k)/2;end;v) for w in ((w0+spread*s)*c for c in (-1,-.5,0,.5,1))]
