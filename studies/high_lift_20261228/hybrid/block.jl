# block.jl: the wall block of one element among others: wall rows squeezed where another element is near, a strip of cells behind the thick trailing edge
struct ElementBlock;X::Matrix{Float64};Y::Matrix{Float64};nw::Int;Xs::Matrix{Float64};Ys::Matrix{Float64};end     # as CBlocks: (i, j) nodes, wake columns at both ends; strip (st, js), lower side to upper side
_spread(f,L,even)=(N=20000;u=range(0,L;length=N+1);c=[0;cumsum([L/N/f((u[k]+u[k+1])/2) for k in 1:N])];n=max(2,even ? 2round(Int,c[end]/2) : round(Int,c[end]));c.*=n/c[end];q=[(k=clamp(searchsortedlast(c,Float64(m)),1,N);u[k]+(m-c[k])/(c[k+1]-c[k])*(u[k+1]-u[k])) for m in 0:n];q[end]=L;q)
"Values limited to a slope g along s, both ways."
function _limit!(v,s,g);for k in 2:length(v);v[k]=min(v[k],v[k-1]+g*(s[k]-s[k-1]));end;for k in length(v)-1:-1:1;v[k]=min(v[k],v[k+1]+g*(s[k+1]-s[k]));end;v;end
"Heights of n cells from h1 growing evenly to the total H."
function _layers(h1,H,n);n*h1>=H && return collect(range(0,H;length=n+1));lo,hi=1.0,3.0;for _ in 1:80;r=(lo+hi)/2;h1*(r^n-1)/(r-1)>H ? (hi=r) : (lo=r);end;r=(lo+hi)/2;d=[h1*(r^j-1)/(r-1) for j in 0:n];d.*=H/d[end];d;end
near(p,polys)=minimum(minimum(hypot(p[1]-q[1],p[2]-q[2]) for q in P) for P in polys;init=Inf)
"""
    element_block(o, others; dn1, H, rows, dsmax, dste, turn, Lw, ns, share, path) -> ElementBlock

`o` the element's outline, `others` the outlines (points) of the rest. Spacing along the wall: `dsmax` at most, `turn` degrees of bend a cell, `dste` at the trailing edge, 0.1 of the distance to another
element, growing by 0.12 a unit of length. Rows: `rows` cells, first `dn1`, together `H` or `share` of the distance to another element or 0.4 of a hollow's radius. Strip of length `Lw` along `path(s)`
(point and direction; straight along the bisector without one), `ns` cells across the edge. `fan`: the columns beside the trailing edge, narrow at the wall, lean away from it with height (this much sideways a unit of height at most).
"""
function element_block(o,others;dn1=7e-6,H=0.06,rows=48,dsmax=0.01,dste=4e-4,turn=5.,Lw=0.2,ns=24,share=0.36,path=nothing,dsend=nothing,fan=0.5)
    S=o.s[end];m=6000;sg=collect(range(0,S;length=m+1));P=[at(o,s) for s in sg];F=[frame(o,s) for s in sg];D=[near(p,others) for p in P]
    f=[min(dsmax,deg2rad(turn)/max(abs(F[k][2]),1e-9),0.1D[k],dste+0.12min(sg[k],S-sg[k])) for k in 1:m+1];_limit!(f,sg,0.12);lin(v,s)=(k=clamp(floor(Int,s/S*m)+1,1,m);w=s/S*m-(k-1);v[k]*(1-w)+v[k+1]*w)
    q=_spread(s->lin(f,s),S,true);nf=length(q)-1;h=[min(H,share*D[k],F[k][2]<0 ? -0.4/F[k][2] : H) for k in 1:m+1];_limit!(h,sg,0.25)
    # directions: the normals, evened out along the wall over a length that grows with the height
    nx=[F[k][1][1] for k in 1:m+1];ny=[F[k][1][2] for k in 1:m+1];cs(v)=[0;cumsum((v[1:end-1].+v[2:end])./2 .* (S/m))];cx,cy=cs(nx),cs(ny)
    function dir(s,w);local a,b,x,y,l;a=max(0.,s-w);b=min(S,s+w);w=min(s-a,b-s);w<1e-9 && return (lin(nx,s),lin(ny,s));x=lin(cx,s+w)-lin(cx,s-w);y=lin(cy,s+w)-lin(cy,s-w);l=hypot(x,y);(x/l,y/l);end
    lean(a,d)=fan*d*a/(a+0.004)*exp(-a/0.12)
    function column(s,n)                                                                   # the first n+1 points over the foot s
        local d,p,c,e
        d=_layers(dn1,lin(h,s),rows);p=at(o,s);c=[p];for j in 1:n;e=dir(s,0.4*(d[j]+d[j+1]));p=(p[1]+(d[j+1]-d[j])*e[1],p[2]+(d[j+1]-d[j])*e[2]);push!(c,p);end;c
    end
    wall=zeros(nf+1,rows+1,2)
    for i in 1:nf+1
        d=_layers(dn1,lin(h,q[i]),rows);for j in 0:rows;s=q[i]+lean(q[i],d[j+1])-lean(S-q[i],d[j+1]);wall[i,j+1,1],wall[i,j+1,2]=column(s,j)[end];end
    end
    # the strip behind the edge
    lo=at(o,0.);up=at(o,S);t0=hypot(up[1]-lo[1],up[2]-lo[2]);c0=((up[1]+lo[1])/2,(up[2]+lo[2])/2);nl=F[1][1];nu=F[end][1];b=(nu[2]-nl[2],-(nu[1]-nl[1]));l=hypot(b...);e0=(b[1]/l,b[2]/l)
    path===nothing && (path=s->((c0[1]+s*e0[1],c0[2]+s*e0[2]),e0));hw(s)=min(H,share*near(path(s)[1],others));wd=_spread(s->min(dste+0.12s,dsmax,something(dsend,dsmax)),Lw,false);nw=length(wd)-1
    ht=_limit!([hw(s) for s in wd],wd,0.25);half=(ns÷2);g=_layers(2.5dn1,t0/2,half);base=[-reverse(g[2:end]);0.;g[2:end]]                        # across the edge from below: fine at both corners
    base=[-(t0/2).+g;(t0/2).-reverse(g)[2:end]]
    NI=2nw+nf;X=zeros(NI+1,rows+1);Y=zeros(NI+1,rows+1);Xs=zeros(nw+1,ns+1);Ys=zeros(nw+1,ns+1);X[nw+1:nw+nf+1,:]=wall[:,:,1];Y[nw+1:nw+nf+1,:]=wall[:,:,2]
    hl(s)=(k=clamp(searchsortedlast(wd,s),1,nw);w=(s-wd[k])/(wd[k+1]-wd[k]);ht[k]*(1-w)+ht[k+1]*w);sm(x)=(x=clamp(x,0.,1.);x*x*(3-2x))
    function across(s)                                                                     # the strip's points at the distance s, and the two directions of the path there
        local c,e,n,w,v,hs,x,y,l,z
        c,e=path(s);n=(-e[2],e[1]);w=sm(s/(0.3Lw));v=min(1.,s/Lw)^1.5;hs=max(0.7hl(s)/rows,t0/ns);x=(up[1]-lo[1])/t0*(1-w)+w*n[1];y=(up[2]-lo[2])/t0*(1-w)+w*n[2];l=hypot(x,y)
        [(z=(1-v)*base[k]+v*hs*(k-1-half);(c[1]+z*x/l,c[2]+z*y/l)) for k in 1:ns+1],n,w,v
    end
    function legs(s,sd,nn)                                                                 # the first nn+1 points of the rows beside the strip, sd = 1 above, -1 below
        local z,n,w,v,i0,hh,he,d,p,c,r,g,ex,ey,l,ax,ay,dh
        z,n,w,v=across(s);i0=sd>0 ? nf+1 : 1;hh=hl(s)+(h[sd>0 ? end : 1]-ht[1])*(1-w);he=hh/rows;d=_layers(dn1,hh,rows);p=z[sd>0 ? end : 1];c=[p];r=0.;g=[0.]
        for j in 1:nn
            ex=wall[i0,j+1,1]-wall[i0,j,1];ey=wall[i0,j+1,2]-wall[i0,j,2];l=hypot(ex,ey);ax=(1-w)*ex/l+w*sd*n[1];ay=(1-w)*ey/l+w*sd*n[2];l=hypot(ax,ay);dh=(1-v)*(d[j+1]-d[j])+v*he;p=(p[1]+dh*ax/l,p[2]+dh*ay/l);push!(c,p);r+=dh;push!(g,r)
        end
        c,g
    end
    for m1 in 0:nw
        s=wd[m1+1];z=m1==0 ? [(c0[1]+b*(up[1]-lo[1])/t0,c0[2]+b*(up[2]-lo[2])/t0) for b in base] : across(s)[1];for k in 1:ns+1;Xs[m1+1,k],Ys[m1+1,k]=z[k];end;m1==0 && continue
        for (sd,i) in ((1,nw+nf+1+m1),(-1,nw+1-m1));g=legs(s,sd,rows)[2];for j in 0:rows;X[i,j+1],Y[i,j+1]=legs(min(Lw,s+lean(s,g[j+1])*(1-s/Lw)),sd,j)[1][end];end;end
    end
    ElementBlock(X,Y,nw,Xs,Ys)
end
"A path from the trailing edge that turns from the bisector into the direction of the nearest side of another element."
function path_along(o,poly2,Lw;turn=0.05)
    S=o.s[end];lo=at(o,0.);up=at(o,S);nl=frame(o,0.)[1];nu=frame(o,S)[1];b=(nu[2]-nl[2],-(nu[1]-nl[1]));l=hypot(b...);e=(b[1]/l,b[2]/l);p=((up[1]+lo[1])/2,(up[2]+lo[2])/2);n=2000;ds=1.02Lw/n;pts=[p];es=[e]
    for k in 1:n
        i=argmin([hypot(p[1]-q[1],p[2]-q[2]) for q in poly2]);a=poly2[max(1,i-3)];c=poly2[min(length(poly2),i+3)];t=(c[1]-a[1],c[2]-a[2]);l=hypot(t...);t=(t[1]/l,t[2]/l);t[1]*e[1]+t[2]*e[2]<0 && (t=(-t[1],-t[2]))
        i in (1,length(poly2)) && (t=e);r=min(1.,ds/turn);e=((1-r)*e[1]+r*t[1],(1-r)*e[2]+r*t[2]);l=hypot(e...);e=(e[1]/l,e[2]/l);p=(p[1]+ds*e[1],p[2]+ds*e[2]);push!(pts,p);push!(es,e)
    end
    s->(k=clamp(floor(Int,s/ds)+1,1,n);w=s/ds-(k-1);((pts[k][1]*(1-w)+pts[k+1][1]*w,pts[k][2]*(1-w)+pts[k+1][2]*w),es[k]))
end
