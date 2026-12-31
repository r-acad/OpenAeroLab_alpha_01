# tri.jl: a graded triangle mesh between closed loops of fixed nodes: Delaunay by insertion (Bowyer and Watson), points placed by the frontal rule of Rebay (J. Comput. Phys. 106, 1993, 125-138).
# The boundary's nodes and edges are kept exactly. Signs of the two tests are decided in Float64 and, when too close to call, in BigFloat.
module Tri
const DBG=Ref(0);const DBG2=Ref(0)
mutable struct T
    x::Vector{Float64}; y::Vector{Float64}
    v::Vector{NTuple{3,Int}}          # counter-clockwise nodes
    n::Vector{NTuple{3,Int}}          # neighbour across the side opposite node k (0: none)
    live::BitVector
    fixed::Set{NTuple{2,Int}}         # boundary edges (small, large): no cavity crosses them
    last::Int
end
ek(a,b)=a<b ? (a,b) : (b,a)
function orient(ax,ay,bx,by,cx,cy)
    l=(bx-ax)*(cy-ay);r=(by-ay)*(cx-ax);d=l-r;abs(d)>4e-16*(abs(l)+abs(r)) && return d
    A(x)=BigFloat(x;precision=400);Float64((A(bx)-A(ax))*(A(cy)-A(ay))-(A(by)-A(ay))*(A(cx)-A(ax)))
end
function incircle(ax,ay,bx,by,cx,cy,dx,dy)
    f(ax,ay,bx,by,cx,cy)=(a2=ax*ax+ay*ay;b2=bx*bx+by*by;c2=cx*cx+cy*cy;ax*(by*c2-b2*cy)-ay*(bx*c2-b2*cx)+a2*(bx*cy-by*cx))
    u=(ax-dx,ay-dy,bx-dx,by-dy,cx-dx,cy-dy);d=f(u...);m=maximum(abs,u);abs(d)>1e-14*m^4 && return d
    A(x)=BigFloat(x;precision=600);Float64(f(A(ax)-A(dx),A(ay)-A(dy),A(bx)-A(dx),A(by)-A(dy),A(cx)-A(dx),A(cy)-A(dy)))
end
ori(t,a,b,c)=orient(t.x[a],t.y[a],t.x[b],t.y[b],t.x[c],t.y[c])
function locate(t,px,py)
    k=t.live[t.last] ? t.last : findfirst(t.live)
    for _ in 1:4length(t.v)
        a=t.v[k];nxt=0
        for s in 1:3;b=a[mod1(s+1,3)];c=a[mod1(s+2,3)];if orient(t.x[b],t.y[b],t.x[c],t.y[c],px,py)<0;nxt=t.n[k][s];break;end;end
        nxt==0 && return k;k=nxt
    end
    error("the point ($px, $py) was not found in the mesh")
end
setn!(t,k,old,new)=(k==0 || (q=t.n[k];t.n[k]=(q[1]==old ? new : q[1],q[2]==old ? new : q[2],q[3]==old ? new : q[3]));nothing)
"Insert a point; returns the new triangles, or nothing when it falls on a node or the cavity is not star-shaped (a point too near a fixed edge)."
function insert!(t,px,py;start=0)
    k0=start>0 ? start : locate(t,px,py);cav=[k0];in_=Set(cav);q=1
    while q<=length(cav)
        k=cav[q];q+=1
        for s in 1:3
            m=t.n[k][s];(m==0 || m in in_) && continue
            a=t.v[k];ek(a[mod1(s+1,3)],a[mod1(s+2,3)]) in t.fixed && continue
            w=t.v[m];incircle(t.x[w[1]],t.y[w[1]],t.x[w[2]],t.y[w[2]],t.x[w[3]],t.y[w[3]],px,py)>0 && (push!(cav,m);push!(in_,m))
        end
    end
    rim=NTuple{4,Int}[]                                  # (a, b, outside, its triangle)
    for k in cav, s in 1:3
        m=t.n[k][s];a=t.v[k];b=a[mod1(s+1,3)];c=a[mod1(s+2,3)]
        (m!=0 && m in in_) || push!(rim,(b,c,m,k))
    end
    all(r->orient(t.x[r[1]],t.y[r[1]],t.x[r[2]],t.y[r[2]],px,py)>0,rim) || return nothing
    push!(t.x,px);push!(t.y,py);p=length(t.x);new=Int[];from=Dict{Int,Int}()
    for r in rim;push!(t.v,(p,r[1],r[2]));push!(t.n,(r[3],0,0));push!(t.live,true);k=length(t.v);push!(new,k);from[r[1]]=k;setn!(t,r[3],r[4],k);end
    for k in new;c=t.v[k][3];b=t.v[k][2];nk=from[c];o=0;for j in new;t.v[j][3]==b && (o=j;break);end;t.n[k]=(t.n[k][1],nk,o);end
    for k in cav;t.live[k]=false;end;t.last=new[1];new
end
function circum(t,k)
    a,b,c=t.v[k];ax=t.x[a];ay=t.y[a];bx=t.x[b]-ax;by=t.y[b]-ay;cx=t.x[c]-ax;cy=t.y[c]-ay;d=2(bx*cy-by*cx);b2=bx^2+by^2;c2=cx^2+cy^2
    ux=(cy*b2-by*c2)/d;uy=(bx*c2-cx*b2)/d;ax+ux,ay+uy,hypot(ux,uy)
end
"Swap the diagonal of the two triangles k and its neighbour across side s."
function swap!(t,k,s)
    m=t.n[k][s];a=t.v[k][s];b=t.v[k][mod1(s+1,3)];c=t.v[k][mod1(s+2,3)];r=findfirst(==(k),t.n[m]);d=t.v[m][r]
    kb=t.n[k][mod1(s+1,3)];kc=t.n[k][mod1(s+2,3)];q=findfirst(==(b),t.v[m]);mb=t.n[m][q];q=findfirst(==(c),t.v[m]);mc=t.n[m][q]   # kb: across (c,a); kc: across (a,b); mb: across (c,d); mc: across (d,b)
    t.v[k]=(a,b,d);t.n[k]=(mc,m,kc);t.v[m]=(a,d,c);t.n[m]=(mb,kb,k);setn!(t,mc,m,k);setn!(t,kb,k,m);nothing
end
"""
    mesh(loops, h; ...) -> (x, y, triangles)

`loops`: closed loops of nodes (vectors of (x, y)), the domain on their left: the outer one counter-clockwise, the inner ones clockwise. `h(x, y)`: the wanted edge length.
"""
function mesh(loops,h;maxpts=400_000,smooth=30)
    P=reduce(vcat,loops);x=first.(P);y=last.(P);n=length(x);cx=(maximum(x)+minimum(x))/2;cy=(maximum(y)+minimum(y))/2;L=20max(maximum(x)-minimum(x),maximum(y)-minimum(y))
    t=T([cx-L;cx+L;cx],[cy-L;cy-L;cy+L],[(1,2,3)],[(0,0,0)],trues(1),Set{NTuple{2,Int}}(),1)
    ids=zeros(Int,n);for i in 1:n;insert!(t,x[i],y[i])===nothing && error("boundary node $i coincides with another");ids[i]=length(t.x);end
    edges=NTuple{2,Int}[];o=0;for l in loops;m=length(l);for i in 1:m;push!(edges,(ids[o+i],ids[o+mod1(i+1,m)]));end;o+=m;end
    recover!(t,edges);t.fixed=Set(ek(e...) for e in edges)
    # the triangles inside: left of a boundary edge, and all reached from them without crossing one
    left=Dict{NTuple{2,Int},Int}();for k in eachindex(t.v);t.live[k] || continue;a=t.v[k];for s in 1:3;left[(a[s],a[mod1(s+1,3)])]=k;end;end
    ins=falses(length(t.v));st=Int[left[e] for e in edges];for k in st;ins[k]=true;end
    while !isempty(st);k=pop!(st);a=t.v[k];for s in 1:3;m=t.n[k][s];(m==0 || ins[m] || ek(a[mod1(s+1,3)],a[mod1(s+2,3)]) in t.fixed) && continue;ins[m]=true;push!(st,m);end;end
    for k in eachindex(t.v);(t.live[k] && !ins[k]) || continue;t.live[k]=false;for s in 1:3;setn!(t,t.n[k][s],k,0);end;end
    nb=n+3;length(t.x)==nb || error("node count");front!(t,h,maxpts);for r in 1:smooth;relax!(t,nb,h);delaunay!(t);end
    keep=findall(t.live);t.x,t.y,t.v[keep],nb,ids
end
"Make every wanted edge an edge of the triangulation by swaps (Sloan 1993)."
function recover!(t,edges)
    for (a,b) in edges
        for pass in 1:10_000
            have=false;hit=(0,0)
            for k in eachindex(t.v)
                t.live[k] || continue;v=t.v[k];(a in v && b in v) && (have=true;break)
                s=findfirst(==(a),v);s===nothing && continue
                c=v[mod1(s+1,3)];d=v[mod1(s+2,3)];(ori(t,a,b,c)<0 && ori(t,a,b,d)>0 && ori(t,c,d,a)*ori(t,c,d,b)<0) && (hit=(k,s))
            end
            have && break;hit[1]==0 && error("boundary edge $((t.x[a],t.y[a])) to $((t.x[b],t.y[b])) passes through a node")
            # walk along the edge and swap the first convex pair
            k,s=hit;done=false
            for _ in 1:1000
                m=t.n[k][s];r=findfirst(==(k),t.n[m]);p=t.v[k][s];q=t.v[m][r];c=t.v[k][mod1(s+1,3)];d=t.v[k][mod1(s+2,3)]
                if ori(t,p,q,c)*ori(t,p,q,d)<0;swap!(t,k,s);done=true;break;end
                w=t.v[m];side=ori(t,a,b,q);nxt=side>0 ? findfirst(==(d),w) : findfirst(==(c),w);k=m;s=nxt
            end
            done || error("boundary edge not recovered")
        end
    end
end
function front!(t,h,maxpts)
    ratio(k)=((cx,cy,R)=circum(t,k);a=t.v[k];gx=(t.x[a[1]]+t.x[a[2]]+t.x[a[3]])/3;gy=(t.y[a[1]]+t.y[a[2]]+t.y[a[3]])/3;r=R*sqrt(3)/h(gx,gy);isfinite(r) ? r : 1e300)
    OK=1.25;rt=[t.live[k] ? ratio(k) : 0. for k in eachindex(t.v)];heap=[(rt[k],k) for k in eachindex(t.v) if t.live[k] && rt[k]>OK];sort!(heap);tries=0;banned=Set{Int}()
    isfront(k,s)=(m=t.n[k][s];m==0 || rt[m]<=OK || m in banned)
    wait=Int[]
    while !isempty(heap)
        i=0;for q in length(heap):-1:1;k=heap[q][2];if !t.live[k];deleteat!(heap,q);elseif any(s->isfront(k,s),1:3);i=q;break;end;end
        i==0 && break;(_,k)=heap[i];deleteat!(heap,i);length(t.x)>maxpts && error("more than $maxpts points")
        cx,cy,R=circum(t,k);a=t.v[k];best=0;bl=Inf;for s in 1:3;isfront(k,s) || continue;l=hypot(t.x[a[mod1(s+1,3)]]-t.x[a[mod1(s+2,3)]],t.y[a[mod1(s+1,3)]]-t.y[a[mod1(s+2,3)]]);l<bl && (bl=l;best=s);end
        b=a[mod1(best+1,3)];c=a[mod1(best+2,3)];mx=(t.x[b]+t.x[c])/2;my=(t.y[b]+t.y[c])/2;p=bl/2;ex=cx-mx;ey=cy-my;q=hypot(ex,ey)
        nx=-(t.y[c]-t.y[b])/bl;ny=(t.x[c]-t.x[b])/bl;inside=ex*nx+ey*ny                                     # the side of the edge the triangle is on
        rho=h(mx,my)/sqrt(3);if !isfinite(q) || q>1e6*bl;d=max(rho,p);d+=sqrt(d^2-p^2);X=(mx+d*nx,my+d*ny);elseif q<1e-12*bl || inside<=0;X=(cx,cy);else;Rm=min(max(rho,p),(p^2+q^2)/(2q));d=Rm+sqrt(max(Rm^2-p^2,0.));X=(mx+d*nx,my+d*ny);end
        k1=try;t.last=k;locate_in(t,X...,k);catch;0;end;new=(k1==0 || crowded(t,k1,X...,h)) ? nothing : insert!(t,X...;start=k1);DBG[]+=k1==0;DBG2[]+=(k1!=0 && new===nothing)
        if new===nothing;push!(banned,k);continue;end
        resize!(rt,length(t.v));for j in new;rt[j]=ratio(j);if rt[j]>OK;z=(rt[j],j);insert_sorted!(heap,z);end;end
    end
end
"Is a point too near a node (0.6 of the wanted length) or a boundary edge (0.4) of the triangle that holds it?"
function crowded(t,k,px,py,h)
    a=t.v[k];H=h(px,py)
    for s in 1:3
        b=a[s];c=a[mod1(s+1,3)];l=hypot(t.x[c]-t.x[b],t.y[c]-t.y[b]);hypot(px-t.x[b],py-t.y[b])<0.6H && return true
        ek(b,c) in t.fixed && orient(t.x[b],t.y[b],t.x[c],t.y[c],px,py)/l<0.4min(H,l) && return true
    end
    false
end
insert_sorted!(h,z)=Base.insert!(h,searchsortedfirst(h,z),z)
"Walk from k to the triangle holding the point, not crossing a boundary: 0 when a boundary is in the way."
function locate_in(t,px,py,k)
    for _ in 1:10_000
        a=t.v[k];nxt=-1
        for s in 1:3;b=a[mod1(s+1,3)];c=a[mod1(s+2,3)];if orient(t.x[b],t.y[b],t.x[c],t.y[c],px,py)<0;nxt=t.n[k][s];break;end;end
        nxt==-1 && return k;nxt==0 && return 0;k=nxt
    end
    0
end
"One step of smoothing: every neighbour proposes the point at the wanted distance from itself on the line to the node; the node goes to the mean of them, when no triangle is turned over or gets a worse shape."
function relax!(t,nb,h)
    N=length(t.x);star=[Int[] for _ in 1:N];for k in eachindex(t.v);t.live[k] || continue;for s in 1:3;push!(star[t.v[k][s]],k);end;end
    shape(k)=(v=t.v[k];A=ori(t,v...);l=0.;for s in 1:3;l+=(t.x[v[s]]-t.x[v[mod1(s+1,3)]])^2+(t.y[v[s]]-t.y[v[mod1(s+1,3)]])^2;end;A/l*3.4641016)
    for p in nb+1:N
        isempty(star[p]) && continue;px=t.x[p];py=t.y[p];X=0.;Y=0.;W=0
        for k in star[p];v=t.v[k];s=findfirst(==(p),v);q=v[mod1(s+1,3)];dx=px-t.x[q];dy=py-t.y[q];l=hypot(dx,dy);H=h((px+t.x[q])/2,(py+t.y[q])/2);X+=t.x[q]+H*dx/l;Y+=t.y[q]+H*dy/l;W+=1;end
        q0=minimum(shape,star[p])
        for f in (1.,0.5,0.25);t.x[p]=px+f*(X/W-px);t.y[p]=py+f*(Y/W-py);minimum(shape,star[p])>min(q0,.75) && break;t.x[p]=px;t.y[p]=py;end
    end
end
function delaunay!(t)
    for sweep in 1:20
        n=0
        for k in eachindex(t.v);t.live[k] || continue
            for s in 1:3;m=t.n[k][s];m==0 && continue;a=t.v[k];ek(a[mod1(s+1,3)],a[mod1(s+2,3)]) in t.fixed && continue
                r=findfirst(==(k),t.n[m]);d=t.v[m][r];if incircle(t.x[a[1]],t.y[a[1]],t.x[a[2]],t.y[a[2]],t.x[a[3]],t.y[a[3]],t.x[d],t.y[d])>1e-14*hypot(t.x[a[1]]-t.x[d],t.y[a[1]]-t.y[d])^4;swap!(t,k,s);n+=1;break;end
            end
        end
        n==0 && break
    end
end
end
