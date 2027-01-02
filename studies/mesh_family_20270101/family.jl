# family.jl : meshes of one family from one smooth map (STANDARD_V2, row V2: "ONE spacing law with every length divided by r").
# The app's Fine mesh is read as a smooth function of its two cell indices (cubic splines through its nodes, not-a-knot ends, separate pieces for the two wakes and the wall)
# and read off again at other cell counts. Every interval and every growth ratio then follows the count: interval / r, growth^(1/r). Every wall node is put on the section's own curve.
using LinearAlgebra
"The matrix that turns n + 1 nodal values (uniform index) into the values of their cubic spline at m + 1 evenly spaced places."
function spline_matrix(n::Int,m::Int)
    n==m && return Matrix{Float64}(I,n+1,n+1)
    A=zeros(n+1,n+1);B=zeros(n+1,n+1)                                                                   # second derivatives z: A z = B y
    for k in 2:n;A[k,k-1]=1;A[k,k]=4;A[k,k+1]=1;B[k,k-1]=6;B[k,k]=-12;B[k,k+1]=6;end
    A[1,1:3].=(1,-2,1);A[n+1,n-1:n+1].=(1,-2,1)                                                          # not-a-knot
    Z=A\B;W=zeros(m+1,n+1)
    for q in 0:m
        t=q*n/m;k=min(floor(Int,t+1e-12),n-1);f=t-k;f=abs(f)<1e-12 ? 0. : f;g=1-f
        W[q+1,k+1]+=g;W[q+1,k+2]+=f;@views W[q+1,:].+=(g^3-g)/6 .*Z[k+1,:].+(f^3-f)/6 .*Z[k+2,:]
    end
    W
end
"The mesh `b` (closed trailing edge) with nif wall cells, niw cells along each wake and nj across. `curve`: the section's curve (P.section_curve)."
function resample(P,b,curve,nif::Int,niw::Int,nj::Int)
    b.NS==0 || error("only for a closed trailing edge");(nif,niw,nj)==(b.NIF,b.NIW,b.NJ) && return b
    lo,up=b.NIW+1,b.NIW+b.NIF+1;w=lo:up;s=zeros(length(w));from=0.;off=0.
    for (m,i) in enumerate(w);g=m==1 ? 0. : from+hypot(b.X[i,1]-b.X[i-1,1],b.Y[i,1]-b.Y[i-1,1]);s[m],d=P.nearest_arc(curve,b.X[i,1],b.Y[i,1],g,from);off=max(off,d);from=s[m];end
    off<=1e-6 || error("a wall node is $off c from the curve")
    Ww=spline_matrix(b.NIW,niw);Wf=spline_matrix(b.NIF,nif);Wj=spline_matrix(b.NJ,nj)'
    join3(X)=vcat(Ww*X[1:lo,:],(Wf*X[w,:])[2:end,:],(Ww*X[up:end,:])[2:end,:])*Wj
    X,Y=join3(b.X),join3(b.Y);a=niw+1;e=niw+nif+1;n=2niw+nif
    X[1:a,1].=reverse(X[e:n+1,1]);Y[1:a,1].=reverse(Y[e:n+1,1])                                           # the two sides of the wake cut are the same nodes
    sf=Wf*s;all(diff(sf).>0) || error("the wall nodes are out of order");moved=0.
    for (m,i) in enumerate(a:e)
        px,py=m==1 ? (b.X[lo,1],b.Y[lo,1]) : m==nif+1 ? (b.X[up,1],b.Y[up,1]) : curve(sf[m]);ex,ey=px-X[i,1],py-Y[i,1];moved=max(moved,hypot(ex,ey));d=0.;x0,y0=X[i,1],Y[i,1];X[i,1]=px;Y[i,1]=py
        for j in 2:nj+1;x,y=X[i,j],Y[i,j];d+=hypot(x-x0,y-y0);x0,y0=x,y;d<P.REFINE_FADE || break;t=d/P.REFINE_FADE;f=(1-t)^2*(1+2t);X[i,j]=x+f*ex;Y[i,j]=y+f*ey;end
    end
    X[a,1]==X[e,1] && Y[a,1]==Y[e,1] || error("the trailing edge is open")
    c=P.CBlocks(string(b.label,"+r",nif),n,nj,niw,nif,X,Y,fill(b.kind[1],n),0,0,zeros(0,0),zeros(0,0),b.level,(P.h64(X),P.h64(Y),"",""))
    c,moved
end
"What the standard compares between two levels: first-cell height, intervals at nose and trailing edge, growth, cell quality."
function measures(b)
    lo,up=b.NIW+1,b.NIW+b.NIF+1;h=[hypot(b.X[i,2]-b.X[i,1],b.Y[i,2]-b.Y[i,1]) for i in lo:up];ds=[hypot(b.X[i+1,1]-b.X[i,1],b.Y[i+1,1]-b.Y[i,1]) for i in lo:up-1];le=argmin(b.X[lo:up,1])
    gr=Float64[];for i in lo:4:up,j in 2:b.NJ;d=hypot(b.X[i,j]-b.X[i,1],b.Y[i,j]-b.Y[i,1]);d>.02 && break;push!(gr,hypot(b.X[i,j+1]-b.X[i,j],b.Y[i,j+1]-b.Y[i,j])/hypot(b.X[i,j]-b.X[i,j-1],b.Y[i,j]-b.Y[i,j-1]));end;sort!(gr)
    bad=0;worst=180.;for i in 1:b.NI,j in 1:b.NJ;p=((b.X[i,j],b.Y[i,j]),(b.X[i+1,j],b.Y[i+1,j]),(b.X[i+1,j+1],b.Y[i+1,j+1]),(b.X[i,j+1],b.Y[i,j+1]));for k in 1:4;u=p[mod1(k+1,4)].-p[k];v=p[mod1(k-1,4)].-p[k];c=u[1]*v[2]-u[2]*v[1];c>0 || (bad+=1);worst=min(worst,atand(c,u[1]*v[1]+u[2]*v[2]));end;end
    q(p)=gr[clamp(ceil(Int,p*length(gr)),1,end)];x=b.X[lo:up,1];xm=(x[1:end-1].+x[2:end])./2;rng(l,h_)=maximum(ds[(xm.>l).&(xm.<h_)]);rat=maximum(max.(ds[2:end]./ds[1:end-1],ds[1:end-1]./ds[2:end]));turn=(a=atand.(diff(b.Y[lo:up,1]),diff(x));maximum(abs(rem(a[k+1]-a[k],360,RoundNearest)) for k in 1:length(a)-1))
    (;cells=b.NI*b.NJ,h_med=sort(h)[length(h)÷2],ds_le=ds[le],ds_te=ds[1],ds_mid=rng(.3,.6),ds_max=maximum(ds),wake1=hypot(b.X[up+1,1]-b.X[up,1],b.Y[up+1,1]-b.Y[up,1]),g50=q(.5),g95=q(.95),ratio=rat,turn,corner=worst,bad)
end
const LEVELS=Dict("c"=>(426,86,94),"m"=>(640,128,142),"f"=>(960,192,214),"x"=>(1440,288,320))                # r = 1.5 between neighbours; m is the app's Fine mesh itself, node for node
