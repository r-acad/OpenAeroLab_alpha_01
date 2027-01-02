# regrow.jl : the same mesh with its lines around the section placed anew: another growth of the cell heights in each zone of distance from the section. Include after family.jl.
# The mesh is read as a smooth function of the row index (splines, as in family.jl); all columns get the same rows, so the merging of the wake's columns stays. Row 0 (wall, wake cut) and the outer boundary do not move. The number of rows is even (the coarse start halves it).
"Values of the cubic spline through n + 1 nodes (index 0 to n) at the places ts, as a matrix."
function spline_at(n::Int,ts)
    A=zeros(n+1,n+1);B=zeros(n+1,n+1);for k in 2:n;A[k,k-1]=1;A[k,k]=4;A[k,k+1]=1;B[k,k-1]=6;B[k,k]=-12;B[k,k+1]=6;end
    A[1,1:3].=(1,-2,1);A[n+1,n-1:n+1].=(1,-2,1);Z=A\B;W=zeros(length(ts),n+1)
    for (q,t) in enumerate(ts);k=clamp(floor(Int,t),0,n-1);f=t-k;g=1-f;W[q,k+1]+=g;W[q,k+2]+=f;@views W[q,:].+=(g^3-g)/6 .*Z[k+1,:].+(f^3-f)/6 .*Z[k+2,:];end
    W
end
"Growth `wall` at the wall and zones[k][2] from the height zones[k][1] on; each change is spread over about a decade of height (w, in units of ln height). Returns the mesh and its rows' places in the old one."
function regrow(P,b;wall,zones,w=.8)
    lo,up=b.NIW+1,b.NIW+b.NIF+1;i=lo-1+argmin(b.X[lo:up,1]);d=zeros(b.NJ+1);for j in 1:b.NJ;d[j+1]=d[j]+hypot(b.X[i,j+1]-b.X[i,j],b.Y[i,j+1]-b.Y[i,j]);end
    S(y,c)=(1+tanh(log(max(y,1e-9)/c)/w))/2;G=vcat(wall,[z[2] for z in zones]);lg(y)=log(wall)+sum(S(y,zones[k][1])*log(G[k+1]/G[k]) for k in eachindex(zones))
    old=log(sort([(d[j+2]-d[j+1])/(d[j+1]-d[j]) for j in 1:b.NJ-1])[b.NJ÷2])                                                       # the old mesh's growth rate (the same in all rows but the outermost)
    fine=20;T=zeros(b.NJ*fine+1);for m in 1:b.NJ*fine;j=(m-.5)/fine;k=floor(Int,j);f=j-k;y=exp((1-f)*log(max(d[k+1],3e-7))+f*log(d[k+2]));T[m+1]=T[m]+old/lg(y)/fine;end
    n=2round(Int,T[end]/2);T.*=n/T[end];ts=zeros(n+1);m=1;for q in 1:n-1;while T[m+1]<q;m+=1;end;ts[q+1]=(m-1+(q-T[m])/(T[m+1]-T[m]))/fine;end;ts[end]=b.NJ
    Wj=spline_at(b.NJ,ts)';X=b.X*Wj;Y=b.Y*Wj;X[:,1].=b.X[:,1];Y[:,1].=b.Y[:,1];X[:,end].=b.X[:,end];Y[:,end].=b.Y[:,end]
    P.CBlocks(string(b.label,"+grow"),b.NI,n,b.NIW,b.NIF,X,Y,b.kind,0,0,zeros(0,0),zeros(0,0),b.level,(P.h64(X),P.h64(Y),"","")),ts
end
