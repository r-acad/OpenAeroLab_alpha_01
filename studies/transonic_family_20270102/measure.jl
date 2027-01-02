# measure.jl <mesh_nodes.jls> ... : spacing and growth of a stored mesh of the transonic solver and of its halves (nodes left out): first cell, growth of the cells away from the wall, cells along the surface
using Serialization,Printf
q(v,p)=(s=sort(v);s[clamp(ceil(Int,p*length(s)),1,end)])
function row(X,Y,NIW,NIF,name)
    lo,up=NIW+1,NIW+NIF+1;nj=size(X,2)-1;h(i,j)=hypot(X[i,j+1]-X[i,j],Y[i,j+1]-Y[i,j]);near=Float64[];far=Float64[];n1=Int[]
    for i in lo:max(1,NIF÷64):up;c=0;for j in 2:nj;r=h(i,j)/h(i,j-1);d=hypot(X[i,j]-X[i,1],Y[i,j]-Y[i,1]);d<.05 ? (push!(near,r);c+=1) : push!(far,r);end;push!(n1,c);end
    ds=[hypot(X[i+1,1]-X[i,1],Y[i+1,1]-Y[i,1]) for i in lo:up-1];x=X[lo:up,1];le=argmin(x);xm=(x[1:end-1].+x[2:end])./2;shock=maximum(ds[le:end][(xm[le:end].>.5).&(xm[le:end].<.65)]);rat=maximum(max.(ds[2:end]./ds[1:end-1],ds[1:end-1]./ds[2:end]))
    first_=[h(i,1) for i in lo:up]
    @printf("%-12s %5d x %4d = %7d  first cell %.3g (%.3g to %.3g)  growth within 0.05 c: median %.4f, 95 %% %.4f, largest %.4f; beyond: median %.4f, largest %.4f; rows within 0.05 c: %d  along the wall: nose %.2e, tail %.2e, 0.50 to 0.65 %.4f, neighbours at most %.3f\n",name,size(X,1)-1,nj,(size(X,1)-1)*nj,q(first_,.5),extrema(first_)...,q(near,.5),q(near,.95),maximum(near),q(far,.5),maximum(far),q(n1,.5),ds[le],ds[1],shock,rat)
end
for f in ARGS
    nd=deserialize(f);println(f,"  ",keys(nd));X,Y=Float64.(nd.X),Float64.(nd.Y)
    for k in (1,2,4);row(X[1:k:end,1:k:end],Y[1:k:end,1:k:end],nd.NIW÷k,nd.NIF÷k,"every $(k).");end
end
