# spline_check.jl <results/name.z> <spline/name.dat> <d>: the fast model's margins of a scan shape on its own points and on the fitted curve (spline_define.jl's dense sample),
# each panel node moved to the nearest place of the curve
const B=copy(ARGS);append!(empty!(ARGS),["a50t","none"]);include("scan3.jl")
const Z=vec(readdlm(B[1])); const D=parse(Float64,B[3]); const P=(q=[parse.(Float64,split(l)) for l in eachline(B[2]) if occursin(r"^\s*-?\d",l)];(first.(q),last.(q)))
function onto(x,y,X,Y);d=Inf;p=(0.,0.);for i in 1:length(X)-1;ux,uy=X[i+1]-X[i],Y[i+1]-Y[i];t=clamp(((x-X[i])*ux+(y-Y[i])*uy)/(ux^2+uy^2),0,1);a,b=X[i]+t*ux,Y[i]+t*uy;e=hypot(a-x,b-y);e<d && (d=e;p=(a,b));end;p[1],p[2],d;end
row(k)=(r=lowsat(Z,k,D,CL0[k]);(r[1],[minimum(r[2][:,i])+SIG0[k] for i in 1:size(r[2],2)]))
const OLD=[row(k) for k in 1:6]; const O=outline(Z); const LE=argmin(O[1]); const LP=argmin(P[1])
# each side is searched on its own half of the curve, so that a node near the trailing edge cannot land on the other side
const UPF=sum(P[2][1:LP])/LP>sum(P[2][LP:end])/(length(P[2])-LP+1); const UPO=sum(O[2][1:LE])/LE>sum(O[2][LE:end])/(length(O[2])-LE+1)
const C=(UPF==UPO) ? P : (reverse(P[1]),reverse(P[2])); const LC=argmin(C[1])
const Q=[abs(i-LE)<=12 ? onto(O[1][i],O[2][i],C...) : i<LE ? onto(O[1][i],O[2][i],C[1][1:LC],C[2][1:LC]) : onto(O[1][i],O[2][i],C[1][LC:end],C[2][LC:end]) for i in eachindex(O[1])]
@printf("largest distance of a panel node from the curve %.2e\n",maximum(last.(Q)))
const NEW=(getindex.(Q,1),getindex.(Q,2)); outline(z)=NEW
for k in 1:6;a,m=row(k);b,n=OLD[k];@printf("point %d: angle %.4f -> %.4f, margins at -d, 0, +d: points %+.4f %+.4f %+.4f  curve %+.4f %+.4f %+.4f\n",k,b,a,n[2],n[1],n[3],m[2],m[1],m[3]);end
