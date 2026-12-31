# curve6.jl <results/name.z> <spline/name.dat> <set> [a1,...,a6]: a shape of scan6.jl against its exact curve (spline_define.jl's dense sample): the fast model's margins of both at the Reynolds numbers of the 0.5 m chord (scan5.jl's model;
# spline_check.jl did it at the old ones), and the six flapped sections cut from the curve itself (export_curve.jl's way): sections/<set>/p<k>.dat, cases.txt with the angles given (those at which the solver gave the lift) +-0.25 degrees, or the model's
const C6=copy(ARGS);empty!(ARGS);include("scan5.jl")
const Z=vec(readdlm(C6[1]));const D=.25;const P=(q=[parse.(Float64,split(l)) for l in eachline(C6[2]) if occursin(r"^\s*-?\d",l)];(first.(q),last.(q)))
function onto(x,y,X,Y);d=Inf;p=(0.,0.);for i in 1:length(X)-1;ux,uy=X[i+1]-X[i],Y[i+1]-Y[i];t=clamp(((x-X[i])*ux+(y-Y[i])*uy)/(ux^2+uy^2),0,1);a,b=X[i]+t*ux,Y[i]+t*uy;e=hypot(a-x,b-y);e<d && (d=e;p=(a,b));end;p[1],p[2],d;end
row(k)=(r=lowsat(Z,k,D,CL0[k]);(r[1],[minimum(r[2][:,i])+SIG0[k]+RESERVE-.001 for i in 1:3]))
const OLD=[row(k) for k in 1:6];const O=outline(Z);const LE=argmin(O[1]);const LP=argmin(P[1])
const UPF=sum(P[2][1:LP])/LP>sum(P[2][LP:end])/(length(P[2])-LP+1);const UPO=sum(O[2][1:LE])/LE>sum(O[2][LE:end])/(length(O[2])-LE+1)
const C=(UPF==UPO) ? P : (reverse(P[1]),reverse(P[2]));const LC=argmin(C[1])
const Q=[abs(i-LE)<=12 ? onto(O[1][i],O[2][i],C...) : i<LE ? onto(O[1][i],O[2][i],C[1][1:LC],C[2][1:LC]) : onto(O[1][i],O[2][i],C[1][LC:end],C[2][LC:end]) for i in eachindex(O[1])]
@printf("largest distance of a panel node from the curve %.2e\n",maximum(last.(Q)));const NEW=(getindex.(Q,1),getindex.(Q,2));outline(z)=NEW
const NOW=[Base.invokelatest(row,k) for k in 1:6]
for k in 1:6;a,m=NOW[k];b,n=OLD[k];@printf("point %d: angle %.4f -> %.4f, margins at -d, 0, +d: points %+.4f %+.4f %+.4f  curve %+.4f %+.4f %+.4f  change of the smallest %+.4f\n",k,b,a,n[2],n[1],n[3],m[2],m[1],m[3],minimum(m)-minimum(n));end
let (X,Y)=C,n=length(X),o=(i=sort(unique(vcat(1:3:LC,LC,n:-3:LC)));(X[i],Y[i])),dir=joinpath("sections",C6[3]);isdir(dir) && error("$dir exists");mkpath(dir);io=open(joinpath(dir,"cases.txt"),"w");A=length(C6)>3 ? parse.(Float64,split(C6[4],',')) : [first(r) for r in NOW]
    for k in 1:6;x,y=ownframe(turn(o...,Z[NM+k],mid(o...))...);open(joinpath(dir,"p$k.dat"),"w") do f;println(f,"AC75 angle study, curve $(basename(C6[2])) P$k");foreach(i->@printf(f,"%.12f %.12f\n",x[i],y[i]),eachindex(x));end
        m=NOW[k][2];a=A[k];@printf(io,"%d %.6f %.6f %.6f %.5f %.5f %.5f %.4f\n",k,a-D,a,a+D,m[2],m[1],m[3],Z[NM+k]);end;close(io);println("points ",length(o[1]));print(read(joinpath(dir,"cases.txt"),String));end
