# spline_points.jl <results/name.z> <out.dat>: a scan shape without its flap angles as points for spline_define.jl (lower trailing edge -> nose -> upper trailing edge)
using DelimitedFiles,Printf;const B9=copy(ARGS);empty!(ARGS);include("model.jl")
z=vec(readdlm(B9[1]));l=argmin(XF);M=modes(XF,l);x,y=XF,YF.+SC.*sum(z[j].*M[j] for j in 1:NM);n=length(x);up(i)=y[i];first_upper=sum(y[1:l])/l>sum(y[l:n])/(n-l+1)
first_upper && ((x,y)=(reverse(x),reverse(y)));open(B9[2],"w") do f;println(f,"AC75 angle study $(basename(B9[1])) without flap");foreach(i->@printf(f,"%.12f %.12f\n",x[i],y[i]),eachindex(x));end
println("points $n, ends ($(x[1]), $(y[1])) and ($(x[end]), $(y[end])), nose x $(minimum(x)), flap angles ",round.(z[NM+1:NM+6],digits=3))
