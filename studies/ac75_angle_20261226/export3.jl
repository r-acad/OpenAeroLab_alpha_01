# export3.jl <results/name.z> <out folder> <d> [factor on the required lifts]: as export2.jl, with scan3.jl (lost lift from the law; margins below include its reserve)
const B=copy(ARGS);append!(empty!(ARGS),["a50t","none"]);include("scan3.jl")
let z=vec(readdlm(B[1])),d=parse(Float64,B[3]),fl=length(B)>3 ? parse(Float64,B[4]) : 1.;mkpath(B[2]);l=argmin(XF);M=modes(XF,l);o=(XF,YF.+SC.*sum(z[j].*M[j] for j in 1:NM));io=open(joinpath(B[2],"cases.txt"),"w")
    @printf("smallest nose radius on the panel nodes %.5f, thickness %s\n",radius(outline(z)...),join([@sprintf("%.4f",v) for v in thick(o...)]," "))
    for k in 1:6;t=turn(o...,z[NM+k],mid(o...));x,y=ownframe(t...);open(joinpath(B[2],"p$k.dat"),"w") do f;println(f,"AC75 angle study $(basename(B[1])) P$k");foreach(i->@printf(f,"%.12f %.12f\n",x[i],y[i]),eachindex(x));end
        a,L=lowsat(z,k,d,fl*CL0[k]);m=[minimum(L[:,i])+SIG0[k] for i in 1:size(L,2)];@printf(io,"%d %.6f %.6f %.6f %.5f %.5f %.5f\n",k,a-d,a,a+d,m[2],m[1],m[3]);end;close(io);print(read(joinpath(B[2],"cases.txt"),String));end
