# export.jl <results/name.z> <out folder> <d>: the six flapped sections of a scan's shape, all points of the file, each on its own unit chord, and the angles (required lift - d, 0, + d) the model gives
const A=copy(ARGS);empty!(ARGS);include("scan.jl")
let z=vec(readdlm(A[1])),d=parse(Float64,A[3]);mkpath(A[2]);l=argmin(XF);M=modes(XF,l);o=(XF,YF.+SC.*sum(z[j].*M[j] for j in 1:NM));io=open(joinpath(A[2],"cases.txt"),"w")
    @printf("smallest nose radius on the panel nodes %.5f, thickness %s\n",radius(outline(z)...),join([@sprintf("%.4f",v) for v in thick(o...)]," "))
    for k in 1:6;t=turn(o...,z[NM+k],mid(o...));x,y=ownframe(t...);open(joinpath(A[2],"p$k.dat"),"w") do f;println(f,"AC75 angle study $(basename(A[1])) P$k");foreach(i->@printf(f,"%.12f %.12f\n",x[i],y[i]),eachindex(x));end
        a,L=lowsat(z,k,d,CL0[k]);m=[minimum(L[:,i])+SIG0[k] for i in 1:size(L,2)];@printf(io,"%d %.6f %.6f %.6f %.5f %.5f %.5f\n",k,a-d,a,a+d,m[2],m[1],m[3]);end;close(io);print(read(joinpath(A[2],"cases.txt"),String));end
