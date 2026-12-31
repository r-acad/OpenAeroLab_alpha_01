# export6.jl <results/s6_name.z> <set> [factor on the required lifts]: a shape of scan6.jl as a section set for verify_f.sh: sections/<set>/p<k>.dat and cases.txt (model's angle for the required lift, -+0.25 degrees, margins with nothing taken off, flap)
const B6=copy(ARGS);empty!(ARGS);include("scan5.jl")
let z=vec(readdlm(B6[1])),d=.25,f=length(B6)>2 ? parse(Float64,B6[3]) : 1.,out=joinpath("sections",B6[2]);isdir(out) && error("$out exists");mkpath(out);l=argmin(XF);M=modes(XF,l);o=(XF,YF.+SC.*sum(z[j].*M[j] for j in 1:NM));io=open(joinpath(out,"cases.txt"),"w")
    @printf("%s: smallest nose radius on the panel nodes %.5f, thickness %s\n",B6[2],radius(outline(z)...),join([@sprintf("%.4f",v) for v in thick(o...)]," "))
    for k in 1:6;x,y=ownframe(turn(o...,z[NM+k],mid(o...))...);open(joinpath(out,"p$k.dat"),"w") do g;println(g,"AC75 angle study $(basename(B6[1])) P$k");foreach(i->@printf(g,"%.12f %.12f\n",x[i],y[i]),eachindex(x));end
        a,L=lowsat(z,k,d,f*CL0[k]);m=[minimum(L[:,i])+SIG0[k]+RESERVE-.001 for i in 1:3];@printf(io,"%d %.6f %.6f %.6f %.5f %.5f %.5f %.4f\n",k,a-d,a,a+d,m[2],m[1],m[3],z[NM+k]);end;close(io);print(read(joinpath(out,"cases.txt"),String));end
