# export5.jl <d> <point>=<change of flap> ... : option C's exact curve (spline/c25b.dat) with new flap angles at the Re of 0.5 m chord: sections/c25bf/p<k>.dat, cases.txt (model's angle for the required lift, -+d, margins with nothing taken off)
const B5=copy(ARGS);empty!(ARGS);include("scan5.jl")
let d=parse(Float64,B5[1]),P=[parse.(Float64,split(l)) for l in eachline("spline/c25b.dat") if occursin(r"^\s*-?\d",l)],X=first.(P),Y=last.(P)
    LC=argmin(X);n=length(X);i=sort(unique(vcat(1:3:LC,LC,n:-3:LC)));o=(X[i],Y[i]);sum(o[2][1:argmin(o[1])])/argmin(o[1])>sum(o[2][argmin(o[1]):end])/(length(i)-argmin(o[1])+1) || (o=(reverse(o[1]),reverse(o[2])));mkpath("sections/c25bf")
    old=isfile("sections/c25bf/cases.txt") ? Dict(split(l)[1]=>l for l in eachline("sections/c25bf/cases.txt")) : Dict{SubString{String},String}()
    for s in B5[2:end];q=split(s,'=');k=parse(Int,q[1]);z=copy(Z5);z[NM+k]+=parse(Float64,q[2]);x,y=ownframe(turn(o...,z[NM+k],mid(o...))...)
        open("sections/c25bf/p$k.dat","w") do f;println(f,"AC75 angle study, option C curve, flap $(round(z[NM+k],digits=3)), P$k");foreach(i->@printf(f,"%.12f %.12f\n",x[i],y[i]),eachindex(x));end
        a,L=lowsat(z,k,d,CL0[k]);m=[minimum(L[:,i])+SIG0[k]+RESERVE-.001 for i in 1:3];old[string(k)]=@sprintf("%d %.6f %.6f %.6f %.5f %.5f %.5f %.4f",k,a-d,a,a+d,m[2],m[1],m[3],z[NM+k]);end
    open(io->foreach(k->haskey(old,string(k)) && println(io,old[string(k)]),1:6),"sections/c25bf/cases.txt","w");print(read("sections/c25bf/cases.txt",String));end
