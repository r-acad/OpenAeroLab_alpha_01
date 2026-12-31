# export_curve.jl <results/name.z> <spline/name.dat> <out folder> <d>: the six flapped sections cut from the fitted curve itself (every 3rd point of its dense sample,
# nose and both ends kept), and the fast model's angles for the required lifts on that curve (as export3.jl does for the scan's points)
const E4=copy(ARGS);deleteat!(ARGS,3);include("spline_check.jl")
let (X,Y)=C,n=length(X),o=(i=sort(unique(vcat(1:3:LC,LC,n:-3:LC)));(X[i],Y[i]));mkpath(E4[3]);io=open(joinpath(E4[3],"cases.txt"),"w")
    for k in 1:6;t=turn(o...,Z[NM+k],mid(o...));x,y=ownframe(t...);open(joinpath(E4[3],"p$k.dat"),"w") do f;println(f,"AC75 angle study, curve $(basename(E4[2])) P$k");foreach(i->@printf(f,"%.12f %.12f\n",x[i],y[i]),eachindex(x));end
        a,m=row(k);@printf(io,"%d %.6f %.6f %.6f %.5f %.5f %.5f\n",k,a-D,a,a+D,m[2],m[1],m[3]);end;close(io);println("points ",length(o[1]));print(read(joinpath(E4[3],"cases.txt"),String));end
