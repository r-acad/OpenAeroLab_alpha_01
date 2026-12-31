# design_sections.jl <A1 folder> <tag> <out folder>: the six flapped sections of any exported design (a1_export.jl) on a unit chord, as sections.jl does for iteration 42, and frame.csv (chord, turn)
using Printf
A1,TAG,OUT=ARGS; mkpath(OUT); io2=open(joinpath(OUT,"frame.csv"),"w"); println(io2,"point,chord,turn_deg,thickness")
for k in 1:6
    P=[parse.(Float64,split(l)) for l in readlines(joinpath(A1,"$(TAG)_p$(k)_section_points.dat"))[2:end]]; x,y=first.(P),last.(P); i=argmin(x); te=((x[1]+x[end])/2,(y[1]+y[end])/2)
    c=hypot(te[1]-x[i],te[2]-y[i]); rot=-atand(te[2]-y[i],te[1]-x[i]); X=@. ((x-x[i])*cosd(rot)-(y-y[i])*sind(rot))/c; Y=@. ((x-x[i])*sind(rot)+(y-y[i])*cosd(rot))/c
    open(joinpath(OUT,"p$k.dat"),"w") do io; println(io,"AC75 $TAG P$k"); foreach(j->@printf(io,"%.12f %.12f\n",X[j],Y[j]),eachindex(X)); end
    @printf(io2,"%d,%.9f,%.6f,%.5f\n",k,c,rot,maximum(Y)-minimum(Y))
end
close(io2); print(read(joinpath(OUT,"frame.csv"),String))
