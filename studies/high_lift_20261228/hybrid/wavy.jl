# wavy.jl : curvature along the outlines as meshed (FAIR=k as in case_gaw1.jl), and how far they leave the tables
include("case_gaw30.jl");g30=geometry();include("case_gaw1.jl");g29=Base.invokelatest(geometry)
show1(n,o,x,z,ts)=(p=poly(o;n=8000);k0=argmin(first.(p));c=maximum(first,p);q=p[k0:end];k(t)=k0+argmin(abs.(first.(q).-t*c))-1;K=[frame(o,o.s[end]*(k(t)-1)/8000)[2] for t in ts];d=[minimum(hypot(a[1]-X,a[2]-Z) for a in p) for (X,Z) in zip(x,z)];
    println(rpad(n,14),join([@sprintf("%6.2f",v) for v in K])," | off the table: largest ",round(maximum(d),digits=5)," mean ",round(sum(d)/length(d),digits=5)))
ts=.1:.05:.95;println(rpad("part of chord",14),join([@sprintf("%6.2f",t) for t in ts]))
show1("flap 29 %",g29[2],side("flap.csv","upper")...,ts);show1("flap 30 %",g30[2],side30("flap.csv","upper")...,ts);show1("main 29",g29[1],side("main_airfoil.csv","upper")...,ts);show1("main 30",g30[1],side30("main_airfoil.csv","upper")...,ts)
