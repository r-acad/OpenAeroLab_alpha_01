# onset.jl : how far behind the fixed station the friction rises (half way from its lowest value behind the station's surroundings to its next highest), stored flows of the mesh study. Interpolated between faces.
using Printf; const M=joinpath(@__DIR__,"..","mesh_family_20270101","results")
function side(f,up);L=readlines(f);H=split(L[1],',');c(n)=findfirst(==(n),H);R=[parse.(Float64,split(l,',')) for l in L[2:end]];x=[r[c("x")] for r in R];cf=abs.([r[c("Cf")] for r in R]);il=argmin(x);up ? (x[il:end],cf[il:end]) : (reverse(x[1:il]),reverse(cf[1:il]));end
function rise(x,cf,t);i=findall(q->max(.6t,t-.06)<q<min(t+.25,2.2t+.05,.97),x);X=x[i];C=cf[i];a=argmin(C);w=findall(q->q<=X[a]+max(.12,0),X);b=a-1+argmax(C[a:last(w)]);h=(C[a]+C[b])/2;j=a-1+findfirst(>=(h),C[a:b]);(X[j-1]+(X[j]-X[j-1])*(h-C[j-1])/(C[j]-C[j-1]),X[a],X[b],X[j]-X[j-1]);end
println("run        mesh side   station  half-way  behind   lowest   highest  cell there (chords)")
for (n,ls) in (("N4g",("s","c","m","f")),("N4gx",("x",)),("N4g_corr",("s","c","m")),("H3",("s","c","m","f")),("H3x",("x",)),("H3_corr_dir",("n","t","k"))), l in ls
    f=joinpath(M,n,l*".surface.csv");isfile(f)||continue;log=joinpath(M,n*".log");T=match(Regex("level $l .*tr ([0-9.]+)/([0-9.]+)"),read(log,String));T===nothing&&continue
    for (k,up) in ((1,true),(2,false));t=parse(Float64,T[k]);x,cf=side(f,up);r=rise(x,cf,t);@printf("%-10s %-4s %-6s %.4f   %.4f   %+.4f   %.4f   %.4f   %.4f\n",n,l,up ? "upper" : "lower",t,r[1],r[1]-t,r[2],r[3],r[4]);end
end
