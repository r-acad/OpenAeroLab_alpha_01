# read_margin.jl : rule R2 of PLAN.md. The lowest pressure of hydrofoil C97 at the REQUIRED LIFT on each mesh (brought there with the slopes of the stored runs at +-0.25 degrees), its mesh uncertainty, and the margin left
empty!(ARGS);push!(ARGS,"none");include("read_family.jl")
const AN=joinpath(@__DIR__,"..","ac75_angle_20261226")
include_string(Main,join(filter(l->occursin(r"^const (SIG0|CL0)\b",l),readlines(joinpath(AN,"model.jl"))),"\n"))
"The lowest pressure of the upper side in a stored surface file, as run_family.jl reads it."
function low(f);L=readlines(f);H=split(L[1],',');c(n)=(j=findfirst(==(n),H);[parse(Float64,split(x,',')[j]) for x in L[2:end]]);cp,ds,x=c("Cp"),c("ds"),c("x");n=length(x)÷2;s=cumsum(ds).-ds./2;s,cp=s[n+1:end],cp[n+1:end]
    i=clamp(argmin(cp),2,length(cp)-1);a,b=s[i-1]-s[i],s[i+1]-s[i];u,v=cp[i-1]-cp[i],cp[i+1]-cp[i];k2=(u/a-v/b)/(a-b);k1=u/a-k2*a;t=k2>0 ? clamp(-k1/2k2,a,b) : 0.;cp[i]+k1*t+k2*t^2;end
for (n,k) in (("H3",3),("H5",5),("H1",1),("H2",2))
    D,_=runs(n);all(haskey(D,l) for l in ("c","m","f")) || (println(n,": not complete");continue);T=NTuple{4,Float64}[];d=joinpath(AN,"results","s6c_p$k")
    for l in eachline(joinpath(AN,"results","s6c_p$k.txt"));m=match(r"^CASE alpha\s+(\S+) .* CL (\S+) CD (\S+)",l);m===nothing && continue;f=first(filter(q->startswith(q,"surface") && abs(parse(Float64,split(q,'_')[2])-parse(Float64,m[1]))<.0051,readdir(d)));push!(T,(parse(Float64,split(f,'_')[2]),parse(Float64,m[2]),parse(Float64,m[3]),low(joinpath(d,f))));end
    sort!(T);sc=(T[3][4]-T[1][4])/(T[3][2]-T[1][2]);sd=(T[3][3]-T[1][3])/(T[3][2]-T[1][2]);at(l)=(D[l]["cpmin_up"]-sc*(D[l]["CL"]-CL0[k]),D[l]["CD"]-sd*(D[l]["CL"]-CL0[k]))
    h=h3(["c","m","f"]);p=gci((at(l)[1] for l in ("c","m","f"))...,h);q=gci((at(l)[2] for l in ("c","m","f"))...,h)
    @printf("%s lift %.2f: lowest pressure c %.5f m %.5f f %.5f, order %.2f, limit value %.5f, U(m) %.5f (%s) | margin on Fine %+.5f, less U %+.5f, at the limit value %+.5f  R2 %s | stored run %.5f at lift %.4f\n",n,CL0[k],(at(l)[1] for l in ("c","m","f"))...,p.p,p.ext,p.U,p.class,at("m")[1]+SIG0[k],at("m")[1]+SIG0[k]-p.U,p.ext+SIG0[k],at("m")[1]+SIG0[k]>p.U ? "MET" : "NOT MET",T[2][4],T[2][2])
    @printf("   drag at that lift: c %.3f m %.3f f %.3f counts, order %.2f, limit value %.3f, U(m) %.3f (%s)%s\n",(1e4*at(l)[2] for l in ("c","m","f"))...,q.p,1e4q.ext,1e4q.U,q.class,haskey(D,"s") ? @sprintf("; Standard: lowest pressure %.5f, drag %.3f",at("s")[1],1e4at("s")[2]) : "")
end
