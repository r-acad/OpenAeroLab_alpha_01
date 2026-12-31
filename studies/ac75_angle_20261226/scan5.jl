# scan5.jl flaps [d] | run [rounds] : option C at the Reynolds numbers of the user's chord (0.5 m; STUDY_LOG.md, 27 December, 11:39). scan4.jl's model hung up at the runs of c25bt, the exact curve of c25b at the new Re:
# lost lift = law(shape) + (runs - law)(c25bt), pressure corrections from the same runs, by lift. The law's slopes are still those of the old Re (small changes of shape only).
#   flaps: the shape kept, only each point's flap angle changed: margins (nothing taken off) at -d, 0, +d.    run: shape and flaps, thickness and lifts unchanged, reserve as in ENV RESERVE.
const A5=copy(ARGS);empty!(ARGS);include("scan4.jl");const Z5=vec(readdlm("results/s4_full_d_025.z"));push!(SETS,("c25bt",Z5))
const HAVE=[k for k in 1:6 if length(runs("c25bt",k))==3];const COR5=Any[k in HAVE ? corr("c25bt",k) : nothing for k in 1:6]
const RES5=[k in HAVE ? lostof("c25bt",Z5,k,CL0[k])-dot(LAW4,feat(section(Z5,k)...,CL0[k])) : NaN for k in 1:6]
println("points with runs ",HAVE,"; runs minus law: old Re (c25/a30) ",join([@sprintf("%+.4f",v) for v in RES4]," "),"; new Re ",join([@sprintf("%+.4f",v) for v in RES5]," "))
function lowsat(z,k,d,cl);x,y=section(z,k);b=basis(x,y);q=COR5[k];lost=dot(LAW4,feat(x,y,cl))+RES5[k];need=cl+lost;G=hypot(b.g0,b.g9);a=asind(need/2G)-atand(b.g0,b.g9)
    a,reduce(hcat,[(L=cl+q.lam*(cli(b,a+e)-need);lows(x,y,1 .-speed(b,a+e,L).^2)+offat(q,L).-(RESERVE-.001)) for e in (d==0 ? (0.,) : (0.,-d,d))]);end
place(i)=(j=(i-1)%(NW÷2)+1;@sprintf("%s %.2f",i<=NW÷2 ? "upper" : "lower",EDGE[j]))
if !isempty(A5) && A5[1]=="flaps";d=length(A5)>1 ? parse(Float64,A5[2]) : .25
    for k in HAVE;println("point $k, flap now ",round(Z5[NM+k],digits=3));best_=(-Inf,0.)
        for e in parse(Float64,get(ENV,"FROM","-3")):parse(Float64,get(ENV,"STEP","0.25")):parse(Float64,get(ENV,"TO","3"));z=copy(Z5);z[NM+k]+=e;a,L=lowsat(z,k,d,CL0[k]);m=[minimum(L[:,i])+SIG0[k]+RESERVE-.001 for i in 1:3];w=[place(argmin(L[:,i])) for i in 1:3];minimum(m)>best_[1] && (best_=(minimum(m),e))
            @printf("  flap %+.2f (%+.2f)  angle %+.3f  margins -d %+.4f (%s)  0 %+.4f (%s)  +d %+.4f (%s)\n",z[NM+k],e,a,m[2],w[2],m[1],w[1],m[3],w[3]);end;@printf("  best: change %+.2f, smallest margin %+.4f\n",best_[2],best_[1]);end
elseif !isempty(A5) && A5[1]=="run";length(HAVE)==6 || error("runs of c25bt missing: have $HAVE")
    cases=Any[("d 0.25",(;d=.25)),("d 0.20",(;d=.2)),("d 0.15",(;d=.15)),("d 0.10",(;d=.1)),("d 0.30",(;d=.3)),("d 0.00",(;d=0.))]
    for round_ in 1:parse(Int,get(A5,2,"2"));files=sort(filter(f->endswith(f,".z") && startswith(f,r"s[345]_"),readdir("results")));Z=[vec(readdlm("results/$f")) for f in files];out=Vector{String}(undef,length(cases))
    Threads.@threads :dynamic for i in eachindex(cases);n,q=cases[i];s=@elapsed begin;f0=[try best(;q...,start=z,iters=0).t catch;Inf end for z in Z];o=sortperm(f0);S=[Z[j] for j in o[1:min(4,end)]];append!(S,[(1-w).*Z[o[1]].+w.*Z[o[j]] for w in (.3,.6) for j in (2,5,9) if j<=length(o)]);r=nothing
        for z in S;v=try best(;q...,start=z,iters=30) catch;continue end;(r===nothing || v.t<r.t) && (r=v);end;end
        out[i]=line(n,r)*@sprintf("  %.0f s",s);writedlm("results/s5_"*replace(n,' '=>'_',"."=>"")*".z",r.z);println("round $round_ ",out[i]);flush(stdout);end
    open(io->foreach(l->println(io,l),out),"results/scan5.txt","w");end
end
