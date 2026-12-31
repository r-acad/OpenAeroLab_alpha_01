# scan6.jl [rounds] : what an allowance in the margins costs (STUDY_LOG.md, 30 December). scan5.jl's model and search; ENV RESERVE = the least margin asked of the model.
#   RESERVE=0.010 julia --startup-file=no --project=../../../01_PUBLIC_PROJECT_REPOSITORY/src --threads=8 scan6.jl 2
const R6=isempty(ARGS) ? 2 : parse(Int,ARGS[1]);empty!(ARGS);include("scan5.jl")
const ZF=let z=copy(Z5);C=readdlm("sections/c25bf/cases.txt";comments=true);for (k,f) in zip(1:6,(.234,-4.452,-6.009,-2.271,-6.169,-7.083));z[NM+k]=f;end;z;end
show6(name,z,d=.25,f=1.)=println(rpad(name,30),join([(L=lowsat(z,k,d,f*CL0[k])[2];@sprintf("p%d %+.4f",k,minimum(L)+SIG0[k]+RESERVE-.001)) for k in 1:6],"  "))
println("reserve asked: ",RESERVE);show6("c25bf by the model",ZF)
tag(n)="results/s6_"*replace(n,' '=>'_',"."=>"")*".z"
const CASES=vcat(Any[("as it is",(;d=.25))],[(@sprintf("thickness x %.2f",f),(;d=.25,thickf=f)) for f in (.99,.98,.97,.96,.95)],[(@sprintf("lifts x %.2f",f),(;d=.25,cl=fill(f,6))) for f in (.99,.98,.97,.96)],[(@sprintf("d %.2f",d),(;d)) for d in (.2,.15)])
for round_ in 1:R6;files=sort(filter(f->endswith(f,".z") && startswith(f,r"s[3456]_"),readdir("results")));Z=vcat([ZF],[vec(readdlm("results/$f")) for f in files]);out=Vector{String}(undef,length(CASES))
    Threads.@threads :dynamic for i in eachindex(CASES);n,q=CASES[i];s=@elapsed begin;f0=[try best(;q...,start=z,iters=0).t catch;Inf end for z in Z];o=sortperm(f0);S=[Z[j] for j in o[1:min(4,end)]];append!(S,[ZF]);append!(S,[(1-w).*Z[o[1]].+w.*Z[o[j]] for w in (.3,.6) for j in (2,5,9) if j<=length(o)]);r=nothing
        for z in S;v=try best(;q...,start=z,iters=30) catch;continue end;(r===nothing || v.t<r.t) && (r=v);end;end
        out[i]=line(n,r)*@sprintf("  %.0f s",s);writedlm(tag(n),r.z);println("round $round_ ",out[i]);flush(stdout);end
    open(io->foreach(l->println(io,l),out),"results/scan6.txt","w");end
for (n,q) in CASES;z=vec(readdlm(tag(n)));show6(n,z,q.d,haskey(q,:cl) ? q.cl[1] : 1.);end
