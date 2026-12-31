# scan3.jl <correction shape> run [group] | cross <shape> | export <z file> <folder> <d>: scan2.jl's search with the lost lift from one law in the tail's shape and the lift (law.jl, fitted to every run so far)
# instead of the correction shape's own; the pressure corrections still come from that shape's three runs per point, by lift. The reserve against the limit is RESERVE instead of 0.001.
const ARGS3=copy(ARGS);append!(empty!(ARGS),[ARGS3[1],"none"]);include("scan2.jl");const RESERVE=parse(Float64,get(ENV,"RESERVE","0.005"))
ang(S,a,c)=rad2deg(atan(lin(S...,a)-lin(S...,c),c-a))
feat(x,y,cl)=(q=sides(x,y);u=q[1];l=q[2];[1,ang(u,.97,.995),ang(u,.9,.97),100(lin(u...,.9)-lin(l...,.9)),cl])
const LAW,MISS=let F=Vector{Float64}[],v=Float64[];for (s,z) in SETS,k in 1:6;(length(runs(s,k))==3 || s=="g62") || continue;q=recal(s,z,k);push!(F,feat(section(z,k)...,CL0[k]));push!(v,CL0[k]*(1/q.lam-1)+q.loss/q.lam);end;A=reduce(vcat,permutedims.(F));c=A\v;(c,maximum(abs.(A*c.-v)));end
function lowsat(z,k,d,cl);x,y=section(z,k);b=basis(x,y);q=COR[k];lost=dot(LAW,feat(x,y,cl));need=cl+lost;G=hypot(b.g0,b.g9);a=asind(need/2G)-atand(b.g0,b.g9)
    a,reduce(hcat,[(L=cl+q.lam*(cli(b,a+e)-need);lows(x,y,1 .-speed(b,a+e,L).^2)+offat(q,L).-(RESERVE-.001)) for e in (d==0 ? (0.,) : (0.,-d,d))]);end
println("law: ",round.(LAW,digits=5),", worst miss ",round(MISS,digits=4),"; reserve ",RESERVE)
if ARGS3[2]=="cross";z=zof(ARGS3[3]);for k in 1:6;R=runs(ARGS3[3],k);length(R)==3 || continue;a,_=lowsat(z,k,0.,CL0[k]);c=[r[2] for r in R];A=[r[1] for r in R];sl=(c[3]-c[1])/(A[3]-A[1]);@printf("%s p%d angle of the required lift: law %.3f, runs %.3f\n",ARGS3[3],k,a,A[2]+(CL0[k]-c[2])/sl);end
elseif ARGS3[2]=="run"
    cases=Any[("d 0.00",(;d=0.)),("d 0.20",(;d=.2)),("d 0.25",(;d=.25)),("d 0.30",(;d=.3)),("d 0.35",(;d=.35)),("d 0.40",(;d=.4)),("d 0.50",(;d=.5)),("d 0.50 thickness x 0.90",(;d=.5,thickf=.9)),("d 0.50 thickness x 0.85",(;d=.5,thickf=.85)),("d 0.50 thickness x 0.80",(;d=.5,thickf=.8)),("d 0.50 thickness x 0.75",(;d=.5,thickf=.75)),
        ("d 0.50 lifts x 0.95",(;d=.5,cl=fill(.95,6))),("d 0.50 lifts x 0.92",(;d=.5,cl=fill(.92,6))),("d 0.50 lifts x 0.90",(;d=.5,cl=fill(.9,6))),("d 0.40 thickness x 0.90",(;d=.4,thickf=.9)),("d 0.50 radius free",(;d=.5,rmin=.003)),("d 0.50 radius x 1.2",(;d=.5,rmin=.00538))]
    for round_ in 1:parse(Int,get(ARGS3,3,"2"));files=sort(filter(f->endswith(f,".z") && startswith(f,r"s[23]_"),readdir("results")));Z=[vec(readdlm("results/$f")) for f in files];out=Vector{String}(undef,length(cases))
    Threads.@threads :dynamic for i in eachindex(cases);n,q=cases[i];s=@elapsed begin;f0=[try best(;q...,start=z,iters=0).t catch;Inf end for z in Z];o=sortperm(f0);S=[Z[j] for j in o[1:min(4,end)]];append!(S,[(1-w).*Z[o[1]].+w.*Z[o[j]] for w in (.3,.6) for j in (2,5,9) if j<=length(o)]);r=nothing
        for z in S;v=try best(;q...,start=z,iters=30) catch;continue end;(r===nothing || v.t<r.t) && (r=v);end;end
        out[i]=line(n,r)*@sprintf("  %.0f s",s);writedlm("results/s3_$(BASE)_"*replace(n,' '=>'_',"."=>"")*".z",r.z);println("round $round_ ",out[i]);flush(stdout);end
    open(io->foreach(l->println(io,l),out),"results/scan3_$BASE.txt","w");end
end
