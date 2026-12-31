# scan4.jl cross | run [rounds] : scan3.jl's search with the lost lift ANCHORED (law3.jl): lost = law(shape) + (runs - law)(anchor), point by point, and the pressure corrections of the same anchor.
# For shapes of the present thickness the anchor is c25 where it has three runs, a30 otherwise (ANCHOR=thin: c50, for the thinner shapes). Foretold unseen shapes of the same thickness within 0.0018 of lift; the bare law 0.0063.
const A4=copy(ARGS);append!(empty!(ARGS),["a50t","none"]);include("scan3.jl")
const THIN=get(ENV,"ANCHOR","")=="thin"
const ALL4=vcat([(s,z,1.) for (s,z) in SETS],[("l50",vec(readdlm("results/s3_a50t_d_050_lifts_x_090.z")),.9)])
function lostof(s,z,k,cl);S=runs(s,k);x,y=section(z,k);b=basis(x,y);a=[q[1] for q in S];c=[q[2] for q in S];q=hcat([cli(b,v) for v in a],-ones(length(a)))\c;cl*(1/q[1]-1)+q[2]/q[1];end
const LAW4=let F=Vector{Float64}[],v=Float64[];for (s,z,f) in ALL4,k in 1:6;(length(runs(s,k))==3 || s=="g62") || continue;push!(F,feat(section(z,k)...,f*CL0[k]));push!(v,lostof(s,z,k,f*CL0[k]));end;A=reduce(vcat,permutedims.(F));A\v;end
anchor(k)=(c=[s for s in (THIN ? ["c50"] : ["c25","a30"]) if length(runs(s,k))==3];c[1])
const AN=[anchor(k) for k in 1:6];const COR4=[corr(AN[k],k) for k in 1:6]
const RES4=[(z=zof(AN[k]);lostof(AN[k],z,k,CL0[k])-dot(LAW4,feat(section(z,k)...,CL0[k]))) for k in 1:6]
println("anchors ",join(AN," "),"; runs minus law there ",join([@sprintf("%+.4f",v) for v in RES4]," "))
function lowsat(z,k,d,cl);x,y=section(z,k);b=basis(x,y);q=COR4[k];lost=dot(LAW4,feat(x,y,cl))+RES4[k];need=cl+lost;G=hypot(b.g0,b.g9);a=asind(need/2G)-atand(b.g0,b.g9)
    a,reduce(hcat,[(L=cl+q.lam*(cli(b,a+e)-need);lows(x,y,1 .-speed(b,a+e,L).^2)+offat(q,L).-(RESERVE-.001)) for e in (d==0 ? (0.,) : (0.,-d,d))]);end
if !isempty(A4) && A4[1]=="cross"
    for (s,z,f) in ALL4,k in 1:6;S=runs(s,k);length(S)==3 || continue;a,_=lowsat(z,k,0.,f*CL0[k]);c=[r[2] for r in S];g=[r[1] for r in S];sl=(c[3]-c[1])/(g[3]-g[1]);@printf("%-5s p%d angle of the required lift: model %+.3f, runs %+.3f, difference %+.3f\n",s,k,a,g[2]+(f*CL0[k]-c[2])/sl,a-g[2]-(f*CL0[k]-c[2])/sl);end
elseif !isempty(A4) && A4[1]=="run"
    cases=THIN ? Any[("d 0.50 thickness x 0.90",(;d=.5,thickf=.9)),("d 0.50 thickness x 0.875",(;d=.5,thickf=.875)),("d 0.50 thickness x 0.85",(;d=.5,thickf=.85)),("d 0.40 thickness x 0.90",(;d=.4,thickf=.9)),("d 0.30 thickness x 0.95",(;d=.3,thickf=.95))] :
        Any[("d 0.00",(;d=0.)),("d 0.10",(;d=.1)),("d 0.15",(;d=.15)),("d 0.20",(;d=.2)),("d 0.25",(;d=.25)),("d 0.50 lifts x 0.90",(;d=.5,cl=fill(.9,6))),("d 0.50 lifts x 0.88",(;d=.5,cl=fill(.88,6))),("d 0.50 lifts x 0.85",(;d=.5,cl=fill(.85,6))),("d 0.25 lifts x 0.95",(;d=.25,cl=fill(.95,6)))]
    for round_ in 1:parse(Int,get(A4,2,"2"));files=sort(filter(f->endswith(f,".z") && startswith(f,r"s[34]_"),readdir("results")));Z=[vec(readdlm("results/$f")) for f in files];out=Vector{String}(undef,length(cases))
    Threads.@threads :dynamic for i in eachindex(cases);n,q=cases[i];s=@elapsed begin;f0=[try best(;q...,start=z,iters=0).t catch;Inf end for z in Z];o=sortperm(f0);S=[Z[j] for j in o[1:min(4,end)]];append!(S,[(1-w).*Z[o[1]].+w.*Z[o[j]] for w in (.3,.6) for j in (2,5,9) if j<=length(o)]);r=nothing
        for z in S;v=try best(;q...,start=z,iters=30) catch;continue end;(r===nothing || v.t<r.t) && (r=v);end;end
        out[i]=line(n,r)*@sprintf("  %.0f s",s);writedlm("results/s4_$(THIN ? "thin" : "full")_"*replace(n,' '=>'_',"."=>"")*".z",r.z);println("round $round_ ",out[i]);flush(stdout);end
    open(io->foreach(l->println(io,l),vcat("anchors "*join(AN," "),out)),"results/scan4_$(THIN ? "thin" : "full").txt","w");end
end
