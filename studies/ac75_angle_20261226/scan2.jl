# scan2.jl <base shape> <mode> ...: the scan repeated with the correction read at a new shape (a30 or a50t): lift law and pressure corrections from its own three runs per point, the
# pressure corrections now following the lift (straight lines between the three runs, constant beyond), because the lower nose peak at small lift is milder than the model's.
#   julia scan2.jl a50t cross a30          predict a30's runs from a50t's correction
#   julia -t 6 scan2.jl a50t run [rounds]  the cases below, started from the best shapes found so far (the first round without those of this scan), results/scan2_<base>.txt and results/s2_<base>_*.z
const ARGS2=copy(ARGS);empty!(ARGS);include("renew.jl")
const BASE=ARGS2[1];zof(s)=SETS[findfirst(q->q[1]==s,SETS)][2]
function corr(s,k);S=runs(s,k);length(S)<3 && return nothing;q=recal(s,zof(s),k);x,y=section(zof(s),k);b=basis(x,y);(lam=q.lam,loss=q.loss,cl=[r[2] for r in S],off=[r[3]-lows(x,y,1 .-speed(b,r[1],r[2]).^2) for r in S]);end
const COR=[corr(BASE,k) for k in 1:6]
offat(q,cl)=(i=clamp(searchsortedlast(q.cl,cl),1,length(q.cl)-1);t=clamp((cl-q.cl[i])/(q.cl[i+1]-q.cl[i]),0,1);(1-t).*q.off[i].+t.*q.off[i+1])
function lowsat(z,k,d,cl);x,y=section(z,k);b=basis(x,y);q=COR[k];need=(cl+q.loss)/q.lam;G=hypot(b.g0,b.g9);a=asind(need/2G)-atand(b.g0,b.g9)
    a,reduce(hcat,[(L=q.lam*cli(b,a+e)-q.loss;lows(x,y,1 .-speed(b,a+e,L).^2)+offat(q,L)) for e in (d==0 ? (0.,) : (0.,-d,d))]);end
if ARGS2[2]=="cross";s=ARGS2[3];worst=0.
    for k in 1:6;S=runs(s,k);(isempty(S) || COR[k]===nothing) && continue;x,y=section(zof(s),k);b=basis(x,y);q=COR[k]
        for r in S;L=q.lam*cli(b,r[1])-q.loss;P=lows(x,y,1 .-speed(b,r[1],r[2]).^2)+offat(q,r[2]);dcl=r[2]-L
            @printf("%s from %s  p%d angle %+.3f  lift: solver %.4f model %.4f (%+.4f)  lowest at the solver's lift: solver %.4f model %.4f (%+.4f), without the nose %.4f %.4f (%+.4f)\n",s,BASE,k,r[1],r[2],L,dcl,minimum(r[3]),minimum(P),minimum(r[3])-minimum(P),(v=vcat(r[3][4:NW÷2],r[3][NW÷2+4:end]);minimum(v)),(w=vcat(P[4:NW÷2],P[NW÷2+4:end]);minimum(w)),minimum(v)-minimum(w));end;end
elseif ARGS2[2]=="run"
    any(isnothing,COR) && error("a run is missing")
    cases=[("d 0.00",(;d=0.)),("d 0.30",(;d=.3)),("d 0.35",(;d=.35)),("d 0.40",(;d=.4)),("d 0.45",(;d=.45)),("d 0.50",(;d=.5)),("d 0.50 thickness x 0.95",(;d=.5,thickf=.95)),("d 0.50 thickness x 0.90",(;d=.5,thickf=.9)),("d 0.50 thickness x 0.85",(;d=.5,thickf=.85)),
        ("d 0.50 lifts x 0.95",(;d=.5,cl=fill(.95,6))),("d 0.50 lifts x 0.97",(;d=.5,cl=fill(.97,6))),("d 0.60 thickness x 0.85",(;d=.6,thickf=.85))]
    push!(cases,("d 0.50 thickness x 0.92",(;d=.5,thickf=.92)),("d 0.50 thickness x 0.88",(;d=.5,thickf=.88)),("d 0.50 lifts x 0.93",(;d=.5,cl=fill(.93,6))),("d 0.50 thickness x 0.95 lifts x 0.97",(;d=.5,thickf=.95,cl=fill(.97,6))))
for round in 1:(length(ARGS2)>2 ? parse(Int,ARGS2[3]) : 1);println("round ",round)
    files=sort(filter(f->endswith(f,".z") && (isfile("results/scan2_$BASE.txt") || !startswith(f,"s2_")),readdir("results")));Z=[vec(readdlm("results/$f")) for f in files];out=Vector{String}(undef,length(cases))
    Threads.@threads :dynamic for i in eachindex(cases);n,q=cases[i];s=@elapsed begin
        f0=[try best(;q...,start=z,iters=0).t catch;Inf end for z in Z];r=nothing
        for j in sortperm(f0)[1:min(5,end)];v=try best(;q...,start=Z[j],iters=30) catch;continue end;(r===nothing || v.t<r.t) && (r=v);end;end
        out[i]=line(n,r)*@sprintf("  %.0f s",s);writedlm("results/s2_$(BASE)_"*replace(n,' '=>'_',"."=>"")*".z",r.z);println(out[i]);flush(stdout);end
    open(io->foreach(l->println(io,l),out),"results/scan2_$BASE.txt","w")
end
end
