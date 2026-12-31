# again.jl <group>: scan.jl's cases started again from the best shapes found so far (every results/*.z is tried as a start, the three best are run), until nothing improves
const ARGS0=copy(ARGS);include("scan.jl")
const G=ARGS0[1]
cases=G=="d" ? [(@sprintf("d %.2f",d),(;d)) for d in (0.,.1,.2,.3,.35,.4,.45,.5)] :
    G=="thick" ? [(@sprintf("d %.2f thickness x %.2f",d,f),(;d,thickf=f)) for d in (.3,.5) for f in (.7,.85,1.1,1.2)] :
    G=="one" ? [(@sprintf("d 0.50 point %d alone",k),(;d=.5,pts=k:k)) for k in 1:6] :
    G=="relief" ? [("d 0.50 lift of point 1 x 0.90",(;d=.5,cl=[.9,1,1,1,1,1])),("d 0.50 lifts x 0.95",(;d=.5,cl=fill(.95,6))),("d 0.50 without point 1",(;d=.5,pts=2:6)),("d 0.50 radius free",(;d=.5,rmin=.002)),("d 0.50 radius x 1.5",(;d=.5,rmin=.0067)),("d 0.50 points 3,5,6",(;d=.5,pts=[3,5,6])),("d 0.50 points 1,3",(;d=.5,pts=[1,3])),("d 0.60",(;d=.6))] : error("group?")
files=sort(filter(f->endswith(f,".z"),readdir("results")));Z=[vec(readdlm("results/$f")) for f in files];out=Vector{String}(undef,length(cases))
Threads.@threads :dynamic for i in eachindex(cases);n,q=cases[i];s=@elapsed begin
    f0=[try best(;q...,start=z,iters=0).t catch;Inf end for z in Z];r=nothing
    for j in sortperm(f0)[1:min(3,end)];v=try best(;q...,start=Z[j],iters=25) catch;continue end;(r===nothing || v.t<r.t) && (r=v);end;end
    out[i]=line(n,r)*@sprintf("  %.0f s",s);writedlm("results/"*replace(n,' '=>'_',"."=>"")*".z",r.z);println(out[i]);flush(stdout);end
open(io->foreach(l->println(io,l),out),"results/again_$G.txt","w")
