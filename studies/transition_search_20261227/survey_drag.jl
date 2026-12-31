# drag during the way back to a settled flow, after each late move: histories of the design judge
using TOML; A=NamedTuple[]
for d in ("laminar_design_20261226/results/d2/read","laminar_design_20261226/results/d2/store","laminar_design_20261226/results"), f in (isdir(d) ? readdir(d) : String[]); endswith(f,".history.csv")||continue
 tf=joinpath(d,replace(f,".history.csv"=>"")); isfile(tf)||continue; T=try TOML.parsefile(tf) catch; continue end; out=get(T,"outcome","?")
 q=[parse.(Float64,split(l,',')) for l in Iterators.drop(eachline(joinpath(d,f)),1)]; length(q)<60&&continue; last_=0; cd0=NaN; pk=0.; pr=0.; n=0
 for i in eachindex(q); if q[i][2]<2e-6 || (i<length(q) && q[i][2]<1e-4 && q[i+1][2]>1e3*q[i][2] && q[i+1][2]>1e-2)     # settled here
    isnan(cd0)||n<=25||push!(A,(dev=pk,res=pr,n=n,ok=true,f=f[end-30:end-17],out=out,at=i)); cd0=q[i][7]; pk=0.; pr=0.; n=0
   else; n+=1; isnan(cd0)||(pk=max(pk,abs(q[i][7]/cd0-1)); pr=max(pr,q[i][2])); end; end
 (!isnan(cd0)&&n>25)&&push!(A,(dev=pk,res=pr,n=n,ok=false,f=f[end-30:end-17],out=out,at=length(q))); end
g=[a.dev for a in A if a.ok]; b=[a for a in A if !a.ok]; println(length(g)," ways back that settled: largest drag change median ",round(sort(g)[end÷2+1],digits=4)," 98 % ",round(sort(g)[ceil(Int,.98*end)],digits=4)," max ",round(maximum(g),digits=4))
println("above 2 %: ",count(>(.02),g),"  above 5 %: ",count(>(.05),g),"  above 10 %: ",count(>(.1),g)); println("not settled:"); foreach(println,b); println("settled with more than 2 %:"); foreach(println,[a for a in A if a.ok&&a.dev>.02])
