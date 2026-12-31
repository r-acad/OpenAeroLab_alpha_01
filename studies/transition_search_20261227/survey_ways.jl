# every run of the low-speed solver with predicted transition in the study folders: outcome, and the moves after converged flows
roots=["laminar_design_20261226","laminar_transition","ac75_angle_20261226"]; R=[]
for r in roots, (d,_,fs) in walkdir(r), f in fs; (endswith(f,".log")||endswith(f,".txt"))||continue; L=readlines(joinpath(d,f))
  for i in eachindex(L); m=match(r"^CASE alpha\s+(\S+) Re (\S+) ncrit (\S+)\s+(\S+)\s+(\d+) steps\s+(\S+) s.*CD (\S+)",L[i]); m===nothing&&continue
    w=""; for j in i+1:min(i+3,length(L)); startswith(L[j],"  way ")&&(w=L[j][7:end]); end; push!(R,(file=joinpath(d,f),a=m[1],re=m[2],nc=m[3],out=m[4],steps=parse(Int,m[5]),wall=parse(Float64,m[6]),cd=m[7],way=w)); end; end
println(length(R)," runs; ",join(["$o $(count(q->q.out==o,R))" for o in unique(q.out for q in R)],", "))
big=0; tab=Dict{Tuple{Int,Bool},Int}()
for q in R; isempty(q.way)&&continue; P=[(parse(Int,split(p,':')[1]),parse.(Float64,split(split(p,':')[2],'/'))) for p in split(q.way) if occursin(r"^\d+:[\d.]+/[\d.]+$",p)]
  length(P)<2&&continue; late=[(P[k][1],P[k][2].-P[k-1][2]) for k in 2:length(P) if P[k][1]-P[k-1][1]>25]; mv=isempty(late) ? 0. : maximum(maximum(abs,x[2]) for x in late); b=mv<.002 ? 1 : mv<.005 ? 2 : mv<.01 ? 3 : 4
  tab[(b,q.out=="STEADY")]=get(tab,(b,q.out=="STEADY"),0)+1; end
for (b,n) in enumerate(("largest late move <0.002","0.002-0.005","0.005-0.010",">0.010")); println(rpad(n,28)," settled ",get(tab,(b,true),0),"  not ",get(tab,(b,false),0)); end
println("\nnot settled:"); for q in R; q.out=="STEADY"&&continue; println(basename(dirname(q.file)),"/",basename(q.file)," a ",q.a," Re ",q.re," N ",q.nc," ",q.out," ",q.steps," steps ",q.wall," s | ",last(q.way,150)); end
s=[q.steps for q in R if q.out=="STEADY"]; println("\nsteps of settled runs: median ",sort(s)[end÷2]," largest ",maximum(s)); 
