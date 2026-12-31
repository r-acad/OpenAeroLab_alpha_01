src=read("transition_search_20261227/survey_ways.jl",String); include_string(Main,src[1:findfirst("println(length(R)",src)[1]-1])
D=NamedTuple[]; for q in R; q.out=="STEADY"&&!isempty(q.way)||continue; P=[(parse(Int,split(p,':')[1]),parse.(Float64,split(split(p,':')[2],'/'))) for p in split(q.way) if occursin(r"^\d+:[\d.]+/[\d.]+$",p)]
 for k in 2:length(P); P[k][1]-P[k-1][1]>25||continue; e=k<length(P) ? P[k+1][1] : q.steps; prev=P[k][1]-P[k-1][1]; push!(D,(mv=maximum(abs,P[k][2].-P[k-1][2]),n=e-P[k][1],first=P[k][1],prev=prev,re=q.re,f=basename(q.file),a=q.a)); end; end
qu(v,p)=sort(v)[clamp(ceil(Int,p*length(v)),1,length(v))]
for (lo,hi) in ((0.,.002),(.002,.005),(.005,.01),(.01,1.)); v=[d.n for d in D if lo<=d.mv<hi]; isempty(v)||println(lo,"-",hi,"  n ",length(v),"  steps to settle again: median ",qu(v,.5)," 90 % ",qu(v,.9)," 98 % ",qu(v,.98)," max ",maximum(v)); end
v=[d.n/d.first for d in D]; println("against the steps before the first late move of that place: median ",round(qu(v,.5),digits=2)," 98 % ",round(qu(v,.98),digits=2)," max ",round(maximum(v),digits=2))
for d in sort(D,by=x->-x.n)[1:12]; println(d); end
