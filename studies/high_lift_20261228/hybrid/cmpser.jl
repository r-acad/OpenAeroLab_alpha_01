# cmpser.jl <run log> <measured csv> <columns that pick the layout, a=b;..> : settled lifts beside the measured line
using DelimitedFiles,Printf
L=[(parse(Float64,m[1]),strip(m[2]),parse(Float64,m[3]),parse(Float64,m[4])) for l in eachline(ARGS[1]) for m in (match(r"^CASE \S+ alpha +([-\d.]+) +\d+ cells (\S+) .*CL ([-\d.]+) CD ([-\d.]+)",l),) if m!==nothing]
d,h=readdlm(ARGS[2],',';header=true,comments=true);h=vec(String.(h));q=trues(size(d,1));for x in split(ARGS[3],';');a,b=split(x,'=');q.&=d[:,findfirst(==(a),h)].==parse(Float64,b);end
ca=findfirst(==("alpha_deg"),h);cl=findfirst(==("cl"),h);p=sortperm(d[q,ca]);X=Float64.(d[q,ca][p]);Y=Float64.(d[q,cl][p]);li(t)=(i=clamp(searchsortedlast(X,t),1,length(X)-1);Y[i]+(Y[i+1]-Y[i])*(t-X[i])/(X[i+1]-X[i]))
for (a,o,c,cd) in L;@printf("%6.2f deg  %-10s ours %.3f  tunnel %.3f  %+.1f %%   drag %.4f\n",a,o,c,li(a),100(c/li(a)-1),cd);end
s=[x for x in L if x[2]=="STEADY"];isempty(s) || (b=argmax(x->x[3],s);k=argmax(Y);@printf("largest settled: %.3f at %.1f deg; tunnel %.3f at %.1f\n",b[3],b[1],Y[k],X[k]))
