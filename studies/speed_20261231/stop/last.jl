# last.jl <folder>: what the first closing step (the caller's continuity step) did to the residuals of each settled run, and how long the run had been within 10x, 100x, 1000x of the stop
using Printf, Statistics
tot=0.0; sv=zeros(3); D=NTuple{3,Float64}[]
for (d,_,fs) in walkdir(ARGS[1]), f in fs
    f=="loads_history.csv" || continue; isfile(joinpath(d,"result.toml")) || continue; t=read(joinpath(d,"result.toml"),String); occursin("outcome = \"STEADY\"",t) || continue
    w=match(r"\nwall[a-z_]* = ([\d.]+)",t); w=w===nothing ? NaN : parse(Float64,w[1])
    H=[parse.(Float64,split(l,',')) for l in Iterators.drop(eachline(joinpath(d,f)),1)]; n=length(H); n>40 || continue
    c=findfirst(i->H[i][3]>10*H[1][3],2:n); c===nothing && continue; c+=1
    g(h)=max(h[6]/1e-6,h[18]/1e-7,h[19]/1e-7,h[17]/1e-6); push!(D,(H[c-1][6]/H[c][6],H[c-1][18]/H[c][18],H[c][5]))
    global tot+=n; for (j,x) in enumerate((10,100,1000)); a=something(findlast(h->g(h)>x,H),0); global sv[j]+=c-1-a; end
end
println(length(D)," settled runs, ",tot," steps"); @printf("first closing step: momentum residual falls by a factor %.1f (median; quarter below %.1f), k by %.2f, linear iterations %.0f\n",median(first.(D)),quantile(first.(D),.25),median(getindex.(D,2)),median(last.(D)))
for (j,x) in enumerate((10,100,1000)); @printf("steps spent within %5d x the stop before closing: %.1f %% of all\n",x,100sv[j]/tot); end
