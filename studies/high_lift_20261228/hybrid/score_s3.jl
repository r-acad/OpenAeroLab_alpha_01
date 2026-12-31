# score_s3.jl : rules S3-1 to S3-4 (plan, 29 Dec 2026): slat, main element and flap against NASA CR-166018 (cases/gaw1_slat15/measured_lift.csv); reads the logs; settled points only. TAG = _sst or _sa
using Printf
const H=joinpath(@__DIR__,"..","results","hybrid");const TAG=isempty(ARGS) ? "_sst" : ARGS[1]
rd(n)=(d=Dict{Float64,Float64}();o=Float64[];for f in (joinpath(H,"me_$n.log"),joinpath(H,"me_$(n)_top.log"));isfile(f) || continue;for l in eachline(f);m=match(r"^CASE \S+ alpha +([-\d.]+) .*? cells (\w+) .*? CL ([-\d.]+) CD",l);m===nothing && continue;a=parse(Float64,m[1]);m[2]=="STEADY" ? (d[a]=parse(Float64,m[3])) : push!(o,a);end;end;(d,o))
M=Dict{String,Vector{NTuple{2,Float64}}}();for l in readlines(joinpath(@__DIR__,"..","cases","gaw1_slat15","measured_lift.csv"))[2:end];c=split(l,',');push!(get!(M,String(c[1]),NTuple{2,Float64}[]),(parse(Float64,c[2]),parse(Float64,c[3])));end
at(v,a)=(k=findlast(p->p[1]<=a,v);k===nothing || k==length(v) ? NaN : v[k][2]+(a-v[k][1])/(v[k+1][1]-v[k][1])*(v[k+1][2]-v[k][2]))
ok(x)=x ? "MET" : "MISSED";top=Dict{String,Float64}()
for (n,name) in (("E","slat 42, flap 30"),("F","slat 42, flap 40"),("D","slat 27, flap retracted"))
    d,o=rd("slat_$n$TAG");println("$n, $name:",isempty(d) ? " nothing settled yet" : "",isempty(o) ? "" : "   not settled at $(o)");isempty(d) && continue
    for a in sort(collect(keys(d)));@printf("  %5.1f  computed %.3f  tunnel %.3f  %+6.1f %%\n",a,d[a],at(M[n],a),100(d[a]/at(M[n],a)-1));end
    q=[abs(d[a]/at(M[n],a)-1) for a in keys(d) if 0<=a<=8];n=="D" || println("  S3-1 (0 to 8 degrees within 5 %): ",ok(all(q.<=0.05)))
    i=argmax(d);t=M[n][argmax(last.(M[n]))];top[n]=d[i];e=d[i]/t[2]-1;last_=i==maximum(keys(d));@printf("  largest %.3f at %.1f (tunnel %.3f at %.1f): %+.1f %%, %+.1f deg%s\n",d[i],i,t[2],t[1],100e,i-t[1],last_ ? "; STILL RISING at the last settled angle" : "")
    println(n=="D" ? "  S3-4 (within 7 %): " : "  S3-2 (within 7 % and 3 degrees): ",ok(abs(e)<=0.07 && (n=="D" || abs(i-t[1])<=3)),last_ ? ", provisional" : "")
end
S=TAG=="_sst" ? Dict("B4"=>3.333,"C1"=>3.232) : Dict("B4"=>3.482,"C1"=>3.415)   # largest lift without the slat, score_sa3.jl, 29 Dec 2026
for (n,b,g) in (("E","B4",0.45),("F","C1",0.29));haskey(top,n) && @printf("S3-3, gain of the slat, %s less %s: %+.3f (tunnel %+.2f): %s\n",n,b,top[n]-S[b],g,ok(abs(top[n]-S[b]-g)<=0.15));end
for t in (13,17);d,_=rd("slat_E$t$TAG");e,_=rd("slat_E$TAG");for a in sort(collect(keys(d)));haskey(e,a) && @printf("S3-5, slat turned %d degrees instead of 15, at %.0f: %+.3f in lift\n",t,a,d[a]-e[a]);end;end
