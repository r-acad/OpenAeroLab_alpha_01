# tail.jl <folder>: the last stretch of the settled runs with a control: which quantity is the last to reach its limit, how fast it falls, seconds from residual 1e-2 / 1e-3 to the end
using Printf, Statistics
rows=NamedTuple[]
for (d,_,fs) in walkdir(ARGS[1]), f in fs
    f=="solver.log" || continue
    H=Vector{Float64}[]; w=0.0; out=""
    for l in eachline(joinpath(d,f))
        if startswith(l,"ITERATION,"); p=split(l,','); length(p)>=9 || continue; v=tryparse.(Float64,p[2:end]); any(isnothing,v[1:7]) && continue; v[1]==1 && empty!(H); push!(H,Float64[something(x,NaN) for x in v])
        elseif startswith(l,"PB FREEAIR RESULT"); m=match(r"outcome=(\w+)",l); out=String(m[1]); w=parse(Float64,match(r"wall=([\d.]+)",l)[1]); end
    end
    out=="STEADY" && length(H)>40 || continue; n=length(H); per=w/n
    last_above(k,t)=something(findlast(h->!(h[k]<=t),H),0)
    push!(rows,(;d=relpath(d,ARGS[1]),n,w,per,a=[last_above(3,1e-6),last_above(4,1e-7),last_above(5,1e-7)],t2=per*(n-max(last_above(3,1e-2),last_above(5,1e-2))),t3=per*(n-max(last_above(3,1e-3),last_above(5,1e-3)))))
end
println(length(rows)," runs; columns of the first line: "); 
for r in sort(rows;by=r->-r.t3)[1:12]; @printf("%-48s %5d steps %6.0f s (%.2f s a step); last above its limit: momentum %5d, k %5d, omega %5d; from 1e-2: %5.0f s, from 1e-3: %5.0f s\n",r.d,r.n,r.w,r.per,r.a...,r.t2,r.t3); end
@printf("all: %.0f s, from 1e-2 on %.0f s, from 1e-3 on %.0f s; median run %.0f s, median tail from 1e-2 %.0f s, from 1e-3 %.0f s; tails over 60 s: %d\n",sum(r.w for r in rows),sum(r.t2 for r in rows),sum(r.t3 for r in rows),median(r.w for r in rows),median(r.t2 for r in rows),median(r.t3 for r in rows),count(r->r.t3>60,rows))
