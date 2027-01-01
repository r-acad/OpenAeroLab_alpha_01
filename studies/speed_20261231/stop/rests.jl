# rests.jl <folders...>: how much of a run goes into settling a flow fully that is only a stop on the way: between the step where the loads stand still (residuals below R and CL, CD within tau over w steps) and
# the step where the march moved the transition stations on ("at rest at step"), and the same for the last stop; and what the flow still changed in between
using Printf
runs = NamedTuple[]
for root in ARGS, (d,_,fs) in walkdir(root), f in fs
    (f == "solver.log" || endswith(f, ".log")) || continue
    cl=Float64[]; cd=Float64[]; res=Float64[]; tu=Float64[]; rests=Int[]
    for l in eachline(joinpath(d,f))
        if startswith(l,"ITERATION,")
            p=split(l,','); length(p)>=9 || continue; n=tryparse(Int,p[2]); n===nothing && continue
            n==1 && (empty!(cl);empty!(cd);empty!(res);empty!(tu);empty!(rests)); push!(res,parse(Float64,p[4])); push!(tu,parse(Float64,p[6])); push!(cl,parse(Float64,p[7])); push!(cd,parse(Float64,p[8]))
        elseif startswith(l,"PB TRANSITION: at rest at step"); push!(rests,parse(Int,match(r"at rest at step (\d+)",l)[1]))
        elseif startswith(l,"PB FREEAIR RESULT")
            m=match(r"outcome=(\w+)",l); m===nothing && continue; w=parse(Float64,match(r"wall=([\d.]+)",l)[1])
            length(cl)>40 && all(isfinite,cl) && push!(runs,(; f=joinpath(d,f),out=String(m[1]),wall=w,cl=copy(cl),cd=copy(cd),res=copy(res),tu=copy(tu),rests=filter(<(length(cl)),rests)))
        end
    end
end
unique!(r->(r.cl,r.cd),runs); st=filter(r->r.out=="STEADY",runs); W=sum(r.wall for r in st); println(length(runs)," runs, ",length(st)," settled in ",round(Int,W)," s; with stops on the way: ",count(r->!isempty(r.rests),st),", ",sum(length(r.rests) for r in st)," stops")
function fire(r,a,b,R,w,tau)
    for i in a+w:b
        maximum(view(r.res,i-w+1:i))<=R && maximum(view(r.tu,i-w+1:i))<=R || continue
        p,q=extrema(view(r.cl,i-w+1:i)); c,d=extrema(view(r.cd,i-w+1:i)); (q-p)<=tau*max(abs(r.cl[i]),0.1) && (d-c)<=tau*abs(r.cd[i]) && return i
    end; 0
end
@printf("%8s %4s %8s | %22s %10s %10s | %22s\n","residual","win","band","stops on the way: saved","worst CL","worst CD","last stop: saved")
for R in (1e-2,3e-3,1e-3), w in (10,20), tau in (1e-3,1e-4)
    sa=0.; sb=0.; e1=0.; e2=0.
    for r in st; n=length(r.cl); a=0; per=r.wall/n
        for b in r.rests; i=fire(r,a,b,R,w,tau); i>0 && (sa+=per*(b-i); e1=max(e1,abs(r.cl[i]-r.cl[b])/max(abs(r.cl[b]),0.1)); e2=max(e2,abs(r.cd[i]-r.cd[b])/r.cd[b])); a=b; end
        i=fire(r,a,n,R,w,tau); i>0 && (sb+=per*(n-i))
    end
    @printf("%8.0e %4d %8.0e | %21.1f%% %9.3f%% %9.3f%% | %21.1f%%\n",R,w,tau,100sa/W,100e1,100e2,100sb/W)
end
