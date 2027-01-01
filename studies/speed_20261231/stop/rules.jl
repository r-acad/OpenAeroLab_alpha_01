# rules.jl <folders...>: would an earlier stop have given the same loads? Reads the load histories of finished low-speed runs (solver.log), settled ones and ones that never settled
using Printf
runs = NamedTuple[]
for root in ARGS, (d,_,fs) in walkdir(root), f in fs
    (f == "solver.log" || endswith(f, ".log")) || continue
    cl=Float64[]; cd=Float64[]; res=Float64[]; tu=Float64[]; out=""; wall=NaN; cells=0
    for l in eachline(joinpath(d,f))
        if startswith(l,"ITERATION,")
            p=split(l,','); length(p)>=9 || continue; n=tryparse(Int,p[2]); n===nothing && continue
            n==1 && (empty!(cl);empty!(cd);empty!(res);empty!(tu)); push!(res,parse(Float64,p[4])); push!(tu,parse(Float64,p[6])); push!(cl,parse(Float64,p[7])); push!(cd,parse(Float64,p[8]))
        elseif startswith(l,"PB FREEAIR RESULT") || startswith(l,"PB FACE CENSUS")
            m=match(r"cells=(\d+)",l); m===nothing || (cells=parse(Int,m[1])); m=match(r"outcome=(\w+)",l); m===nothing && continue; out=String(m[1]); m=match(r"wall=([\d.]+)",l); wall=parse(Float64,m[1])
            length(cl)>40 && all(isfinite,cl) && push!(runs,(; f=joinpath(d,f),cells,out,wall,cl=copy(cl),cd=copy(cd),res=copy(res),tu=copy(tu)))
        end
    end
end
st=filter(r->r.out=="STEADY",runs); un=filter(r->r.out!="STEADY",runs); W=sum(r.wall for r in st)
println(length(st)," settled runs (",round(Int,W)," s), ",length(un)," unsettled (",round(Int,sum(r.wall for r in un;init=0.)),  " s)")
span(x,n,w)=(a,b)=extrema(view(x,n-w+1:n)) |> e->(e[1],e[2])
function fire(r,R,w,tau)
    n=length(r.cl); good=0
    for i in w:n
        maximum(view(r.res,i-w+1:i))<=R && maximum(view(r.tu,i-w+1:i))<=R || continue
        a,b=extrema(view(r.cl,i-w+1:i)); c,d=extrema(view(r.cd,i-w+1:i)); (b-a)<=tau*max(abs(r.cl[i]),0.1) && (d-c)<=tau*abs(r.cd[i]) && return i
    end; 0
end
@printf("%8s %4s %8s | %7s %7s | %9s %9s %9s | %s\n","residual","win","band","saved","fired","worst CL","worst CD","95 % CD","unsettled runs: fired, largest later move CL, CD")
for R in (1e-1,1e-2,1e-3), w in (20,40), tau in (1e-3,3e-4,1e-4)
    sv=0.; k=0; e1=Float64[]; e2=Float64[]; for r in st; i=fire(r,R,w,tau); i==0 && continue; n=length(r.cl); sv+=r.wall*(1-i/n); k+=1; push!(e1,abs(r.cl[i]-r.cl[n])/max(abs(r.cl[n]),0.1)); push!(e2,abs(r.cd[i]-r.cd[n])/r.cd[n]); end
    u=0; m1=0.; m2=0.; for r in un; i=fire(r,R,w,tau); i==0 && continue; u+=1; m1=max(m1,maximum(abs.(r.cl[i:end].-r.cl[i]))/max(abs(r.cl[i]),0.1)); m2=max(m2,maximum(abs.(r.cd[i:end].-r.cd[i]))/r.cd[i]); end
    @printf("%8.0e %4d %8.0e | %6.1f%% %3d/%3d | %8.3f%% %8.3f%% %8.3f%% | %d of %d, %.3f%%, %.3f%%\n",R,w,tau,100sv/W,k,length(st),100maximum(e1;init=0.),100maximum(e2;init=0.),100sort(e2)[max(1,ceil(Int,.95length(e2)))],u,length(un),100m1,100m2)
end
