# merge_profile before and after the change: the same bits, and the same refusals, on 300 random laws.  remap_same.jl <before> <after> <baffle.jl>
using Random
const STEP=only(filter(l->startswith(l,"_smoothstep(x) ="),readlines(ARGS[3])))
function load(f)
    M=Module();s=replace(read(f,String),"\r\n"=>"\n");i=first(findfirst("function merge_profile(",s));j=last(findnext("\nend",s,i))
    Base.include_string(M,STEP);Base.include_string(M,s[i:j]);M.merge_profile
end
const old=load(ARGS[1]);const new=load(ARGS[2])
go(f,a;k...)=try (0,Base.invokelatest(f,a...;k...)) catch e;(1,sprint(showerror,e)) end
function main()
    rng=Xoshiro(1);n=[0,0];to=tn=0.0
    for t in 1:300
        J=rand(rng,40:160);h=10.0^rand(rng,-6:0.1:-3);q=1+0.25rand(rng);D=[0.0;cumsum(h .* q .^ (0:J-1))];x=(D,h*10.0^(3rand(rng)));kw=(q_slow=rand(rng,(1.0,1.02)),q_fast=q+0.01+0.2rand(rng),w=rand(rng,(4.0,6.0)),lg=1.0)
        to+=@elapsed a=go(old,x;kw...);tn+=@elapsed b=go(new,x;kw...);n[a[1]+1]+=1
        isequal(a,b) || error("case $t differs")
    end
    println("300 cases: ",n[1]," built with identical bits, ",n[2]," refused with the same words; ",round(to;digits=1)," s before, ",round(tn;digits=1)," s after")
end
main()
