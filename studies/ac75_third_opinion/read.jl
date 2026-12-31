# read.jl: every settled run (results/*.txt): lift and incidence in the design's frame, lowest wall pressure and where; then per point the values at the target lift
using Printf
const CH=(0.999428807,1.000556646,1.000582794,1.000201388,1.000648869,1.000735040); const ROT=(0.454651,-0.581130,-0.625101,-0.144834,-0.753130,-1.004475)
const CLT=(0.50,0.26,0.19,0.37,0.18,0.13); const SIG=(0.52,0.38,0.33,0.44,0.33,0.32)
const PORT=((1.036759,-0.541548),(1.090077,-0.380831),(0.516662,-0.330226),(1.149350,-0.442726),(0.720383,-0.330163),(0.816582,-0.307318)); const JX=((2.1041,-0.7812),(1.3480,-0.3919),(0.7276,-0.3393),(1.6228,-0.4721),(0.9035,-0.3379),(0.9349,-0.3126))
function minima(f)          # lowest cp per side with its x, and the lowest ahead of 0.05, aft of 0.6 on the upper side
    L=[parse.(Float64,split(l,',')) for l in readlines(f)[2:end]]; n=argmin([q[3] for q in L]); h=sum(q[4] for q in L[1:n])/n < sum(q[4] for q in L[n:end])/(length(L)-n+1)      # one row per face along the wall: x, y, Cp in columns 3, 4, 6
r=[((i<n)==h ? "lower" : "upper",q[3],q[6]) for (i,q) in enumerate(L)]
    low(c)=(v=filter(c,r); isempty(v) ? (NaN,NaN) : (w=v[argmin(last.(v))]; (w[3],w[2]))); (all=low(_->true),upper=low(q->q[1]=="upper"),nose=low(q->q[1]=="upper"&&q[2]<0.05),hinge=low(q->q[1]=="upper"&&0.6<q[2]<0.9),lower=low(q->q[1]=="lower"))
end
runs=Dict{Tuple{Int,String},Vector{Any}}()
for f in sort(filter(f->occursin(r"^p\d_.*\.txt$",f),readdir("results")))
    k=parse(Int,f[2]); 
    for l in eachline(joinpath("results",f)); m=match(r"^CASE alpha\s+(\S+) Re (\S+) ncrit (\S+)(?: (\S+/\S+))?\s+(\S+)\s+(\d+) steps\s+(\S+) s\s+CL (\S+) CD (\S+)",l); m===nothing && continue
        d=joinpath("results",f[1:end-4]); s=filter(q->startswith(q,"surface")&&occursin(m[2],q),readdir(d)); a=nothing
        for q in s; v=tryparse(Float64,split(q,'_')[2]); v!==nothing && abs(v-parse(Float64,m[1]))<0.0051 && (a=(v,q)); end; a===nothing && continue
        q=minima(joinpath(d,a[2])); set=(q0=match(r"_(fine|xt|xn)_",f))!==nothing ? String(q0[1]) : m[4]===nothing ? "nose" : "trip"
        m[5]=="STEADY" && push!(get!(runs,(k,set),[]),(al=a[1]-ROT[k],cl=parse(Float64,m[8])*CH[k],cd=parse(Float64,m[9])*CH[k],q...))
        @printf("p%d %-5s %-10s incidence %7.4f lift %.5f (target %.2f) drag %.6f lowest cp %.4f at %.4f | nose %.4f at %.4f | hinge %.4f at %.4f | lower %.4f at %.4f\n",k,set,m[5],a[1]-ROT[k],parse(Float64,m[8])*CH[k],CLT[k],parse(Float64,m[9])*CH[k],q.all...,q.nose...,q.hinge...,q.lower...)
    end
end
println("\nAt the target lift, from the two nearest runs:\npoint set   incidence  hydrofoil JXfoil | lowest cp  hydrofoil JXfoil  | margin to -sigma*")
for ((k,set),v) in sort(collect(runs);by=first)
    w=sort(v;by=q->abs(q.cl-CLT[k])); one=length(w)<2; if one; haskey(runs,(k,"trip")) && length(runs[(k,"trip")])>1 || continue; s=sort(runs[(k,"trip")];by=q->abs(q.cl-CLT[k])); a=w[1]; r=(CLT[k]-a.cl)/(s[2].cl-s[1].cl); b=(al=a.al+(s[2].al-s[1].al),cl=a.cl+(s[2].cl-s[1].cl),all=a.all.+(s[2].all.-s[1].all)); else; a,b=w[1],w[2]; end; t=(CLT[k]-a.cl)/(b.cl-a.cl); g(f)=f(a)+t*(f(b)-f(a))
    @printf("p%d    %-5s %8.4f   %8.4f %7.4f | %8.4f   %8.4f %8.4f | %+.4f   (nearest run %.4f from the target lift%s)\n",k,set,g(q->q.al),PORT[k][1],JX[k][1],g(q->q.all[1]),PORT[k][2],JX[k][2],g(q->q.all[1])+SIG[k],abs(a.cl-CLT[k]),one ? "; one run, slope of the Standard mesh" : "")
end
