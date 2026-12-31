# lift_cause.jl: clause (C), lowest pressure on Standard at 2 deg: is the new mesh's excess of 0.00014 a local error? Mean and scatter of the pressure error against the reference on the upper side, in windows around the lowest value (x 0.095)
include("against_ref_fn.jl")
let t="2412_a2.0",R=rd("flow/surface_$(t)_direct_L2.csv"),sR=arc(R),up=argmin(R.cp),sg=sign(sR[up])
    println("window x        mesh    level   mean error    scatter (rms about the mean)   largest cell-to-cell kink of the error")
    for (a,b) in ((0.05,0.15),(0.08,0.11),(0.15,0.95)),l in (1,2),m in ("old","nose","smooth","new")
        f="flow/surface_$(t)_$(m)_L$l.csv";isfile(f) || continue;d=rd(f);s=arc(d)
        e=[d.cp[i]-lin(sR,R.cp,s[i]*(s[i]>0 ? sR[end]/s[end] : sR[1]/s[1])) for i in eachindex(s)]
        I=findall(i->a<=d.x[i]<b && sign(s[i])==sg,eachindex(s));w=d.ds[I]./sum(d.ds[I]);μ=sum(w.*e[I]);k=maximum(abs(e[I[j+1]]-2e[I[j]]+e[I[j-1]]) for j in 2:length(I)-1)
        @printf("%.2f to %.2f    %-7s %d      %+.5f      %.5f                         %.5f\n",a,b,m,l,μ,sqrt(sum(w.*(e[I].-μ).^2)),k)
    end
end
