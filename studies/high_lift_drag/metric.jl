const grits=(80,120,180)
function curves(f)
    c=Dict(g=>NTuple{3,Float64}[] for g in grits)
    seen=Int[]
    for s in strip.(readlines(f))
        m=match(r"^zone,\s*t=\"(\d+) grit\"",s)
        if !isnothing(m)
            push!(seen,parse(Int,m[1]))
        elseif !isempty(seen) && !isempty(s)
            a,cl,cd=parse.(Float64,split(s))
            @assert isfinite(a+cl+cd) && cd>0
            push!(c[last(seen)],(a,cl,cd))
        end
    end
    @assert Tuple(seen)==grits && all(g->all(>(0),diff(first.(c[g]))),grits)
    c
end
# A shared node in a strictly increasing segment counts once. A reversal, ambiguity or gap gives no value.
function bracket(rows,x,i,j)
    values=Float64[]
    for k=2:length(rows)
        l,r=rows[k-1],rows[k]
        lo,hi=minmax(l[i],r[i])
        lo<=x<=hi || continue
        l[i]<r[i] || return nothing
        push!(values,x==lo ? l[j] : x==hi ? r[j] : l[j]+(x-lo)*(r[j]-l[j])/(hi-lo))
    end
    hits=unique(values)
    length(hits)==1 ? only(hits) : nothing
end
errpct(val,ref)=isnothing(ref) ? nothing : 100*(val/ref-1)
function verdict(dcl,pct,matched)
    any(isnothing,(dcl,pct,matched)) && return "unresolved"
    abs(dcl)<=.05 && abs(pct)<=10 && abs(matched)<=10 ? "screen" : "review"
end
function compareforce(rows,a,cl,cd)
    lm=bracket(rows,a,1,2)
    dm=bracket(rows,a,1,3)
    li=argmax(getindex.(rows,2))
    matchcd=bracket(@view(rows[1:li]),cl,2,3)
    dcl=isnothing(lm) ? nothing : cl-lm
    pct=errpct(cd,dm)
    matched=errpct(cd,matchcd)
    (;lm,dm,matchcd,dcl,pct,matched,decision=verdict(dcl,pct,matched))
end
delta(x,y)=isnothing(x)||isnothing(y) ? nothing : y-x
function difference(a,b,g)
    change=errpct(b.cd,a.cd)
    ca=a.scores[g];cb=b.scores[g]
    (;change,dcl=b.cl-a.cl,dcd=b.cd-a.cd,dp=delta(a.cdp,b.cdp),df=delta(a.cdf,b.cdf),
      at_angle_pp=delta(ca.pct,cb.pct),at_lift_pp=delta(ca.matched,cb.matched),
      decision1=ca.decision,decision2=cb.decision,
      flag=abs(change)>=2 || ca.decision!=cb.decision)
end
