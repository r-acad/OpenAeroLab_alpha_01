# Measured taps are the sampling grid. A missed tap stays in the denominator.
module PressureMetrics

function sorted_curve(points)
    p=sort([(Float64(x),Float64(y)) for (x,y) in points];by=first)
    all(row->all(isfinite,row),p) && all(>(0),diff(first.(p))) ||
        throw(ArgumentError("Pressure samples need finite, unique positions on each face."))
    p
end

function sample(p,x;gap=.1)
    j=searchsortedfirst(p,(x,0.);by=first)
    j>length(p) && return nothing
    x1,y1=p[j]
    x==x1 && return y1
    j==1 && return nothing
    x0,y0=p[j-1]
    x1-x0>gap+4eps() && return nothing
    y0+(y1-y0)*(x-x0)/(x1-x0)
end

# One resolved recompression through the sonic pressure. A plateau at
# exactly the sonic value cannot identify a unique position.
function crossing(p,mach)
    mach isa Real && !(mach isa Bool) && 0<mach<1 || return (status="outside",)
    cpstar=2/(1.4mach^2)*(((2+.4mach^2)/2.4)^3.5-1)
    found=NamedTuple[]
    for i in 2:length(p)
        x,y=p[i-1]
        z,w=p[i]
        y<cpstar<=w || continue
        where_x=x+(z-x)*(cpstar-y)/(w-y)
        .30<=where_x<=.80 || continue
        status=z-x>.1+4eps() ? "gap" :
            (w==cpstar && (i==length(p) || p[i+1][2]<=cpstar)) ? "ambiguous" : "resolved"
        push!(found,(;status,x=where_x,width=z-x,left=x,right=z))
    end
    length(found)==1 ? merge(only(found),(;cpstar)) :
        (;status=isempty(found) ? "absent" : "ambiguous",cpstar)
end

function errors(rows)
    kept=filter(t->t.predicted!==nothing,rows)
    n=length(kept)
    head=(;count=n,total=length(rows),coverage=isempty(rows) ? 0. : n/length(rows))
    n==0 && return head
    delta=[t.predicted-t.measured for t in kept]
    merge(head,(;mae=sum(abs,delta)/n,bias=sum(delta)/n,worst=maximum(abs,delta)))
end

function compare(faces,taps;mach=nothing)
    calc=Dict(k=>sorted_curve(v) for (k,v) in faces)
    rows=NamedTuple[]
    for side in ("upper","lower"), (x,y) in get(taps,side,Tuple[])
        isfinite(x) && isfinite(y) || throw(ArgumentError("Invalid measured tap"))
        push!(rows,(;side,x,measured=y,predicted=sample(get(calc,side,Tuple[]),x)))
    end
    upper=filter(t->t.side=="upper" && t.predicted!==nothing,rows)
    peak=if !isempty(upper)
        a=argmin(t->t.predicted,upper)
        b=argmin(t->t.measured,upper)
        (;computed=a.predicted,measured=b.measured,x=a.x,measured_x=b.x,error=a.predicted-b.measured)
    end
    shock=if !isnothing(mach)
        a=crossing(get(calc,"upper",Tuple[]),mach)
        b=crossing(sorted_curve(get(taps,"upper",Tuple[])),mach)
        resolved=a.status=="resolved" && b.status=="resolved"
        (;computed=a,measured=b,error=resolved ? a.x-b.x : nothing,
            limit=resolved ? max(.02,b.width/2) : nothing)
    end
    (;all=errors(rows),nose=errors(filter(t->t.x<=.1,rows)),peak,shock,rows)
end

function warnings(c;gas=false)
    flags=String[]
    c.all.coverage<.90 && push!(flags,"Too few measured positions covered")
    c.all.count>0 && c.all.mae>(gas ? .05 : .10) && push!(flags,"Mean pressure error")
    (isnothing(c.peak) || abs(c.peak.error)>(gas ? .10 : .25)) && push!(flags,"Upper peak pressure")
    if gas
        if isnothing(c.shock) || isnothing(c.shock.error)
            push!(flags,"Shock unresolved")
        elseif abs(c.shock.error)>c.shock.limit
            push!(flags,"Shock location")
        end
    end
    flags
end

end
