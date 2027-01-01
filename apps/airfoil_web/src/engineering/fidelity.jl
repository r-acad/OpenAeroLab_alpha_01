# Cross-checks for two-dimensional section results. Never promotes a failed native status.
module SectionFidelity

import ..AirfoilJXBackend, ..AirfoilJobControl
const JX=AirfoilJXBackend.JXfoil
good(v)=v isa Real && !(v isa Bool) && isfinite(v)

# `te`: where the section ends. A turned control brings its trailing edge ahead of x/c 1.
function curve(data,te=1.;nose=.02)
    data isa AbstractVector && length(data)>=8 || return nothing
    pairs=Tuple{Float64,Float64}[]
    for p in data
        x,y=if p isa AbstractDict
            get(p,"x",nothing),get(p,"cp",nothing)
        elseif (p isa AbstractVector || p isa Tuple) && length(p)>=2
            p[1],p[2]
        else
            return nothing
        end
        good(x)&&good(y)&&-.1<=x<=1.1 || return nothing
        push!(pairs,(x,y))
    end
    sort!(pairs;by=first)
    gaps=diff(first.(pairs))
    # Co-located values have no unique linear interpolant. Do not silently drop one.
    all(>(0),gaps) && maximum(gaps)<=.1 && pairs[1][1]<=nose && pairs[end][1]>=te-.02 || return nothing
    pairs
end

function area(pairs,lo,hi)
    total=0.
    for i in 2:length(pairs)
        a,b=pairs[i-1]; c,d=pairs[i]
        l,r=max(a,lo),min(c,hi)
        r>l || continue
        total+=(r-l)*(b+(d-b)*((l-a)+(r-a))/(2*(c-a)))
    end
    total
end

function check_pressure(point;te=1.)
    backend=get(point,"backend","")
    source=backend=="jxfoil" ? "Reconstructed panels, may include inviscid fill" :
        backend=="xfoil" ? "XFOIL CPWR" : "Recorded CFD surface"
    result=Dict{String,Any}("source"=>source,"status"=>"incomplete",
        "reason"=>"Need both faces, at least eight finite samples each, leading and trailing edges, and no large gaps.")
    cp=get(point,"cp",nothing)
    cp isa AbstractDict || return result
    u=curve(get(cp,"upper",nothing),te);l=curve(get(cp,"lower",nothing),te)
    (isnothing(u)||isnothing(l)) && return result
    lo=max(first(u)[1],first(l)[1]);hi=min(last(u)[1],last(l)[1])
    normal=area(l,lo,hi)-area(u,lo,hi)
    good(normal) || return result
    upper=minimum(last,u); lower=minimum(last,l)
    face=upper<=lower ? u : l
    merge!(result,Dict("lo"=>lo,"hi"=>hi,"normal_pressure"=>normal,
        "minimum"=>min(upper,lower),"side"=>upper<=lower ? "upper" : "lower",
        "x"=>face[argmin(last.(face))][1],"upper_count"=>length(u),"lower_count"=>length(l)))
    meta=get(point,"diagnostics",nothing)
    transient=meta isa AbstractDict && (get(meta,"time_mode","")=="physical" ||
        startswith(string(get(meta,"clock","")),"physical time") || get(meta,"physical_time",false)===true)
    if transient || haskey(point,"coefficient_method") && occursin("mean",lowercase(string(point["coefficient_method"])))
        result["status"]="snapshot"
        result["reason"]="Snapshot pressure only. Time averages and instantaneous pressure cannot be paired."
        return result
    end
    a,cl,cd=(get(point,k,nothing) for k in ("alpha_deg","cl","cd"))
    if !all(good,(a,cl,cd)) || cd<=0
        result["reason"]="Missing loads, invalid drag or unavailable angle."
        return result
    end
    reported=cl*cosd(a)+cd*sind(a)
    delta=normal-reported
    all(good,(reported,delta)) || return result
    limit=max(.02,.05abs(reported))
    flag=abs(delta)>limit
    merge!(result,Dict("normal_load"=>reported,"difference"=>delta,"limit"=>limit,
        "status"=>flag ? "review" : "consistent",
        "reason"=>flag ? "Check surface assignment, missing loads or pressure scaling." :
            "Sampled pressure is consistent with the normal load within the screening band."))
end

function trips(flow)
    a=get(flow,"trip_upper",nothing);b=get(flow,"trip_lower",nothing)
    all(x->good(x)&&0<x<=1,(a,b)) ||
        throw(ArgumentError("JXfoil needs both trip locations in (0, 1]. Set 1 for natural transition."))
    Float64(a),Float64(b)
end

function station_minimum(r)
    cmin=Inf
    for s in (r.upper,r.lower)
        length(s.ue)==length(s.xc)>=3 && all(good,s.xc) && all(good,s.ue) &&
            minimum(s.xc)<.2 && maximum(s.xc)>.8 || return nothing
        cmin=min(cmin,minimum(v->1-v^2,s.ue))
    end
    good(cmin) ? cmin : nothing
end

# Explicit prescribed trips use the same fixed-angle viscous solver and input convention
# as the design comparison. Each angle starts independently. Never replace a failed
# tripped solution by a natural-transition solution.
function tripped_sweep(foil,alphas,flow;mach=0.,solve=JX.solve_coupled_case_viscal)
    top,bot=trips(flow)
    re=flow["reynolds"];ncrit=flow["ncrit"]
    points=Dict{String,Any}[]
    for alpha in sort!(unique(Float64.(alphas)))
        AirfoilJobControl.check_cancelled()
        if mach>1e-6
            push!(points,AirfoilJXBackend._unsupported(alpha,mach))
            continue
        end
        p=try
            r=solve(foil,alpha;reynolds=re,ncrit=ncrit,mach=0.,xtr_top=top,xtr_bot=bot)
            v=AirfoilJXBackend._point_payload(r)
            v["viscous_station_cp_min"]=station_minimum(r)
            if r.provenance.converged
                all(good,(r.cl,r.cd,r.cm_c4,r.top_xtr,r.bot_xtr,r.reynolds,r.alpha_deg,r.provenance.selected_residual)) &&
                    r.cd>0 && r.provenance.selected_residual>=0 && abs(r.alpha_deg-alpha)<=1e-5 &&
                    isapprox(r.reynolds,re;rtol=1e-8) && r.ncrit==ncrit &&
                    0<=r.top_xtr<=1 && 0<=r.bot_xtr<=1 && v["viscous_station_cp_min"]!==nothing ||
                    throw(ArgumentError("Incomplete JXfoil tripped solution or mismatched operating point."))
            end
            v
        catch err
            err isa InterruptException && rethrow()
            AirfoilJobControl.check_cancelled()
            AirfoilJXBackend._error_result(alpha,err)
        end
        p["analysis_mach"]=0.
        p["provenance"]["trip_upper"]=top
        p["provenance"]["trip_lower"]=bot
        p["provenance"]["transition_request"]="Prescribed x/c, independent starts"
        push!(points,p)
    end
    Dict{String,Any}("backend"=>"jxfoil","points"=>points,
        "status"=>all(p->p["status"]=="ok",points) ? "ok" : "partial")
end

# Coverage at native viscous stations is separate from the reconstructed panel curve. Both sides begin where the flow
# divides, which at high incidence lies behind the nose: their first stations must be neighbours, and one side must pass the nose.
function station_coverage(bl;te=1.)
    bl isa AbstractDict || return "incomplete"
    starts=Float64[];ahead=Inf
    for side in ("upper","lower")
        face=get(bl,side,nothing)
        face isa AbstractDict || return "incomplete"
        x=get(face,"x",nothing);u=get(face,"ue",nothing)
        x isa AbstractVector && u isa AbstractVector && length(x)==length(u) || return "incomplete"
        pairs=curve(collect(zip(x,u)),te;nose=.5)
        isnothing(pairs) && return "incomplete"
        push!(starts,x[1]);ahead=min(ahead,pairs[1][1])
    end
    ahead<=.02 && abs(starts[1]-starts[2])<=.02 ? "covered" : "incomplete"
end

function annotate!(p;te=1.)
    backend=p["backend"]
    backend in ("jxfoil","xfoil","lowspeed","transonic","cavitation") || return p
    p["pressure_check"]=check_pressure(p;te)
    if backend=="jxfoil" && (haskey(p,"boundary_layer") || haskey(p,"viscous_station_cp_min"))
        p["station_coverage"]=station_coverage(get(p,"boundary_layer",nothing);te)
    end
    prov=get(p,"provenance",nothing)
    if backend in ("jxfoil","xfoil") && prov isa AbstractDict && haskey(prov,"trip_upper")
        top=get(p,"top_xtr",nothing);bot=get(p,"bot_xtr",nothing)
        if all(good,(top,bot)) && 0<=top<=1 && 0<=bot<=1
            later=top>prov["trip_upper"]+1e-5 || bot>prov["trip_lower"]+1e-5
            p["transition_check"]=later ? "review" : "within"
        else
            p["transition_check"]="unavailable"
        end
    end
    p
end
end
