const check=require
const finite=number
const CHANNELS=(:cl,:cd,:cm,:cp,:alpha)
function tolerance(k,last)
    k==:cl && return .01*max(abs(last),.1)
    k==:cd && return .02*max(abs(last),.001)
    k==:cm && return .002
    k==:cp && return .01
    k==:alpha && return .1
    error("Unknown output")
end
function spread(values,k;window=0)
    ref=last(values)
    limit=tolerance(k,ref)
    span=maximum(values)-minimum(values)
    shift=window==0 ? nothing : abs(sum(values[1:window])-sum(values[window+1:2window]))/window
    (;span,shift,limit,stable=span<=limit && (isnothing(shift)||shift<=limit))
end
function diagnostics(r)
    finite(r.mass) && abs(r.mass)<=.001 && finite(r.cl) && finite(r.cd) && r.cd>0 &&
        length(r.six)==6 && all(x->finite(x)&&x>=0,r.six)
end
function history(rows,final;steps,native,every=2)
    fail(reason)=(;qualified=false,reason,checks=Dict(),missing=CHANNELS)
    native===true || return fail("Native load convergence missing")
    steps isa Integer && 0<steps<=10^7 && every in (1,2) || return fail("Invalid cadence")
    expected=unique([1;every:every:steps;steps])
    length(rows)>=40 && [r.step for r in rows]==expected || return fail("Short or discontinuous history")
    tail=rows[end-39:end]
    diagnostics(final) && all(diagnostics,tail) || return fail("Mass, loads or residuals outside limits")
    missing=Symbol[]
    checks=Dict{Symbol,Any}()
    for k in CHANNELS
        xs=[get(r,k,nothing) for r in tail]
        push!(xs,get(final,k,nothing))
        if all(isnothing,xs)
            push!(missing,k)
        else
            all(finite,xs) || return fail("Incomplete $k history")
            checks[k]=spread(xs,k;window=20)
        end
    end
    qualified=all(v.stable for v in values(checks))
    (;qualified,reason=qualified ? "Stable recorded outputs" : "Output drift",checks,missing)
end

cltol(t)=min(5e-5,abs(t)*.001)
function native(f,p,seed)
    JX.solve_coupled_case_viscal_cl(f,p.target;reynolds=p.re,xtr_top=p.trip,xtr_bot=p.trip,
        ncrit=9.,mach=0.,cl_tol=cltol(p.target),alpha_guess=seed)
end
# The section held at an angle. With `start` the solver continues from that solution.
at_angle(f,p,angle,start)=JX.solve_coupled_case_viscal(f,angle;reynolds=p.re,xtr_top=p.trip,xtr_bot=p.trip,
    ncrit=9.,mach=0.,continuation_seed=start)
function trace(r)
    v=r.provenance
    (;status=string(v.status),selection=string(v.selection),iterations=v.iterations,
        residual=finite(v.selected_residual) ? v.selected_residual : nothing,
        converged=v.converged,message=something(v.failure_message,""))
end
function validate_state(r,p)
    check(!startswith(string(r.provenance.selection),"rejected") &&
        r.provenance.status ∉ (:unverified_branch,:implausible_state),"Rejected native state")
    check(all(finite,(r.cl,r.cd,r.cm_c4,r.top_xtr,r.bot_xtr,r.alpha_deg,r.reynolds,r.provenance.selected_residual)) &&
          r.cd>0 && r.provenance.selected_residual>=0 && isapprox(p.re,r.reynolds;rtol=1e-8) && r.ncrit==9. &&
          0<=r.top_xtr<=1 && 0<=r.bot_xtr<=1,
          "Invalid loads, transition, residual or operating point")
    upper=surface(r.upper)
    lower=surface(r.lower)
    check(all(s->length(s.x)>=3 && minimum(s.x)<.2 && maximum(s.x)>.8,(upper,lower)),"Incomplete surface coverage")
    upper,lower
end
function solution(r,p;angle=nothing)
    check(r.provenance.converged===true,"Native solver did not converge")
    upper,lower=validate_state(r,p)
    if isnothing(angle)
        check(abs(r.cl-p.target)<=cltol(p.target),"Missed requested lift")
    else
        check(abs(r.alpha_deg-angle)<=1e-8,"Missed requested angle")
    end
    side=minimum(upper.cp)<=minimum(lower.cp) ? "Upper" : "Lower"
    face=side=="Upper" ? upper : lower
    cp,i=findmin(face.cp)
    (;cl=r.cl,cd=r.cd,cm=r.cm_c4,alpha=r.alpha_deg,top=r.top_xtr,bottom=r.bot_xtr,
        side,cp,x=face.x[i],upper,lower)
end
function decision(r,p)
    if p.water
        margin=p.shallow+r.cp
        return margin>p.band ? "Clear" : margin < -p.band ? "Below band" : "Sensitive"
    end
    min(r.top,r.bottom)>=p.minx ? "Clear" : "Early transition"
end
signed(d)=(d<0 ? "-" : "+")*string(round(abs(d);digits=3))*"°"
# The change of angle that a hydrofoil must stand (waves, steering): the pressure at the required angle less and plus
# p.change, at the same speed. Each end starts by itself, and once more from the required point if it fails.
function angle_ends(f,p,angle,start,fixed)
    map((-p.change,p.change)) do d
        why=""
        for from in (nothing,start)
            v=try
                solution(Base.invokelatest(fixed,f,p,angle+d,from),p;angle=angle+d)
            catch e
                e isa InterruptException && rethrow()
                why=error_text(e)
                continue
            end
            return (;change=d,ok=true,v.alpha,v.cl,v.cd,v.cp,v.side,v.x,margin=p.shallow+v.cp,reason=decision(v,p))
        end
        (;change=d,ok=false,margin=nothing,reason="No solution",detail=why)
    end
end
# How far the angle can move before the margin falls to the allowance: a straight line between the required point and
# the end. The lowest pressure falls faster and faster with the angle, so the line errs on the short side.
function angle_room(margin,e,band)
    margin<=band && return 0.
    e.ok || return nothing
    e.margin>band ? abs(e.change) : abs(e.change)*(margin-band)/(margin-e.margin)
end
error_text(e)=e isa ArgumentError ? e.msg : "Calculation failed ($(nameof(typeof(e))))"
function analyse(f,p,mode;solver=native,fixed=at_angle,initial=nothing)
    attempts=NamedTuple[]
    failed(reason)=(;p...,ok=false,quality="Invalid",reason,attempts,eligible=false)
    check(mode in ("Explore","Design","Verify"),"Invalid analysis mode")
    offsets=mode=="Explore" ? [0.] : mode=="Design" ? [0.,.5] : [0.,.5,-.5]
    accepted=NamedTuple[]
    start=nothing
    try
        check(all(finite,(p.target,p.re,p.trip,p.shallow,p.band,p.minx)) && p.target>0 && p.re>0 &&
            0<p.trip<=1 && p.band>=0 && 0<=p.minx<=1,"Invalid operating inputs")
        a=isnothing(initial) ? JX.solve_inviscid_case_cl(f,p.target;mach=0.).alpha_deg : initial
        check(finite(a),"Invalid initial angle")
        for d in offsets
            seed=a+d
            push!(attempts,(;seed,retry=d==1.))
            check(count(t->t.seed==seed,attempts)==1,"Repeated start")
            # One compiled native call is shared by the water and air forms.
            r=Base.invokelatest(solver,f,p,seed)
            attempts[end]=merge(last(attempts),trace(r))
            if !r.provenance.converged
                validate_state(r,p)
                check(r.provenance.status==:cl_not_reached,"No eligible load recovery")
                1. in offsets && return failed("Native convergence failed twice")
                push!(offsets,1.)
                continue
            end
            v=solution(r,p)
            push!(accepted,v)
            length(accepted)==1 && (start=r)
            attempts[end]=merge(last(attempts),(;cl=v.cl,cd=v.cd,cm=v.cm,cp=v.cp,alpha=v.alpha,
                top=v.top,bottom=v.bottom,decision=decision(v,p)))
        end
    catch e
        e isa InterruptException && rethrow()
        return failed(error_text(e))
    end
    recovered=1. in offsets
    length(accepted)==length(offsets)-recovered || return failed("Missing repeat")
    r=first(accepted)
    tests=Dict(k=>spread([getproperty(v,k) for v in accepted],k) for k in CHANNELS)
    stable=all(t.stable for t in values(tests))
    flags=unique([decision(v,p) for v in accepted])
    plateau=any(t->occursin("plateau",lowercase(t.selection*" "*t.status)),filter(t->t.converged,attempts))
    reason=plateau ? "Native plateau" : !stable ? "Starting angles disagree" : length(flags)>1 ?
        "Decision changes with start" : first(flags)
    worstcd=maximum(v.cd for v in accepted)
    minimumcp=minimum(v.cp for v in accepted)
    margin=p.water ? p.shallow+minimumcp : nothing
    ends=p.water && get(p,:change,0.)>0 ? angle_ends(f,p,r.alpha,start,fixed) : ()
    room=isempty(ends) ? nothing : map(e->angle_room(margin,e,p.band),ends)
    beyond=filter(e->e.reason!="Clear",collect(ends))
    if reason=="Clear" && !isempty(beyond)
        reason=join((e.reason*" at "*signed(e.change) for e in beyond),", ")
    end
    eligible=reason=="Clear"
    unsure=any(e->e.reason in ("Sensitive","No solution"),beyond)
    quality=plateau || !stable || length(flags)>1 || first(flags)=="Sensitive" || unsure ? "Uncertain" : "Indicative"
    (;p...,r...,ok=true,reason,quality,eligible,attempts,tests,recovered,
        evidence=!stable ? "Drift" : recovered ? "Recovered" : length(accepted)==1 ? "Single start" : "Repeatable",
        worstcd,drag=worstcd*p.q*p.c,steadymargin=margin,ends,room,
        margin=isempty(ends) ? margin : all(e->e.ok,ends) ? min(margin,minimum(e.margin for e in ends)) : nothing,
        nominal=p.water ? p.sigma+minimumcp : nothing)
end
