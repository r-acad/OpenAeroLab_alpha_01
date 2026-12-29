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
# The section held at an angle. `start`: a solution nearby, with which the solver checks its answer.
at_angle(f,p,angle,start)=JX.solve_coupled_case_viscal(f,angle;reynolds=p.re,xtr_top=p.trip,xtr_bot=p.trip,
    ncrit=9.,mach=0.,continuation_seed=start)
# The same angle with half as many panels again, closer together at the trailing edge. Where the wall closes steeply the
# layer separates locally, and the lift then follows the panels: 2.5 to 40 % on hydrofoil sections with a cambered tail,
# rarely 1 % on NACA sections. A strong suction peak at the nose moves too, by up to 0.14 in Cp (26 December 2026).
const PANELS=(npan=240,cterat=.6)
finer(f,p,angle)=JX.solve_coupled_case_viscal(JX.repanel_airfoil(f;PANELS...),angle;reynolds=p.re,
    xtr_top=p.trip,xtr_bot=p.trip,ncrit=9.,mach=0.,repanel=false)
const PANEL_LIMIT=.02
function panel_check(f,p,angle,finer)
    try
        r=Base.invokelatest(finer,f,p,angle)
        plateaued(trace(r)) ? nothing : solution(r,p;angle)
    catch e
        e isa InterruptException && rethrow()
        nothing
    end
end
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
plateaued(t)=occursin("plateau",lowercase(t.selection*" "*t.status))
# One angle beside the required one. The solver starts by itself, and once more from the required point if that fails.
function angle_point(f,p,angle,change,start,fixed,tick)
    tries=NamedTuple[]
    for (from,name) in ((nothing,"Own"),(start,"Required point"))
        tick()
        push!(tries,(;start=name))
        v=try
            r=Base.invokelatest(fixed,f,p,angle+change,from)
            tries[end]=merge(last(tries),trace(r))
            solution(r,p;angle=angle+change)
        catch e
            e isa InterruptException && rethrow()
            tries[end]=merge(last(tries),(;error=error_text(e)))
            continue
        end
        refused=plateaued(last(tries))
        return (;change,solved=true,v.alpha,v.cl,v.cd,v.cp,v.side,v.x,margin=refused ? nothing : p.shallow+v.cp,
            reason=refused ? "Native plateau" : decision(v,p),tries)
    end
    (;change,solved=false,margin=nothing,reason="No solution",tries)
end
# The change of angle that a hydrofoil must stand (waves, steering), at the same speed: from the required angle out to
# p.change on one side, in steps of at most half a degree, so that a limit passed on the way is not missed. Past the
# maximum lift the suction peak collapses and the pressure alone looks safe: the lift must follow the angle, with a
# fifth of the slope of a thin section at least (the least slope that JXfoil's search for the angle accepts). Where the
# stagnation point passes a trip the lift steps back a little and rises again: a smaller step is judged over half a degree.
const ANGLE_STEP=.5
const LEAST_SLOPE=.2*2pi*deg2rad(1.)
function angle_side(f,p,r,start,fixed,side,tick)
    n=ceil(Int,p.change/ANGLE_STEP-1e-9)
    points=NamedTuple[]
    lift=r.cl
    for i in 1:n
        e=angle_point(f,p,r.alpha,side*p.change*i/n,start,fixed,tick)
        if !isnothing(e.margin) && side*(e.cl-lift)<LEAST_SLOPE*p.change/n
            far=p.change/n>=ANGLE_STEP-1e-9 ? e :
                angle_point(f,p,r.alpha,side*(p.change*(i-1)/n+ANGLE_STEP),start,fixed,tick)
            if isnothing(far.margin) || side*(far.cl-lift)<LEAST_SLOPE*abs(far.change-side*p.change*(i-1)/n)
                e=merge(e,(;margin=nothing,reason="Stalled"))
            end
        end
        push!(points,e)
        isnothing(e.margin) && break
        lift=e.cl
    end
    points
end
# How far the angle can move on one side before the margin falls to the allowance, on straight lines between the angles
# solved. `least` says that no limit was met: the room is at least this.
function angle_room(margin,points,band)
    at=0.
    margin<=band && return (;angle=at,least=false)
    for e in points
        isnothing(e.margin) && break
        to=abs(e.change)
        e.margin<=band && return (;angle=at+(to-at)*(margin-band)/(margin-e.margin),least=false)
        at,margin=to,e.margin
    end
    (;angle=at,least=true)
end
error_text(e)=e isa ArgumentError ? e.msg : "Calculation failed ($(nameof(typeof(e))))"
function analyse(f,p,mode;solver=native,fixed=at_angle,panels=finer,initial=nothing,tick=()->nothing)
    attempts=NamedTuple[]
    failed(reason)=(;p...,ok=false,quality="Invalid",reason,attempts,eligible=false)
    check(mode in ("Explore","Design","Verify"),"Invalid analysis mode")
    offsets=mode=="Explore" ? [0.] : mode=="Design" ? [0.,.5] : [0.,.5,-.5]
    accepted=NamedTuple[]
    start=nothing
    stopping=false                     # a stop is not a failed point
    try
        check(all(finite,(p.target,p.re,p.trip,p.shallow,p.band,p.minx)) && p.target>0 && p.re>0 &&
            0<p.trip<=1 && p.band>=0 && 0<=p.minx<=1,"Invalid operating inputs")
        a=isnothing(initial) ? JX.solve_inviscid_case_cl(f,p.target;mach=0.).alpha_deg : initial
        check(finite(a),"Invalid initial angle")
        for d in offsets
            seed=a+d
            push!(attempts,(;seed,retry=d==1.))
            check(count(t->t.seed==seed,attempts)==1,"Repeated start")
            stopping=true; tick(); stopping=false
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
        (stopping || e isa InterruptException) && rethrow()
        return failed(error_text(e))
    end
    recovered=1. in offsets
    length(accepted)==length(offsets)-recovered || return failed("Missing repeat")
    r=first(accepted)
    tests=Dict(k=>spread([getproperty(v,k) for v in accepted],k) for k in CHANNELS)
    stable=all(t.stable for t in values(tests))
    flags=unique([decision(v,p) for v in accepted])
    plateau=any(plateaued,filter(t->t.converged,attempts))
    reason=plateau ? "Native plateau" : !stable ? "Starting angles disagree" : length(flags)>1 ?
        "Decision changes with start" : first(flags)
    worstcd=maximum(v.cd for v in accepted)
    minimumcp=minimum(v.cp for v in accepted)
    margin=p.water ? p.shallow+minimumcp : nothing
    sides=p.water && get(p,:change,0.)>0 ? [angle_side(f,p,r,start,fixed,s,tick) for s in (-1,1)] : Vector{NamedTuple}[]
    room=isempty(sides) ? nothing : [angle_room(margin,s,p.band) for s in sides]
    angles=isempty(sides) ? NamedTuple[] : [reverse(sides[1]);sides[2]]
    # On each side the first angle below the limit is named, else the first one that is not clear.
    fault(s)=(i=findfirst(e->e.reason=="Below band",s); isnothing(i) && (i=findfirst(e->e.reason!="Clear",s)); i)
    faults=[s[fault(s)] for s in sides if !isnothing(fault(s))]
    if reason=="Clear" && !isempty(faults)
        reason=join((e.reason*" at "*signed(e.change) for e in faults),", ")
    end
    # With finer panels: the required angle, and on each side the angle with the lowest margin if that is lower still.
    checked=Any[r]
    for s in sides
        known=[e for e in s if !isnothing(e.margin)]
        isempty(known) && continue
        e=argmin(e->e.margin,known)
        e.margin<margin && push!(checked,e)
    end
    fine=Any[(tick();panel_check(f,p,v.alpha,panels)) for v in checked]
    moved=[(w.cl-v.cl)/max(abs(v.cl),.1) for (v,w) in zip(checked,fine) if !isnothing(w)]
    lost=any(isnothing,fine)
    panel=lost ? nothing : argmax(abs,moved)
    loose=any(m->abs(m)>PANEL_LIMIT,moved)
    panelmargin=nothing
    if p.water && !all(isnothing,fine)
        panelmargin=p.shallow+minimum(v.cp for v in fine if !isnothing(v))
        lost && panelmargin>=-p.band && (panelmargin=nothing)      # unknown, unless it already fails
    end
    doubt=!isnothing(panelmargin) && panelmargin < -p.band ? "Below band with finer panels" :
        lost ? "No solution with finer panels" : loose ? "Lift depends on the panels" :
        !isnothing(panelmargin) && panelmargin<=p.band ? "Sensitive with finer panels" : ""
    if reason=="Clear" && !isempty(doubt)
        reason=doubt
    end
    eligible=reason=="Clear"
    differs=p.water && any(!isnothing(w) && decision(v,p)!=decision(w,p) for (v,w) in zip(checked,fine))
    unsure=lost || loose || differs || any(e->e.reason!="Below band",faults)
    # An angle without a margin leaves the lowest one unknown, unless a known margin already fails.
    lowest=isempty(angles) ? margin : minimum(e.margin for e in angles if !isnothing(e.margin);init=margin)
    if !isempty(angles) && lowest>p.band && any(e->isnothing(e.margin),angles)
        lowest=nothing
    end
    quality=plateau || !stable || length(flags)>1 || first(flags)=="Sensitive" || unsure ? "Uncertain" : "Indicative"
    (;p...,r...,ok=true,reason,quality,eligible,attempts,tests,recovered,
        evidence=!stable ? "Drift" : recovered ? "Recovered" : length(accepted)==1 ? "Single start" : "Repeatable",
        worstcd,drag=worstcd*p.q*p.c,steadymargin=margin,margin=lowest,angles,room,panel,panelmargin,
        nominal=p.water ? p.sigma+minimumcp : nothing)
end
