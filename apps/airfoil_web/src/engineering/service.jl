# Local JSON endpoints. Never accept a file path, a solver command or executable input.
function catalog()
    common=(;preset=PRESET,library=SECTIONS,librarySHA=LIBSHA,evidence=EVIDENCE)
    isnothing(PACK) && return merge(common,(;points=(),title="",airCheck=nothing,aero=nothing))
    merge(common,(;PACK.title,PACK.points,PACK.airCheck,PACK.aero))
end
function compare_transonic(keys)
    check(keys isa AbstractVector && !isempty(keys) && length(unique(keys))==length(keys),"Select distinct stored conditions")
    check(!isnothing(PACK),"No stored comparisons are available.")
    rows=filter(r->r.key in keys,PACK.aero.pairs)
    check(length(rows)==length(keys),"Unknown Mach or lift request")
    all(r->r.eligible,rows) || return (;ok=false,verdict="Unresolved · missing stable loads in this range")
    stock=maximum(r.stock.cd for r in rows)
    opt=maximum(r.opt.cd for r in rows)
    verdict=max(stock,opt)<=min(stock,opt)*1.02 ? "Within 2% · practical tie" :
        opt<stock ? "Lower worst drag · optimized" : "Lower worst drag · stock"
    (;ok=true,stock,opt,verdict)
end

const ACTIVE=Ref("")
const STOP=Threads.Atomic{Bool}(false)
const STEPS=Threads.Atomic{Int}(0)
const GATE=ReentrantLock()
function report(id,cancel=false)
    lock(GATE) do
        running=!isempty(ACTIVE[]) && ACTIVE[]==id
        running && cancel && (STOP[]=true)
        (;running,done=STEPS[],cancelled=running && STOP[])
    end
end
function calculate(obj)
    id=get(obj,:id,nothing)
    check(id isa AbstractString && occursin(r"^[A-Za-z0-9-]{12,80}$",id),"Invalid request identifier.")
    inputs(obj)
    lock(GATE) do
        isempty(ACTIVE[]) || throw(ArgumentError("Another design search is running. Wait for it to finish."))
        STOP[]=false
        STEPS[]=0
        ACTIVE[]=id
    end
    function tick()
        yield()
        STOP[] && throw(ArgumentError("Search stopped. No partial ranking issued."))
        Threads.atomic_add!(STEPS,1)
    end
    try
        result=Base.invokelatest(design,obj;tick)
        tick()
        result
    finally
        lock(GATE) do
            ACTIVE[]=""
        end
    end
end
function evaluate(route,obj)
    route=="solve" && return calculate(obj)
    route=="transonic" && return compare_transonic(get(obj,:keys,nothing))
    if route=="preview"
        x=inputs(obj)
        g=source(x)
        v=first(variants(x))
        points=conditions(x)
        flap=v.flap+first(points).flap
        s=shape(g.f,merge(v,(;flap)),0.)
        # What each sailing condition asks of the section, before any flow is solved.
        demand=x.kind=="Water" ? [(;p.case,p.kn,p.lift,p.target,p.re,limit=p.band-p.shallow) for p in points] : ()
        return (;s.profile,s.tc,s.rad,s.id,flap,demand)
    end
    if route=="export"
        return (;file=export_shape(obj,get(obj,:index,nothing),get(obj,:format,nothing),get(obj,:case,1)))
    end
    throw(ArgumentError("Unknown design request."))
end
function response(code,obj)
    HTTP.Response(code,["Content-Type"=>"application/json; charset=utf-8","Cache-Control"=>"no-store",
        "X-Content-Type-Options"=>"nosniff","Cross-Origin-Resource-Policy"=>"same-origin"],JSON3.write(obj))
end
function handle(req,route)
    host=HTTP.header(req,"Host")
    allowed=occursin(r"^(127\.0\.0\.1|localhost|\[::1\])(:[0-9]{1,5})?$",host)
    req.method=="POST" && allowed && HTTP.header(req,"Origin")=="http://"*host &&
        HTTP.header(req,"X-Airfoil-Design")=="1" || return response(403,(error="Use the local Airfoil Lab page.",))
    HTTP.header(req,"Content-Type")=="application/json" || return response(415,(error="Expected JSON.",))
    length(req.body)<=600000 || return response(413,(error="Design input too large.",))
    obj=try JSON3.read(req.body) catch; nothing end
    obj isa JSON3.Object || return response(400,(error="Invalid design request.",))
    route=="catalog" && return response(200,catalog())
    route in ("progress","cancel") && return response(200,report(get(obj,:id,""),route=="cancel"))
    route in ("solve","preview","export","transonic") || return response(404,(error="Unknown design request.",))
    work=Threads.@spawn try
        Base.invokelatest(evaluate,route,obj)
    catch e
        e isa InterruptException && rethrow()
        e isa ArgumentError || @error "Section design failed" exception=(e,catch_backtrace())
        e
    end
    result=fetch(work)
    result isa ArgumentError && return response(400,(error=first(string(result.msg),300),))
    result isa Exception && return response(500,(error="Design calculation failed. Check section, limits and flow.",))
    response(200,result)
end
