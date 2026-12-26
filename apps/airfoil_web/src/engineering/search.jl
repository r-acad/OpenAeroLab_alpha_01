# Geometry factors are relative to the supplied contour.
const PRESET=merge(EXAMPLE,(;section="naca",kind="Water",mode="Explore",cl=.5,dc=.15,
    minx=0.,minth=0.,minrad=0.,manufacture=0.,sizechange=0.,camber=0.,flaprange=0.))
function inputs(o)
    function num(k,a,b)
        v=get(o,k,nothing)
        check(finite(v) && a<=v<=b,"Enter $k from $a to $b.")
        Float64(v)
    end
    kind=get(o,:kind,"")
    mode=get(o,:mode,"")
    check(kind in ("Water","Air","Laminar") && mode in ("Explore","Design","Verify"),"Choose fluid and mode")
    raw=merge(PRESET,(;section=get(o,:section,""),naca=get(o,:naca,""),dat=get(o,:dat,""),
        chord=num(:chord,1,20000),flap=num(:flap,-12,12),trip=num(:trip,.001,1)))
    check(raw.section in KEYS,"Select an available section.")
    if startswith(raw.section,"p")
        check(get(o,:librarySHA,LIBSHA)==LIBSHA,"The saved section library differs. Select the outline again.")
    end
    water=kind=="Water"
    if water
        raw=merge(raw,settings(o))
    else
        settings(raw)
        raw=merge(raw,(;speed=num(:speed,.5,70),variation=0.,cl=num(:cl,.01,2.5),dc=num(:dc,0,1.2),
            minx=num(:minx,0,1),rho=num(:rho,.2,2),nu=num(:nu,5,100),band=0.))
        check(raw.cl>raw.dc && raw.cl+raw.dc<=2.5,"Keep all lift coefficients above zero and at most 2.5.")
        check(kind!="Laminar" || raw.trip==1.,"Choose 1 for natural transition.")
        check(raw.minx<=raw.trip,"Minimum transition location exceeds trip position.")
    end
    x=merge(raw,(;kind,mode,minth=num(:minth,0,45),minrad=num(:minrad,0,10),
        manufacture=num(:manufacture,0,10),sizechange=num(:sizechange,0,20),
        camber=num(:camber,0,50),flaprange=num(:flaprange,0,6)))
    check(abs(x.flap)+x.flaprange<=12,"Keep flap angles within ±12°.")
    check(x.section in ("dat","naca") || x.flaprange==0,"This section already includes the flap.")
    x
end
triplet(a,d)=d==0 ? [a] : [a,a-d,a+d]
speeds(x)=sort(triplet(x.speed,x.variation))
function conditions(x)
    if x.kind=="Water"
        return [merge(loads_at(x,s),(;water=true,trip=x.trip,band=x.band,minx=0.,change=x.anglechange)) for s in speeds(x)]
    end
    c=x.chord/1000
    v=x.speed
    [(;water=false,trip=x.trip,band=0.,minx=x.minx,c,v,target,q=.5*x.rho*v^2,
        re=v*c/(x.nu*1e-6),shallow=0.,sigma=0.) for target in sort(triplet(x.cl,x.dc))]
end
variants(x)=vec([(;thick,camber,flap) for thick in triplet(100.,x.sizechange),
    camber in triplet(100.,x.camber),flap in triplet(x.flap,x.flaprange)])
function curve_source(x)
    if startswith(x.section,"p")
        pt=only(filter(r->"p$(r.id)"==x.section,SECTIONS))
        data=JSON3.read(PACK.curves[pt.id])
        p=Int(data.degree)
        knots=collect(Float64,data.knots)
        ctrl=reduce(vcat,[permutedims(collect(Float64,q)) for q in data.control_points])
        check(p==4 && size(ctrl,2)==2 && length(knots)==size(ctrl,1)+p+1 &&
            issorted(knots) && all(==(1.),data.weights),"Unsupported original curve")
        return AirfoilNurbs.NurbsCurve(p,knots,ctrl,"Library_"*x.section)
    end
    if x.section=="dat" && x.dat isa AbstractString && startswith(strip(x.dat),"{")
        check(sizeof(x.dat)<=240000,"Definition must be under 240 kB")
        obj=try JSON3.read(x.dat,Dict{String,Any}) catch; throw(ArgumentError("Invalid NURBS JSON")) end
        curve=AirfoilNurbs.definition(obj)
        return first(AirfoilNurbs.normalised(curve))
    end
    nothing
end
function source(x)
    if x.section=="dat"
        u=curve_source(x)
        if !isnothing(u)
            a,b=AirfoilNurbs.outline(u;n=80)
            # Use the same sharp-edge convention as the Lab STEP writer.
            if AirfoilNurbs.te_gap(u)<=1e-9
                a[1]=a[end]=(u.P[1,1]+u.P[end,1])/2
                b[1]=b[end]=(u.P[1,2]+u.P[end,2])/2
            end
            AirfoilJXBackend._validate_dat_contour(a,b)
            check(JX._signed_area(a,b)>1e-10,"NURBS definitions must start at the lower trailing edge and run around the nose to the upper side.")
            check(all(isfinite,a) && all(isfinite,b) && min(a[1],a[end])>=.95,"Check trailing edge and coordinates")
            return (;f=JX.Airfoil(u.name,a,b),name="Lab · "*u.name)
        end
    end
    geometry(merge(x,(flap=0.,)),x)
end
original(x,v)=v.thick==100 && v.camber==100 && v.flap==0 &&
    (startswith(x.section,"p") || (x.section=="dat" && startswith(strip(x.dat),"{")))
function shape(f,v,err)
    tf=v.thick/100*(1+err/100)
    z=tf==1 && v.camber==100 ? f : JX.scale_thickness_camber(f;tfac=tf,cfac=v.camber/100)
    if v.flap!=0
        z=JX.deflect_flap(z,.75,v.flap;arc=:xfoil,yhinge=.5,close=:intersect)
    end
    AirfoilJXBackend._validate_dat_contour(z.x,z.y)
    m=JX.geometry_parameters(z)
    tc=100abs(m.thickness)/m.chord
    rad=100abs(m.le_radius)/m.chord
    check(all(finite,(tc,rad,m.chord)) && m.chord>0 && 0<tc<60,"Invalid geometry")
    profile=(;x=z.x,y=z.y)
    (;foil=z,profile,tc,rad,id=bytes2hex(sha256(JSON3.write(profile))))
end
function candidate(f,x,v,tick,solve)
    rows=NamedTuple[]
    shapes=NamedTuple[]
    blocked=String[]
    profile=nothing
    for err in triplet(0.,x.manufacture)
        tick()
        s=try
            shape(f,v,err)
        catch e
            e isa InterruptException && rethrow()
            push!(blocked,error_text(e))
            continue
        end
        err==0 && (profile=s.profile)
        push!(shapes,(;err,s.tc,s.rad,s.id))
        s.tc<x.minth && push!(blocked,"Too thin")
        s.rad<x.minrad && push!(blocked,"Nose radius too small")
    end
    if isempty(blocked)
        for g in shapes
            s=shape(f,v,g.err)
            for p in conditions(x)
                tick()
                # Specialize the expensive solver once, independently of form and callback types.
                r=Base.invokelatest(solve,s.foil,p,x.mode;tick)
                push!(rows,merge(r,(;err=g.err,id=g.id)))
            end
        end
    end
    complete=isempty(blocked) && length(rows)==length(conditions(x))*length(triplet(0.,x.manufacture)) && all(r->r.ok,rows)
    eligible=complete && all(r->r.eligible,rows)
    quality=!complete ? "Invalid" : any(r->r.quality=="Uncertain",rows) ? "Uncertain" : "Indicative"
    reasons=unique(vcat(blocked,[r.reason for r in rows if !r.eligible]))
    reason=isempty(reasons) ? "Clears samples" : join(reasons,", ")
    worst=complete ? maximum(r.drag for r in rows) : nothing
    # A point without a margin leaves the lowest one unknown, unless a known margin already fails.
    known=x.kind=="Water" ? [r.margin for r in rows if r.ok && !isnothing(r.margin)] : Float64[]
    clearance=isempty(known) || (length(known)<length(rows) || !complete) && minimum(known)>x.band ? nothing : minimum(known)
    (;v...,shapes,profile,rows,complete,eligible,quality,reason,worst,clearance,smooth=original(x,v))
end
function rank(candidates)
    best=minimum((r.worst for r in candidates if r.eligible);init=Inf)
    [merge(r,(;group=!r.eligible ? "Excluded" : r.worst<=1.02best ? "Shortlist" : "Eligible",
        penalty=r.eligible ? 100(r.worst/best-1) : nothing)) for r in candidates]
end
function design(o;tick=()->nothing,solve=analyse)
    x=inputs(o)
    g=source(x)
    candidates=rank([candidate(g.f,x,v,tick,solve) for v in variants(x)])
    (;schema=1,library=startswith(x.section,"p") ? LIBSHA : "",name=g.name,method="JXfoil, M=0, Ncrit 9, matched positive lift",
        settings=merge(x,(;librarySHA=startswith(x.section,"p") ? LIBSHA : "")),candidates)
end
function export_shape(o,i,format)
    x=inputs(o)
    check(i isa Integer && !(i isa Bool) && 1<=i<=length(variants(x)),"Select a design")
    g=source(x)
    v=variants(x)[i]
    s=shape(g.f,v,0.)
    a,b=s.profile.x,s.profile.y
    if format=="dat"
        return "AirfoilLab "*s.id[1:12]*"\n"*join((@sprintf("%.17g %.17g\n",u,v) for (u,v) in zip(a,b)))
    end
    if original(x,v)
        u=curve_source(x)
        if format=="nurbs.json"
            if AirfoilNurbs.ncp(u)>AirfoilNurbs.MAX_CONTROL_POINTS
                editable,distance=AirfoilNurbs.refit(u;ncp=41)
                result=AirfoilNurbs.definition_dict(editable)
                result["name"]*="_FIT"
                result["studio_fit"]=Dict("source"=>s.id,"max_sample_distance_chords"=>distance,
                    "note"=>"Approximate editable copy. Analyse again before use.")
                return JSON3.write(result)
            end
            return JSON3.write(AirfoilNurbs.definition_dict(u))
        end
        format=="step" && return AirfoilNurbsExport.step_text(u;chord_mm=x.chord)
    end
    check(format=="step","Choose an available geometry format")
    # Piecewise-linear degree 1 preserves each nominal vertex. Use reference chord units.
    n=length(a)
    curve=AirfoilNurbs.NurbsCurve(1,[0.;range(0.,1.;length=n);1.],reverse(hcat(a,b);dims=1),"Section")
    AirfoilNurbsExport.step_text(curve;chord_mm=x.chord)
end
