# Point-level interpretation. Native convergence and measured agreement are separate.
module SectionAssessment
import ..SectionFidelity, ..PressureMetrics, ..AirfoilReferenceData, ..SectionDesign
const F=SectionFidelity
const P=PressureMetrics
const R=AirfoilReferenceData
const NUMERICAL=Dict(
    "jxfoil"=>"Use attached-flow trends. Check transition and viscous station coverage before comparing suction peaks.",
    "xfoil"=>"Compare attached-flow trends at the same transition settings. Check the polar near separation.",
    "lowspeed"=>"Verify drag at the required lift. Near stall, check both mesh and angle sequence.",
    "transonic"=>"Check shock position and upper suction on a finer mesh before ranking drag.",
    "cavitation"=>"Use physical-time averages for water. Inspect cavity development, time-step sensitivity and the channel geometry.")
dict(x)=x isa AbstractDict ? x : Dict()
matches(v,x)=F.good(v) && isapprox(v,x;atol=1.e-9,rtol=1.e-10)
success(v)=lowercase(string(v)) in ("ok","completed","converged")
function ladson()
    file=joinpath(R.DATA,"naca0012_ladson.dat")
    rows=NTuple{3,Float64}[]
    isfile(file) || return rows
    active=false
    for line in eachline(file)
        if startswith(line,"zone")
            active && break
            active=occursin("80 grit",line)
        elseif active && !isempty(strip(line))
            push!(rows,Tuple(parse.(Float64,split(line))))
        end
    end
    rows
end
const LADSON=ladson()

function qualify(p,d,backend,flags)
    proof=dict(get(p,"provenance",nothing))
    stat=dict(get(d,"time_statistics",nothing))
    time=get(d,"time_mode","")=="physical" || startswith(string(get(d,"clock","")),"physical time") ||
        get(d,"physical_time",false)===true
    cl,cd=time ? (get(stat,"cl_mean",nothing),get(stat,"cd_mean",nothing)) :
        (get(p,"cl",nothing),get(p,"cd",nothing))
    ok=success(get(p,"status","")) && get(p,"converged",true)!==false &&
        get(proof,"converged",true)!==false && isnothing(get(p,"error",nothing)) &&
        all(F.good,(cl,cd,get(p,"alpha_deg",nothing))) && cd>0
    any(x->occursin("plateau",lowercase(string(x))),(get(proof,"status",""),get(proof,"selection",""))) && (ok=false)
    if backend=="jxfoil"
        ok &= get(p,"converged",false)===true && get(proof,"converged",false)===true && success(get(proof,"status",""))
    elseif backend=="lowspeed"
        ok &= get(d,"solver_outcome","")=="STEADY"
        for (k,tol,limit) in (("steady_residual","steady_tol",1e-6),("steady_k","turb_steady_tol",1e-7),("steady_w","turb_steady_tol",1e-7))
            v=get(d,k,nothing)
            t=get(d,tol,nothing)
            if !(F.good(v) && F.good(t) && 0<=v<=t<=limit)
                push!(flags,"Check momentum and turbulence residuals")
                break
            end
        end
        isempty(get(d,"mesh_gate_failures",["missing"])) || push!(flags,"Mesh checks failed or missing")
    elseif backend=="cavitation" && haskey(d,"tunnel_window")
        ok=false
        push!(flags,"Tunnel frame averages require review")
    elseif time
        ok &= get(stat,"physical_mean_eligible",false)===true && F.good(get(stat,"cm_mean",nothing))
        if backend=="cavitation" && get(d,"fluid","water")=="water"
            cavity=dict(get(stat,"cavity",nothing))
            state=get(cavity,"status","missing")
            state in ("within_band","no_vapor") || push!(flags,state=="changing" ?
                "Cavity volume still changing" : state=="conservation" ? "Check phase-volume closure" :
                state=="invalid_inventory" ? "Invalid cavity inventory" : "Cavity history insufficient")
            if get(d,"mesh_blocks",1)==2 || haskey(d,"pair_conservation")
                led=dict(get(d,"pair_conservation",nothing))
                m=get(led,"mass_residual_relative",nothing)
                v=get(led,"species_inventory",nothing)
                change=get(led,"species_change",nothing)
                err=get(led,"species_residual",nothing)
                all(F.good,(v,change,err)) && v>=0 && abs(err)<=max(1e-15,1e-9v) && abs(err)<=1e-6abs(change) ||
                    push!(flags,"Check vapor mass balance")
                get(d,"interface_flux_single_valued",false)===true && F.good(m) && abs(m)<=1e-9 ||
                    push!(flags,"Check interface and mass balance")
            end
        end
    elseif backend in ("cavitation","transonic")
        ok &= get(dict(get(d,"convergence_guard",nothing)),"status","")=="early_stop_eligible"
        if backend=="transonic"
            ok &= get(d,"physical_sanity",false)===true
            if haskey(d,"newton")
                n=dict(d["newton"])
                m=get(n,"final_mass_imbalance",nothing)
                v=get(n,"final_six_over_cold",nothing)
                F.good(m) && abs(m)<=1e-5 || push!(flags,"Mass imbalance or missing check")
                v isa AbstractVector && length(v)>=4 && all(x->F.good(x) && abs(x)<=1e-4,v[1:4]) ||
                    push!(flags,"Check flow residuals before using settled loads")
            end
        end
    end
    if !ok && !haskey(d,"tunnel_window")
        push!(flags,time ? "Physical mean unconfirmed" : "Native result unconfirmed")
    end
    if get(d,"mesh_quality_passed",true)===false || get(dict(get(p,"mesh",nothing)),"quality_passed",true)===false
        push!(flags,"Inspect mesh quality")
    end
    status=get(dict(get(p,"pressure_check",nothing)),"status","missing")
    (time ? status=="snapshot" : status=="consistent") || push!(flags,"Pressure check incomplete or inconsistent")
    get(p,"transition_check","") in ("review","unavailable") && push!(flags,"Check transition")
    get(p,"station_coverage","")=="incomplete" && push!(flags,"Incomplete viscous coverage")
    (;ok,time)
end

function compare!(q,p,case,d,pack)
    b=p["backend"]
    flow=dict(get(case,"flow",nothing))
    a=dict(get(case,"airfoil",nothing))
    angle=p["alpha_deg"]
    re=get(d,"reynolds",get(p,"reynolds",nothing))
    mach=get(d,"mach",get(p,"analysis_mach",get(flow,"mach",nothing)))
    kind=get(a,"kind","")
    flags=q["flags"]
    cp=dict(get(p,"cp",nothing))
    upper=F.curve(get(cp,"upper",nothing))
    lower=F.curve(get(cp,"lower",nothing))
    if b=="transonic" && F.good(mach) && .5<=mach<1 && !isnothing(upper)
        shock=P.crossing(upper,mach)
        q["sonic_crossing"]=shock
        shock.status in ("ambiguous","gap") && push!(flags,"Unresolved sonic crossing")
    end
    isempty(flags) || return
    (haskey(flow,"gurney_height") || get(flow,"cfd_te_thickness",0)!=0 || haskey(p,"gurney")) && return
    taps=nothing
    if b=="transonic" && kind=="rae2822" && matches(re,6.5e6)
        trips=all(k->matches(get(d,k,nothing),.03),("trip_upper","trip_lower"))
        trips && !get(flow,"cfd_fully_turbulent",false) && get(flow,"cfd_transition_model","")!="fully_turbulent" || return
        set=matches(mach,.729) && matches(angle,2.31) ? R.RAE_CASE6_CP :
            matches(mach,.734) && matches(angle,2.79) ? R.RAE_CASE9_CP : nothing
        isnothing(set) && return
        q["reference"]=matches(mach,.729) ? "RAE 2822 Case 6 · 3% trip assumed" : "RAE 2822 Case 9 · corrected conditions"
        taps=Dict(k=>[(v["x"],v["cp"]) for v in rows] for (k,rows) in set)
    elseif b=="lowspeed" || (kind=="naca4" && get(a,"id","")=="0012" && b in ("jxfoil","xfoil"))
        if b=="lowspeed"
            haskey(d,"foil_sha256") && !isnothing(pack) && (d["foil_sha256"]==pack.geometry || d["foil_sha256"]==get(pack,:imported,nothing)) && d["foil_sha256"] isa AbstractString && matches(mach,0.) || return
        elseif haskey(p,"paired_geometry_sha256") || !(matches(mach,0.) || matches(mach,.15))
            return
        end
        if matches(re,6e6)
            haskey(d,"laminar_nose") && return      # measured with grit strips: no reference for a laminar layer
            lift=P.sample([(x,l) for (x,l,_) in LADSON],angle;gap=Inf)
            drag=P.sample([(x,v) for (x,_,v) in LADSON],angle;gap=Inf)
            isnothing(lift) && return
            q["reference"]="Ladson 80 grit · approximate geometry, Mach or transition"
            q["lift_delta"]=p["cl"]-lift
            q["drag_pct"]=100*(p["cd"]/drag-1)
            abs(q["lift_delta"])>.05 && push!(flags,"Lift differs by more than 0.05")
            abs(q["drag_pct"])>10 && push!(flags,"Drag differs by more than 10%")
        elseif b=="lowspeed" && matches(re,2.88e6) && matches(angle,10)
            q["reference"]="Gregory & O’Reilly · approximate upper surface only"
            taps=Dict("upper"=>[(v.x,v.measured) for v in pack.fresh.pressure.rows])
        end
    end
    if !isnothing(taps)
        res=P.compare(Dict("upper"=>upper,"lower"=>lower),taps;mach=b=="transonic" ? mach : nothing)
        append!(flags,P.warnings(res;gas=b=="transonic"))
        q["pressure"]=res
    end
end

function annotate!(p,case;pack=SectionDesign.EVIDENCE)
    b=p["backend"]
    haskey(NUMERICAL,b) || return p
    d=dict(get(p,"diagnostics",nothing))
    flags=String[]
    q=Dict{String,Any}("guide"=>NUMERICAL[b],"flags"=>flags,"reference"=>nothing)
    try
        x=qualify(p,d,b,flags)
        q["numerical"]=x.ok && isempty(flags)
        q["physical_mean"]=x.time
        if q["numerical"] && !x.time
            compare!(q,p,case,d,pack)
        end
    catch err
        err isa InterruptException && rethrow()
        @warn "Point comparison unavailable" exception=err
        q=Dict{String,Any}("guide"=>NUMERICAL[b],"flags"=>["Comparison unavailable"],"reference"=>nothing)
    end
    q["decision"]=!isempty(q["flags"]) ? "review" : isnothing(q["reference"]) ? "screen" : "compared"
    p["operating_check"]=q
    p
end
end
