using SHA, TOML, Statistics, JSON3
const base=@__DIR__
const priv=realpath(joinpath(base,"../.."))
const root=realpath(joinpath(priv,"../01_PUBLIC_PROJECT_REPOSITORY"))
const web=joinpath(root,"apps/airfoil_web")
const ref=joinpath(web,"data/references")
const g=joinpath(priv,"apps/airfoil_web/validation/references/naca0012_gregory")
const ks=joinpath(priv,"validation/ks_paper_20261114")
const archive=joinpath(priv,"memory/project_docs/_records")
const foil=joinpath(root,"solvers/pbcav_s1030/tools/naca0012_tmr_sharp_app1201.dat")
const wetref=joinpath(priv,"validation/cav_newton_20261122/ref_caltech_cav_taps.csv")
const metric=joinpath(base,"pressure_metrics.jl")
const B="9557337d-802e-4285-9ad6-f8d0ca6ae61f"
const Y="e00e0f59-b829-44a2-8efd-12c0ca7b1e4c"
function cases(id)
    dir=joinpath(priv,"results/airfoil_runs",id,"lowspeed")
    rows=filter(isdir,readdir(dir;join=true))
    @assert length(rows)==(id==B ? 4 : 7)
    [(dir=parsepath,a=parse(Float64,last(split(basename(parsepath),'+')))) for parsepath in rows]
end
series(n)=joinpath(archive,(n==60 ? "2026-09-21" : "2026-09-22")*"_cav_series_N$n")
gasdir(n)=joinpath(ks,"results/lmsf015_c$(n)_std")
gasref(n)=joinpath(n==9 ? ref : joinpath(ks,"references"),"rae2822_case$(n)_exp_full.csv")
hashfile(p)=bytes2hex(sha256(read(p)))
function snapshot()
    files=[@__FILE__,joinpath.(base,["SPEC.md","METHOD.md","METHOD_REVIEW.md","PRESSURE.md","pressure.sha256","gas.sha256","refinement.sha256","STUDY_REVIEW.md","check.sh"])...,
        joinpath.(ref,["naca0012_ladson.dat","rae2822_case6_cp.gen"])...,foil,wetref,metric,
        joinpath(web,"src/engineering/fidelity.jl"),joinpath(web,"src/references/reference_data.jl"),
        joinpath.(g,["CP_Gregory_expdata.dat","CL_Gregory_expdata.dat"])...]
    for id in (B,Y), r in cases(id), f in ("surface_cp.csv","result.toml")
        p=joinpath(r.dir,f)
        isfile(p) && push!(files,p)
    end
    for n in (60,80)
        append!(files,joinpath.(series(n),["N$(n)_main.csv","N$(n)_inventory.csv","N$(n)_RESULT.json","READING_N$(n)_RESULT.json"]))
    end
    for n in (9,10)
        append!(files,joinpath.(gasdir(n),["surface.csv","summary.toml"]))
        push!(files,gasref(n))
    end
    join((hashfile(p)*" *"*relpath(p,base)*"\n" for p in sort(unique(files))))
end
const receipt=joinpath(base,"analysis.sha256")
@assert occursin("Accepted",read(joinpath(base,"STUDY_REVIEW.md"),String))
const inputs=snapshot()
if ARGS==["register"]
    @assert !ispath(receipt)
    write(receipt,inputs)
    println("Registered ",hashfile(receipt))
    exit()
end
@assert length(ARGS)==2 && read(receipt,String)==inputs && hashfile(receipt)==ARGS[2]
function raw(mode)
    files=String[]
    if mode=="fresh"
        for f in ("result.toml","surface_cp.csv")
            p=joinpath(base,"gregory10",f)
            isfile(p) && push!(files,p)
        end
        push!(files,joinpath(base,"p10.out"))
    elseif mode=="refine"
        for m in (99,90),d in (1,2,4),suffix in ("",".toml")
            push!(files,joinpath(base,"startup_$(m)_$d.csv"*suffix))
        end
        push!(files,joinpath(base,"water.out"))
    elseif mode=="gas"
        for arm in ("half","shear")
            push!(files,joinpath(base,arm*".out"))
            dir=joinpath(base,"results",arm)
            append!(files,joinpath.(dir,["summary.toml","surface_L1.csv","surface_L2.csv","surface_L4.csv","surface.csv"]))
        end
    else
        error("Unsupported evidence group")
    end
    join((hashfile(p)*" *"*relpath(p,base)*"\n" for p in sort(unique(files))))
end
if startswith(first(ARGS),"freeze_")
    mode=split(first(ARGS),'_')[2]
    path=joinpath(base,mode*"_raw.sha256")
    @assert !ispath(path)
    write(path,raw(mode))
    println("Registered ",hashfile(path))
    exit()
end
function rawcheck(mode)
    mode=="archive" && return
    @assert raw(mode)==read(joinpath(base,mode*"_raw.sha256"),String)
end
rawcheck(first(ARGS))
include(joinpath(web,"src/server.jl"))
include(metric)
const F=AirfoilWeb.SectionFidelity
const P=PressureMetrics
const RD=AirfoilWeb.AirfoilReferenceData

function csv(path)
    lines=filter(x->!(isempty(strip(x)) || startswith(x,"#")),readlines(path))
    hdr=split(strip(popfirst!(lines)),',')
    [Dict(zip(hdr,split(row,','))) for row in lines]
end
num(s)=parse(Float64,s)
function zones(path)
    d=Dict{String,Vector{Vector{Float64}}}()
    key=""
    for line in eachline(path)
        if startswith(line,"zone")
            key=split(line,'"')[2]
            d[key]=[]
        elseif !isempty(key) && !isempty(strip(line)) && !startswith(line,"#")
            push!(d[key],num.(split(line)))
        end
    end
    d
end
function interp(rows,x,i,j)
    # No sorting along CL, multiple bracketing segments make the match ambiguous.
    candidates=Float64[]
    for k in 2:length(rows)
        a,b=rows[k-1],rows[k]
        lo,hi=minmax(a[i],b[i])
        lo<=x<=hi || continue
        a[i]<b[i] || return nothing
        push!(candidates,x==lo ? a[j] : x==hi ? b[j] : a[j]+(b[j]-a[j])*(x-lo)/(hi-lo))
    end
    length(unique(candidates))==1 ? first(candidates) : nothing
end
function ladson(a,cl,cd)
    curves=zones(joinpath(ref,"naca0012_ladson.dat"))
    [begin
        rows=curves[grit]
        n=argmax(getindex.(rows,2))
        lift=interp(rows,a,1,2)
        drag=interp(rows,a,1,3)
        at_load=interp(rows[1:n],cl,2,3)
        err=isnothing(lift) ? nothing : cl-lift
        pct=isnothing(drag) ? nothing : 100*(cd/drag-1)
        matched=isnothing(at_load) ? nothing : 100*(cd/at_load-1)
        (;grit,lift,drag,at_load,err,pct,matched)
    end for grit in ("80 grit","120 grit","180 grit")]
end
function force_stats(rows)
    [begin
        group=[r.forces[i] for r in rows if r.qualified && !isempty(r.forces)]
        function stat(k)
            v=filter(!isnothing,[getproperty(x,k) for x in group])
            (;count=length(v),mae=isempty(v) ? nothing : mean(abs,v))
        end
        (;grit=("80 grit","120 grit","180 grit")[i],total=length(rows),eligible=length(group),
            lift=stat(:err),drag=stat(:pct),matched=stat(:matched))
    end for i in 1:3]
end
function surface(file,backend,a,cl,cd)
    raw=csv(file)
    cp=Dict(s=>[(num(v["x"]),num(v["cp"])) for v in raw if v["surface"]==s] for s in ("upper","lower"))
    pc=F.check_pressure(Dict("cp"=>cp,"backend"=>backend,"alpha_deg"=>a,"cl"=>cl,"cd"=>cd))
    cp,pc
end
function low(id,dir,a)
    fresh=id=="new"
    path=joinpath(dir,"result.toml")
    label=fresh ? "Matching Reynolds number" : id==B ? "Earlier fine mesh" : "Earlier mesh"
    if !isfile(path)
        return (;a,label,revision="",qualified=false,flags=["No completed result"],forces=[],pressure=nothing)
    end
    t=TOML.parsefile(path)
    @assert t["foil_sha256"]==hashfile(foil) && t["alpha_deg"]==a && t["reynolds"]==(fresh ? 2.88e6 : 6e6)
    revision=t["commit"]
    @assert startswith(revision,"a43013d1")
    cl,cd,cm=(t[k] for k in ("cl","cd","cm"))
    cp,pc=surface(joinpath(dir,"surface_cp.csv"),"lowspeed",a,cl,cd)
    flags=String[]
    t["outcome"]=="STEADY" || push!(flags,t["outcome"])
    t["steady_residual"]<=t["steady_tol"]<=1e-6 && max(t["steady_k"],t["steady_w"])<=t["turb_steady_tol"]<=1e-7 || push!(flags,"Residual limits missed")
    all(isfinite,(cl,cd,cm)) && cd>0 || push!(flags,"Invalid loads")
    isempty(t["mesh_gate_failures"]) || push!(flags,"Mesh checks failed")
    pc["status"]=="consistent" || push!(flags,"Pressure check "*pc["status"])
    qualified=isempty(flags)
    forces=fresh ? [] : ladson(a,cl,cd)
    if !fresh
        ref=forces[1]
        (isnothing(ref.err) || abs(ref.err)>.05) && push!(flags,"Lift at angle")
        (isnothing(ref.pct) || abs(ref.pct)>10) && push!(flags,"Drag at angle")
        !isnothing(ref.matched) && abs(ref.matched)>10 && push!(flags,"Drag at equal lift")
    end
    pressure=if a in (0,10,15)
        taps=zones(joinpath(g,"CP_Gregory_expdata.dat"))["alpha=$(Int(a))"]
        res=P.compare(cp,Dict("upper"=>taps))
        append!(flags,P.warnings(res))
        res
    end
    context=fresh ? interp(only(values(zones(joinpath(g,"CL_Gregory_expdata.dat")))),a,1,2) : nothing
    (;a,label,revision,qualified,cl,cd,forces,pressure,flags,context,check=pc,mesh=t["mesh_gate_failures"],
        re=t["reynolds"],status=t["outcome"],residual=t["steady_residual"],k=t["steady_k"],w=t["steady_w"])
end
function water(n)
    dir=series(n)
    j=JSON3.read(read(joinpath(dir,"N$(n)_RESULT.json")))
    r=JSON3.read(read(joinpath(dir,"READING_N$(n)_RESULT.json")))
    sigma,run,meascl,meascd,field=n==60 ? (.842,132,.713,.0198,"run132_sigma0.842") : (.765,134,.712,.0314,"run134_sigma0.765")
    env=j.segment.environment
    @assert j.arm=="cav_series_N$n" && j.segment.exit==0
    @assert endswith(env.TOPO_FOIL,"naca66mod_t09_f020_a08_sharp.dat")
    @assert num(env.TOPO_RE)==2.05e6 && num(env.TOPO_ALPHA)==4 && num(env.TOPO_CHANNEL_H)==5 && num(env.TOPO_CFL)==.30
    @assert abs(j.segment.observations.realized_sigma-sigma)<1e-5
    main=csv(joinpath(dir,"N$(n)_main.csv"))
    inv=csv(joinpath(dir,"N$(n)_inventory.csv"))
    @assert length(main)==length(inv)==r.frames==120
    @assert all(rows->all(i->abs(num(rows[i]["t_ctu"])-i/10)<1e-7,1:120),(main,inv))
    mass=maximum(v->abs(num(v["mass_error"]))/num(v["mass"]),inv)
    closure=maximum(v->num(v["phase_volume_closure"]),inv)
    @assert mass≈r.ledgers.mass_residual && closure≈r.ledgers.closure && r.ledgers.ok
    history=[(;t=i/10,cl=num(main[i]["Cl"]),cd=num(main[i]["Cd"]),v=num(inv[i]["vapor_volume_total"])) for i in 1:120]
    avg(k,s)=mean(t->getproperty(t,k),history[s])
    passes=[avg(:v,i-9:i) for i in 90:10:120]
    spread=(maximum(passes)-minimum(passes))/mean(passes)
    cl=avg(:cl,81:120)
    cd=avg(:cd,81:120)
    @assert cl≈r.CL && cd≈r.CD && spread≈r.establishment_spread
    delta(k)=avg(k,101:120)-avg(k,81:100)
    shift=(;cl=delta(:cl),cd=delta(:cd),v=delta(:v))
    x=[num(t["x"]) for t in csv(wetref)]
    y=[num(t[field]) for t in csv(wetref)]
    @assert x≈r.tap_x && y≈r.cp_measured && length(x)==length(r.cp_computed)==12
    pressure=P.compare(Dict("upper"=>collect(zip(x,r.cp_computed))),Dict("upper"=>collect(zip(x,y))))
    flags=String[]
    spread>.15 && push!(flags,"Vapor still changing")
    for (v,b,name) in ((cl,r.bands.cl,"Lift"),(cd,r.bands.cd,"Drag"),(r.l_p,r.bands.closure,"Cavity length"))
        b[1]<=v<=b[2] || push!(flags,name*" outside band")
    end
    occursin("CP_NO_MATCH",r.verdict) && push!(flags,"Pressure mismatch")
    (;n,sigma,run,cl,cd,meascl,meascd,pressure,passes,spread,mass,closure,shift,history,flags,
        retries=parse(Int,inv[end]["rejected_attempts"]),steps=parse(Int,inv[end]["accepted_steps"]),
        verdict=r.verdict,bands=r.bands,length_c=r.l_p,version=j.commit)
end
function gastaps(n)
    if n==6
        return Dict(k=>[(p["x"],p["cp"]) for p in v] for (k,v) in RD._rae_case6_cp())
    end
    rows=csv(gasref(n))
    Dict(k=>[(num(p["xc"]),num(p["Cp"])) for p in rows if p["surface"]==k] for k in ("upper","lower"))
end
function gas(n,arm="shear",level=1)
    dir=n==6 ? joinpath(base,"results",arm) : gasdir(n)
    t=TOML.parsefile(joinpath(dir,"summary.toml"))
    cfg=t["conditions"]
    mach,re,a=n==6 ? (.729,6.5e6,2.31) : n==9 ? (.734,6.5e6,2.79) : (.754,6.2e6,2.81)
    @assert (cfg["Mach"],cfg["Re"],cfg["alpha_deg"],cfg["trip"],cfg["foil"])==(mach,re,a,.03,"rae2822_agard.dat")
    l=only(v for v in t["levels"] if v["coarsening"]==level)
    cl=l["CL"]
    cd=l["CD"]
    cells=l["cells"]
    @assert cells==196608÷level^2
    fine=level==1
    @assert !fine || (cl==t["final_CL"] && cd==t["final_CD"])
    file=n==6 ? "surface_L$level.csv" : "surface.csv"
    cp,pc=surface(joinpath(dir,file),"transonic",a,cl,cd)
    pressure=P.compare(cp,gastaps(n);mach)
    mass=fine ? abs(t["final_mass_imbalance"]) : nothing
    res=fine ? maximum(abs,t["final_six_over_cold"][1:4]) : nothing
    flags=String[]
    fine || push!(flags,"Intermediate mesh")
    l["loads_stable"] || push!(flags,"Loads still changing")
    all(isfinite,(cl,cd)) && cd>0 || push!(flags,"Invalid loads")
    fine && !(mass<=1e-5 && res<=1e-4) && push!(flags,"Conservation or residual limit")
    pc["status"]=="consistent" || push!(flags,"Pressure check "*pc["status"])
    qualified=isempty(flags)
    append!(flags,P.warnings(pressure;gas=true))
    (;n,arm,level,cells,mach,re,a,cl,cd,pressure,check=pc,mass,res,flags,qualified)
end
function paired()
    function hashes(arm)
        rows=filter(x->occursin(r"^Level \d cells \d+ node SHA [a-f0-9]{64}$",x),readlines(joinpath(base,"$arm.out")))
        @assert length(rows)==3
        rows
    end
    nodes=hashes("half")
    @assert nodes==hashes("shear")
    rows=[gas(6,arm,level) for arm in ("half","shear") for level in (4,2,1)]
    for (mid,fine) in ((rows[2],rows[3]),(rows[5],rows[6]))
        a,b=mid.pressure.shock.computed,fine.pressure.shock.computed
        if a.status!="resolved" || b.status!="resolved"
            push!(fine.flags,"Mesh sensitivity unavailable")
        elseif abs(a.x-b.x)>.01
            push!(fine.flags,"Shock moves with refinement")
        end
    end
    a,b=rows[3],rows[6]
    common(x)=[(r.side,r.x) for r in x.pressure.rows if !isnothing(r.predicted)]
    function wins(x,y)
        p,q=x.pressure,y.pressure
        x.qualified && y.qualified && common(x)==common(y) && !isnothing(p.shock.error) &&
            !isnothing(q.shock.error) && q.all.mae-p.all.mae>=.005 &&
            abs(p.peak.error)<=abs(q.peak.error)+.02 && abs(p.shock.error)<=abs(q.shock.error)+.005
    end
    winner=wins(a,b) ? a.arm : wins(b,a) ? b.arm : "unresolved"
    (;rows,winner,nodes)
end
function refinement()
    results=[]
    for m in (99,90),d in (1,2,4)
        file=joinpath(base,"startup_$(m)_$d.csv")
        t=TOML.parsefile(file*".toml")
        rows=csv(file)
        @assert length(rows)==t["steps"] && t["ok"] && t["m"]≈m/100 && t["divisor"]==d
        @assert isapprox(t["largest"],maximum(r->num(r["dt"]),rows);rtol=1e-6)
        @assert num(rows[end]["elapsed"])≈t["elapsed"]
        push!(results,t)
    end
    for i in (1,4),j in i:i+2
        t=results[j]
        t["cap"]=j==i ? nothing : results[1]["largest"]/t["divisor"]
        t["reduced"]=j==i ? nothing : t["largest"]<results[j-1]["largest"] && t["mean_dt"]<results[j-1]["mean_dt"]
        for k in ("cl","cd","vapour")
            t["delta_"*k]=t[k]-results[i+2][k]
        end
    end
    results
end
function verify(name)
    for line in eachline(joinpath(base,name*".sha256"))
        expected,file=split(line," *";limit=2)
        @assert expected==hashfile(normpath(base,file)) file
    end
end
function main(mode)
    result=if mode=="archive"
        b=[low(B,r.dir,r.a) for r in cases(B)]
        y=[low(Y,r.dir,r.a) for r in cases(Y)]
        (;b,y,stats=force_stats(b),diagnostics=force_stats(y),water=[water(n) for n in (60,80)],gas=[gas(n) for n in (9,10)])
    elseif mode=="refine"
        verify("refinement")
        refinement()
    elseif mode=="gas"
        verify("gas")
        paired()
    elseif mode=="fresh"
        verify("pressure")
        low("new",joinpath(base,"gregory10"),10.)
    else
        error("Unknown study component")
    end
    @assert inputs==snapshot()
    rawcheck(mode)
    file=joinpath(base,mode*".json")
    @assert !ispath(file)
    bytes=JSON3.write(result)
    write(file,bytes)
    println(mode," ",hashfile(file))
end
main(ARGS[1])
