include("files.jl")
include("metric.jl")
using JSON3,Printf
function freeze_reader()
    docs=here.(["reader.jl","metric.jl","metric_test.jl","READER_REVIEW.md","registered.sha256"])
    @assert occursin("Accepted",read(here("READER_REVIEW.md"),String))
    seal("reader",docs)
end
if ARGS[1]=="register"
    verifyhl("registered",ARGS[2])
    freeze_reader()
    exit()
end
const part=ARGS[1]
@assert part in ("old","panels","lab","dense","combined")
verifyhl("registered",ARGS[2])
verifyhl("reader",ARGS[3])
const receipts=Dict(split(s,"=";limit=2)[1]=>split(s,"=";limit=2)[2] for s in ARGS[4:end])
for name in ("panel","lab","dense")
    if part=="combined" && haskey(receipts,name*"_raw") || part==(name=="panel" ? "panels" : name)
        verifyhl(name*"_raw",receipts[name*"_raw"])
        if name!="panel"
            verifyhl("meshes",receipts["meshes"])
        end
    end
end
include(joinpath(labroot,"src/server.jl"))
include("admit.jl")
const refcurves=curves(ladfile)
const rows=Dict{String,Any}()
const pairs_hl=Any[]
function storecase(key,a,cl,cd,flags,detail;cdp=nothing,cdf=nothing)
    @assert !haskey(rows,key)
    qualified=isempty(flags)
    scores=Dict{Int,Any}()
    if qualified
        @assert isfinite(cl) && isfinite(cd) && cd>0
        for g in grits
            scores[g]=compareforce(refcurves[g],a,cl,cd)
        end
    end
    rows[key]=(;key,a,cl,cd,cdp,cdf,qualified,flags,scores,detail)
end
function contrast(group,one,two;valid=true,context=false)
    r=rows[one];s=rows[two]
    @assert r.a==s.a
    ok=valid && r.qualified && s.qualified
    scores=Dict{Int,Any}()
    if ok
        for g in grits
            scores[g]=difference(r,s,g)
        end
    end
    push!(pairs_hl,(;group,one,two,angle=r.a,qualified=ok,controlled=valid,context,scores))
end
function labrow(label,t,checks,hashes,start)
    details=(;status=t["outcome"],revision=t["commit"],tu=t["tu"],mut_ratio=t["mut_ratio"],start,
        mesh=hashes,cells=t["mesh_cells"],steps=t["steps"],seconds=t["march_wall_seconds"],pressure=checks.pc,
        max_yplus=t["yplus_max"],median_yplus=t["yplus_median"],flux=t["flux_net"],mass=t["mass_step_err_max"],
        residuals=[t[k] for k in ("steady_residual","steady_k","steady_w")])
    storecase(label,t["alpha_deg"],t["cl"],t["cd"],checks.flags,details;cdp=t["cd_pressure"],cdf=t["cd_friction"])
end
function archive()
    dirs=olddirs.(1:2)
    for (n,a) in enumerate(angles)
        ctrl=Any[]
        for (i,prefix) in enumerate(("original","lower"))
            dir=dirs[i][n]
            input=TOML.parsefile(joinpath(dir,"input.toml"))
            t=TOML.parsefile(joinpath(dir,"result.toml"))
            @assert t["alpha_deg"]==input["alpha"]==a && t["foil_sha256"]==digesthl(hlfoil)
            @assert t["commit"]==input["commit"]=="a43013d1abcb29b0afec0e4a560debcdbb4b7bcd"
            @assert t["reynolds"]==input["reynolds"]==6e6
            @assert (t["tu"],t["mut_ratio"])==(input["tu"],input["mut_ratio"])==(i==1 ? (.01,10.) : (.001,.1))
            @assert occursin("turbulence=sst",t["config_line"]) && occursin("PB_BACKEND=cuda",t["knob_receipt"])
            checks=cfd_admit(t,dir)
            mesh=meshkeys(t,joinpath(dir,"solver.log"))
            src=n==1 ? "" : joinpath(dirs[i][n-1],"state_checkpoint.jls")
            startok=all(v->normpath(v)==normpath(src),(get(input,"warm_start",""),t["warm_start_source"])) &&
                (n==1 || rows[prefix*string(a-2)].qualified)
            controlled=filter(kv->first(kv) ∉ ("alpha","tu","mut_ratio","max_steps","wall_cap","outdir",
                "live_every","snapshot_interval_seconds","warm_start"),input)
            @assert all(k->input[k]==t[k],("max_steps","wall_cap","dt","steady_tol","turb_steady_tol","mesh","n_outer_max"))
            push!(ctrl,(;controlled,mesh,startok))
            labrow(prefix*string(a),t,checks,mesh,(;source=t["warm_start_source"],verified=startok))
        end
        valid=ctrl[1].controlled==ctrl[2].controlled && ctrl[1].mesh==ctrl[2].mesh && all(c->c.startok,ctrl)
        println(a," archive controls ",valid," start ",getproperty.(ctrl,:startok)," mesh ",ctrl[1].mesh==ctrl[2].mesh)
        contrast("inlet","original$a","lower$a";valid)
    end
    outside=TOML.parsefile(joinpath(last(dirs[2]),"result.toml"))
    @assert outside["alpha_deg"]==18
    println("18 degrees lower-inlet excluded beyond registered scope, native status ",outside["outcome"])
end
function historic_grid()
    d=TOML.parsefile(published)
    @assert d["amendment3_reading"] && d["verdict"]=="A2_CODE_TO_CODE_NEAR@F"
    for a in (10,15)
        for level in ("C","M","F")
            id="A2"*level*"_a"*string(a)*(a==15 ? "MB" : "")
            t=d["arms"][id]
            @assert t["accepted"] && t["settled"] && t["outcome"]=="STEADY" && isempty(t["refusals"])
            storecase("A2$level$a",a,t["CL"],t["CD"],String[],(;id,status=t["outcome"],
                coarse_exception=level=="C",rerun=a==15);cdp=t["CDp"],cdf=t["CDf"])
        end
        contrast("A2 medium to fine","A2M$a","A2F$a")
        contrast("A2 coarse context","A2C$a","A2F$a";context=true)
    end
end
function panels()
    F=AirfoilWeb.SectionFidelity
    standard=AirfoilWeb.AirfoilJXBackend.JXfoil.naca4_airfoil(12;n=401)
    coords=[parse.(Float64,split(s)) for s in readlines(hlfoil)[2:3:end]]
    @assert length(coords)==401 && standard.y[1]!=standard.y[end]
    for a in angles
        for (id,m,tr) in [("s01m0",0.,.01),("s05m0",0.,.05),("s01m15",.15,.01),("s05m15",.15,.05),
                ("snatm15",.15,1.),("f05m15",.15,.05)]
            key=id*"_$a"
            obj=JSON3.read(read(here("panel",key,"observation.json")),Dict{String,Any})
            p=obj["point"];v=p["provenance"]
            @assert obj["a"]==a && obj["label"]==id && p["alpha_deg"]==a
            @assert v["executable_sha256"]==digesthl(exehl) && v["surface_panels"]==240
            @assert v["trip_upper"]==v["trip_lower"]==tr && v["reynolds"]==6e6 && v["ncrit"]==9 && v["analysis_mach"]==m
            geo=p["native_geometry"]
            if startswith(id,"s")
                @assert v["paired_cfd_geometry_sha256"]==digesthl(hlfoil) && geo["x"]==first.(coords) && geo["y"]==last.(coords)
            else
                @assert geo["x"]==standard.x && geo["y"]==standard.y
            end
            @assert digesthl(p["artifacts"]["geometry"])==v["source_geometry_sha256"]
            F.annotate!(p)
            flags=String[]
            p["converged"] && v["converged"] && p["status"]=="converged" || push!(flags,"native status")
            all(k->F.good(p[k]),("cl","cd","cm")) && p["cd"]>0 || push!(flags,"invalid loads")
            p["pressure_check"]["status"]=="consistent" || push!(flags,"pressure "*p["pressure_check"]["status"])
            p["transition_check"]=="within" || push!(flags,"transition "*p["transition_check"])
            storecase(key,a,p["cl"],p["cd"],flags,(;status=p["status"],mach=m,trip=tr,
                xtr=[get(p,k,nothing) for k in ("top_xtr","bot_xtr")],pressure=p["pressure_check"],attempts=v["attempts"],
                geometry=v["source_geometry_sha256"]))
        end
        for (group,x,y) in [("trip M0","s01m0","s05m0"),("trip M15","s01m15","s05m15"),("Mach early","s01m0","s01m15"),
                ("Mach 5pct","s05m0","s05m15"),("natural","s05m15","snatm15"),("finite","s05m15","f05m15")]
            contrast(group,x*"_$a",y*"_$a")
        end
    end
end
function current(g)
    t,checks=admit_new(g)
    labrow(g,t,checks,meshkeys(t,here(g*".out")),"cold")
end
part in ("old","combined") && (archive();historic_grid())
(part=="panels" || part=="combined" && haskey(receipts,"panel_raw")) && panels()
for g in grids
    (part==g || part=="combined" && haskey(receipts,g*"_raw")) && current(g)
end
if part=="combined"
    @assert haskey(receipts,"panel_raw") && haskey(receipts,"lab_raw") && (haskey(receipts,"dense_raw") || !rows["lab"].qualified)
    if haskey(receipts,"dense_raw")
        @assert rows["lab"].qualified
        contrast("current grid","lab","dense")
    end
end
function tables()
    fmt(x)=isnothing(x) ? "" : string(x)
    out=here("report_"*part)
    mkdir(out)
    open(joinpath(out,"conditions.csv"),"w") do io
        println(io,"case,alpha,admitted,exclusion,grit,CL,CD,CDp,CDf,measured_CL,measured_CD,measured_CD_at_CL,dCL,drag_pct,equal_lift_pct,screen")
        for key in sort(collect(keys(rows))),g in grits
            r=rows[key]
            row=(key,r.a,r.qualified,join(r.flags," / "),g,r.cl,r.cd,r.cdp,r.cdf)
            vals=r.qualified ? Tuple(r.scores[g]) : (nothing,nothing,nothing,nothing,nothing,nothing,"excluded")
            println(io,join(fmt.((row...,vals...)),","))
        end
    end
    open(joinpath(out,"sensitivity.csv"),"w") do io
        println(io,"contrast,first,second,alpha,admitted,controls_match,context_only,grit,drag_change_pct,dCL,dCD,dCDp,dCDf,angle_pp,equal_lift_pp,first_screen,second_screen,flag")
        for r in pairs_hl,g in grits
            row=(r.group,r.one,r.two,r.angle,r.qualified,r.controlled,r.context,g)
            vals=r.qualified ? Tuple(r.scores[g]) : ntuple(_->nothing,10)
            println(io,join(fmt.((row...,vals...)),","))
        end
    end
    write(joinpath(out,"details.json"),JSON3.write((;part,rows,comparisons=pairs_hl,receipts)))
    println("Cases ",count(r->r.qualified,values(rows)),"/",length(rows)," pairs ",count(r->r.qualified,pairs_hl),"/",length(pairs_hl))
    seal("report_"*part,treefiles(out))
end
tables()
