function cfd_admit(t,dir)
    data=readlines(joinpath(dir,"surface_cp.csv"))
    head=split(strip(popfirst!(data)),',')
    cols=map(k->only(findall(==(k),head)),["surface","x","cp"])
    cp=Dict(s=>Tuple{Float64,Float64}[] for s in ("upper","lower"))
    for line in data
        isempty(strip(line)) && continue
        face,x,c=split(line,',')[cols]
        push!(cp[face],(parse(Float64,x),parse(Float64,c)))
    end
    pc=AirfoilWeb.SectionFidelity.check_pressure(Dict("cp"=>cp,"backend"=>"lowspeed",
        "alpha_deg"=>t["alpha_deg"],"cl"=>t["cl"],"cd"=>t["cd"]))
    ok(k)=get(t,k,nothing) isa Real && isfinite(t[k])
    flags=String[]
    t["exit_code"]==0 && t["outcome"]=="STEADY" || push!(flags,"native status")
    all(ok,("cl","cd","cm","cd_pressure","cd_friction")) && t["cd"]>0 &&
        abs(t["cd_pressure"]+t["cd_friction"]-t["cd"])<=1e-8 || push!(flags,"load or split")
    all(ok,("steady_residual","steady_k","steady_w")) && 0<=t["steady_residual"]<=t["steady_tol"]<=1e-6 &&
        0<=min(t["steady_k"],t["steady_w"])<=max(t["steady_k"],t["steady_w"])<=t["turb_steady_tol"]<=1e-7 ||
        push!(flags,"residual")
    isempty(t["mesh_gate_failures"]) && length(t["mesh_gates"])>=9 && all(values(t["mesh_gates"])) || push!(flags,"mesh")
    ok("flux_net") && ok("mass_step_err_max") && abs(t["flux_net"])<=1e-5 &&
        abs(t["mass_step_err_max"])<=1e-8 || push!(flags,"mass")
    pc["status"]=="consistent" || push!(flags,"pressure "*pc["status"])
    (;flags,pc)
end
function admit_new(g)
    dir=here(g)
    cfg=TOML.parsefile(dir*".toml")
    t=TOML.parsefile(joinpath(dir,"result.toml"))
    @assert t["foil_sha256"]==digesthl(hlfoil) && t["alpha_deg"]==cfg["alpha"]==14.
    @assert all(k->cfg[k]==t[k],("commit","tu","mut_ratio","reynolds","dt","steady_tol",
        "turb_steady_tol","wall_cap","max_steps","mesh","n_outer_max","rans_acceleration"))
    @assert isempty(t["warm_start_source"]) && t["threads"]==4 && occursin("PB_BACKEND=cuda",t["knob_receipt"])
    @assert t["mesh_cells"]==(g=="lab" ? 73728 : 127232)
    @assert meshkeys(t,dir*".out")==check_grids()[only(findall(==(g),grids))]
    checks=cfd_admit(t,dir)
    println(g," numerical status ",t["outcome"]," steps ",t["steps"]," march seconds ",t["march_wall_seconds"],
        " residuals ",(t["steady_residual"],t["steady_k"],t["steady_w"])," flags ",checks.flags)
    (;t,checks)
end
