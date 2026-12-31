# Airfoil Lab's opt-in to the steady mode (request key lowspeed_march = "steady"), 23 Dec 2026. Usage: install_app.jl <repo> [apply]
# Every replacement must match exactly once; without `apply` the changed files are only parsed.
const R=ARGS[1];const APPLY=get(ARGS,2,"")=="apply"
function edit(f,pairs...)
    p=joinpath(R,f);s=read(p,String);crlf=occursin("\r\n",s);s=replace(s,"\r\n"=>"\n")
    for (a,b) in pairs;n=length(findall(a,s));n==1 || error("$f: $n matches for: $(first(a,100))");s=replace(s,a=>b);end
    if endswith(f,".jl")
        bad=Any[];walk(e)=e isa Expr && (e.head in (:error,:incomplete) ? push!(bad,e) : foreach(walk,e.args));walk(Meta.parseall(s));isempty(bad) || error("$f: $(bad[1])")
    end
    APPLY && write(p,crlf ? replace(s,"\n"=>"\r\n") : s);println(APPLY ? "changed " : "checked ",f)
end
edit("apps/airfoil_web/src/lowspeed/lowspeed_backend.jl",
"\"Advanced preconditioner and nonlinear SST controls, recorded"=>"""
\"\"\"The steady mode (opt-in request key lowspeed_march = "steady", 23 Dec 2026; the time march stays the default): the snapshot's
PB_MARCH=steady (steady_march.jl) with the coupled-solver settings measured for it. The equations, the mesh and the steady stop are the
time march's; only the way to the steady state differs. Closed trailing edges only: the C+H path refuses the key.\"\"\"
const LOWSPEED_STEADY_KNOBS = ("PB_MARCH"=>"steady", "PB_CPL_AU"=>"0.95", "PB_CPL_RESTART"=>"60")
"The request's way to the steady state: \\"time\\" (also when the key is absent) or \\"steady\\"."
function lowspeed_march(flow::AbstractDict)
    march = get(flow, "lowspeed_march", "time")
    march in ("time", "steady") || throw(ArgumentError("lowspeed_march must be time or steady"))
    if march == "steady"
        get(flow, "rans_acceleration", false) === true && throw(ArgumentError(
            "lowspeed_march=steady replaces the time march whose step rans_acceleration raises: select one of the two"))
        for key in ("lowspeed_turb_step_relax", "lowspeed_cpl_maxit")
            haskey(flow, key) && throw(ArgumentError("\$key belongs to the time march and is not read with lowspeed_march=steady"))
        end
    end
    String(march)
end

"Advanced preconditioner and nonlinear SST controls, recorded""",
"    accel = RANSAcceleration.policy(_boolean(flow,\"rans_acceleration\",false),:lowspeed)\n    Dict{String,Any}(\"resolution\"=>res,"=>
"    accel = RANSAcceleration.policy(_boolean(flow,\"rans_acceleration\",false),:lowspeed)\n    march = lowspeed_march(flow)\n    settings = Dict{String,Any}(\"resolution\"=>res,",
"accel.enabled, \"rans_acceleration_method\"=>accel.method, \"pseudo_dt\"=>accel.pseudo_dt)\nend\n\nlowspeed_capabilities()"=>
"accel.enabled, \"rans_acceleration_method\"=>accel.method, \"pseudo_dt\"=>accel.pseudo_dt)\n    march == \"steady\" && (settings[\"march\"] = march)      # absent for the time march: its settings and input file are unchanged\n    settings\nend\n\nlowspeed_capabilities()",
"    \"mach\"=>\"ignored (incompressible)\", \"resolutions\""=>
"    \"march_option\"=>Dict{String,Any}(\"request_key\"=>\"lowspeed_march\", \"choices\"=>[\"time\",\"steady\"], \"default\"=>\"time\", \"topologies\"=>[\"sharp\"],\n        \"knobs\"=>Dict(LOWSPEED_STEADY_KNOBS), \"note\"=>\"steady: the same equations, mesh and steady stop as the time march, reached by pseudo-steps\"),\n    \"mach\"=>\"ignored (incompressible)\", \"resolutions\"",
"    merge!(cfg[\"knobs\"],get(ls,\"iteration_controls\",Dict{String,String}()))\n"=>
"    get(ls, \"march\", \"time\") == \"steady\" && merge!(cfg[\"knobs\"], Dict{String,Any}(LOWSPEED_STEADY_KNOBS))         # opt-in; absent: unchanged\n    merge!(cfg[\"knobs\"],get(ls,\"iteration_controls\",Dict{String,String}()))\n",
"ls[\"mesh_label\"], ls[\"wall_cap\"]))\n    cmd = _lowspeed_cmd(snap, cfg_path)"=>
"ls[\"mesh_label\"], ls[\"wall_cap\"]))\n    get(ls, \"march\", \"time\") == \"steady\" && _deliver_log(log, \"Fast steady mode: the same equations and steady stop as the time march, reached by pseudo-steps.\")\n    cmd = _lowspeed_cmd(snap, cfg_path)")
edit("apps/airfoil_web/src/lowspeed/lowspeed_ch_backend.jl",
"    res = String(_get(flow, \"lowspeed_resolution\", LOWSPEED_DEFAULTS[\"lowspeed_resolution\"]))\n    haskey(LOWSPEED_CH_MESHES, res)"=>
"    lowspeed_march(flow) == \"steady\" && throw(ArgumentError(\"lowspeed_march=steady is available for closed trailing edges only; this section runs on the C+H mesh (a finite trailing edge or a Gurney flap)\"))\n    res = String(_get(flow, \"lowspeed_resolution\", LOWSPEED_DEFAULTS[\"lowspeed_resolution\"]))\n    haskey(LOWSPEED_CH_MESHES, res)")
edit("apps/airfoil_web/src/workers/lowspeed_worker.jl",
"const R = try\n    PBCav.freeair_run!(st, MESH, bc, cfg, fs; wall_cap=k[\"PB_WALL_CAP\"], vortex=pv, max_steps=MAXS,\n                       steady_tol=k[\"PB_STEADY_TOL\"], turb_steady_tol=k[\"PB_TURB_STEADY_TOL\"], history=hio, work=w,\n                       on_step=app_step,CONTROL_KW...)\nfinally"=>
"""
# PB_MARCH=steady (opt-in, 23 Dec 2026; freeair_drive!'s own calls): a cold start first solves the coarsened mesh; a warm one starts from its state
const STEADY_MODE = get(k, "PB_MARCH", :time) === :steady
coarse_step(s, r, led) = r.step % 25 == 0 && (@printf("PB progress: start on the coarsened mesh, step %d, wall %.0f s, CL %.5f, CD %.6f, steady residual %.3e\\n",
                                                     r.step, time() - T_MARCH, r.CL, r.CD, r.steady); flush(stdout))
const COARSE_START = if STEADY_MODE
    println(PBCav.steady_mode_line())
    q = isempty(WARM_SOURCE) ? PBCav.steady_coarse_start!(st, MESH, BLOCKS, bc, cfg, fs, pv; work=w, wall_cap=0.25*k["PB_WALL_CAP"], max_steps=MAXS,
            steady_tol=k["PB_STEADY_TOL"], turb_steady_tol=k["PB_TURB_STEADY_TOL"], on_step=coarse_step, stop_requested=cancel_requested) :
        (used=false, why="a saved flow at a near incidence", cells=0, steps=0, krylov=0, wall=0.0, CL=NaN, CD=NaN)
    println(PBCav.coarse_start_line(q)); flush(stdout); q
else
    nothing
end
const R = try
    STEADY_MODE ?
        PBCav.freeair_steady!(st, MESH, bc, cfg, fs; wall_cap=max(1.0, k["PB_WALL_CAP"] - (time() - T_MARCH)), vortex=pv, max_steps=MAXS,
                       steady_tol=k["PB_STEADY_TOL"], turb_steady_tol=k["PB_TURB_STEADY_TOL"], history=hio, work=w,
                       on_step=app_step,CONTROL_KW...) :
        PBCav.freeair_run!(st, MESH, bc, cfg, fs; wall_cap=k["PB_WALL_CAP"], vortex=pv, max_steps=MAXS,
                       steady_tol=k["PB_STEADY_TOL"], turb_steady_tol=k["PB_TURB_STEADY_TOL"], history=hio, work=w,
                       on_step=app_step,CONTROL_KW...)
finally""",
"for (key, v) in collect(result)\n    v isa AbstractFloat"=>
"""
if STEADY_MODE
    result["march"] = "steady"; result["krylov_iterations"] = R.steady.krylov; result["closing_steps"] = R.steady.closing
    result["steady_restarts"] = R.steady.restarts
    for f in (:used, :why, :cells, :steps, :krylov, :wall)
        result["coarse_start_" * string(f)] = getproperty(COARSE_START, f)
    end
end
for (key, v) in collect(result)
    v isa AbstractFloat""")
