include(joinpath(@__DIR__,"..","steady_solver","crlf_rep.jl"));const A=joinpath(ARGS[1],"apps","airfoil_web","src")
trendinc="""include(joinpath(@__DIR__, "lowspeed_trend.jl"))\n"""
rep(joinpath(A,"workers","lowspeed_worker.jl"),
"function start_state!()\n    path = get(CFG, \"warm_start\", nothing)"=>trendinc*"""
function check_saved(saved)                          # a saved state of the same case
    saved["commit"] == CFG["commit"] || error("solver commit differs")
    isempty(SOURCE_SHA) || get(saved,"source_sha256",nothing)==SOURCE_SHA || error("loaded solver source differs")
    saved["mesh_hashes"] == collect(BLOCKS.hashes) || error("mesh differs")
    saved["foil_sha256"] == FOIL_SHA || error("foil differs")
    saved["reynolds"] == k["PB_RE"] || error("Reynolds number differs")
    saved["tu"] == k["PB_SST_TU_INF"] || error("turbulence intensity differs")
    saved["mut_ratio"] == k["PB_SST_MUT_RATIO"] || error("freestream eddy viscosity differs")
end
"A sweep's angle in the steady mode: the trend of the two angles before it; `nothing` if there is none or it is refused."
function trend_start!()
    files = get(CFG, "trend_start", String[]); isempty(files) && return nothing
    try
        q = LowspeedTrend.trend_state!(st, files, k["PB_ALPHA"], PBCav.STATE_FIELDS, check_saved)
        PBCav.set_farfield!(bc, MESH, fs, q.gamma; backend=BACKEND)
        @printf("PB FREEAIR START: the trend of the angles %.3f and %.3f deg, Gamma %.6g\\n", q.from..., q.gamma)
        return q
    catch err
        println("PB FREEAIR START: the trend of the earlier angles refused (", sprint(showerror, err), "); using a fresh start")
        return nothing
    end
end
const TREND = trend_start!()
function start_state!()
    TREND === nothing || return TREND.gamma, NaN, NaN, ""
    path = get(CFG, "warm_start", nothing)""",
"""            saved["commit"] == CFG["commit"] || error("solver commit differs")
            isempty(SOURCE_SHA) || get(saved,"source_sha256",nothing)==SOURCE_SHA || error("loaded solver source differs")
            saved["mesh_hashes"] == collect(BLOCKS.hashes) || error("mesh differs")
            saved["foil_sha256"] == FOIL_SHA || error("foil differs")
            saved["reynolds"] == k["PB_RE"] || error("Reynolds number differs")
            saved["tu"] == k["PB_SST_TU_INF"] || error("turbulence intensity differs")
            saved["mut_ratio"] == k["PB_SST_MUT_RATIO"] || error("freestream eddy viscosity differs")
"""=>"            check_saved(saved)\n",
"# PB_MARCH=steady (the app's default since 23 Dec 2026; freeair_drive!'s own calls): a cold start first solves the coarsened mesh; a warm one starts from its state"=>
"# PB_MARCH=steady (the app's default since 23 Dec 2026; freeair_drive!'s own calls): a fresh start first solves the coarsened mesh; a saved state or a trend goes straight to this one",
"    q = isempty(WARM_SOURCE) ? PBCav.steady_coarse_start!("=>"    q = isempty(WARM_SOURCE) && TREND === nothing ? PBCav.steady_coarse_start!(",
"why=\"a saved flow at a near incidence\""=>"why=TREND === nothing ? \"a saved flow at a near incidence\" : \"the trend of the two angles before\"",
"\"gamma_kutta_start\"=>isempty(WARM_SOURCE) ? G0 : NaN,"=>"\"gamma_kutta_start\"=>isempty(WARM_SOURCE) && TREND === nothing ? G0 : NaN,",
"    \"warm_start_source\"=>WARM_SOURCE,\n"=>"    \"warm_start_source\"=>WARM_SOURCE, \"trend_from\"=>TREND === nothing ? Float64[] : TREND.from,\n")
rep(joinpath(A,"workers","lowspeed_ch_worker.jl"),
"function checked_warm_state!()\n    path = get(CFG, \"warm_start\", nothing)"=>trendinc*"""
function check_saved(saved)                          # a saved state of the same case
    saved["topology"] == "conformal_C_H_v1" || error("topology differs")
    saved["commit"] == CFG["commit"] || error("solver commit differs")
    isempty(SOURCE_SHA) || get(saved,"source_sha256",nothing)==SOURCE_SHA || error("loaded solver source differs")
    saved["mesh_hashes"] == collect(MESH_HASHES) || error("C-block mesh differs")
    saved["strip_hashes"] == [MESH_RESULT["strip_x_sha256"], MESH_RESULT["strip_y_sha256"]] || error("H-block mesh differs")
    saved["foil_sha256"] == FOIL_SHA || error("foil differs")
    saved["baffle"] == get(ENVK, "PB_BAFFLE", "") || error("baffle differs")
    saved["reynolds"] == k["PB_RE"] || error("Reynolds number differs")
    saved["tu"] == k["PB_SST_TU_INF"] || error("turbulence intensity differs")
    saved["mut_ratio"] == k["PB_SST_MUT_RATIO"] || error("eddy viscosity differs")
end
"A sweep's angle in the steady mode: the trend of the two angles before it; `nothing` if there is none or it is refused."
function trend_start!()
    files = get(CFG, "trend_start", String[]); isempty(files) && return nothing
    try
        q = LowspeedTrend.trend_state!(st, files, k["PB_ALPHA"], PBCav.STATE_FIELDS, check_saved)
        PBCav.set_farfield!(bc, MESH, fs, q.gamma; backend=BACKEND)
        @printf("PB FREEAIR START: the trend of the angles %.3f and %.3f deg, Gamma %.6g\\n", q.from..., q.gamma)
        return (source="", gamma=q.gamma, trend=q.from)
    catch err
        println("PB FREEAIR START: the trend of the earlier angles refused (", sprint(showerror, err), "); using a fresh start")
        return nothing
    end
end
function checked_warm_state!()
    path = get(CFG, "warm_start", nothing)""",
"""        saved["topology"] == "conformal_C_H_v1" || error("topology differs")
        saved["commit"] == CFG["commit"] || error("solver commit differs")
        isempty(SOURCE_SHA) || get(saved,"source_sha256",nothing)==SOURCE_SHA || error("loaded solver source differs")
        saved["mesh_hashes"] == collect(MESH_HASHES) || error("C-block mesh differs")
        saved["strip_hashes"] == [MESH_RESULT["strip_x_sha256"], MESH_RESULT["strip_y_sha256"]] || error("H-block mesh differs")
        saved["foil_sha256"] == FOIL_SHA || error("foil differs")
        saved["baffle"] == get(ENVK, "PB_BAFFLE", "") || error("baffle differs")
        saved["reynolds"] == k["PB_RE"] || error("Reynolds number differs")
        saved["tu"] == k["PB_SST_TU_INF"] || error("turbulence intensity differs")
        saved["mut_ratio"] == k["PB_SST_MUT_RATIO"] || error("eddy viscosity differs")
"""=>"        check_saved(saved)\n",
"        return (source=String(path), gamma=saved[\"gamma\"])"=>"        return (source=String(path), gamma=saved[\"gamma\"], trend=Float64[])",
"const WARM = checked_warm_state!()"=>"const WARM = something(trend_start!(), Some(checked_warm_state!()))",
"why=\"a saved flow at a near incidence\""=>"why=isempty(WARM.trend) ? \"a saved flow at a near incidence\" : \"the trend of the two angles before\"",
"\"start\"=>WARM === nothing ? START_TEXT : \"checked warm state\","=>"\"start\"=>WARM === nothing ? START_TEXT : isempty(WARM.trend) ? \"checked warm state\" : \"trend of the two angles before\",",
"    \"warm_start_source\"=>WARM === nothing ? \"\" : WARM.source,\n    \"start_mode\"=>WARM !== nothing ? \"warm\" :"=>
"    \"warm_start_source\"=>WARM === nothing ? \"\" : WARM.source, \"trend_from\"=>WARM === nothing ? Float64[] : WARM.trend,\n    \"start_mode\"=>WARM !== nothing ? (isempty(WARM.trend) ? \"warm\" : \"trend\") :")
rep(joinpath(A,"lowspeed","lowspeed_backend.jl"),
"dir; mesh_only::Bool=false, warm_start=nothing)\n    cfg = Dict{String,Any}(\"snapshot\"=>snap"=>"dir; mesh_only::Bool=false, warm_start=nothing, trend_start=String[])\n    cfg = Dict{String,Any}(\"snapshot\"=>snap",
"    warm_start === nothing || (cfg[\"warm_start\"] = String(warm_start))\n"=>"    warm_start === nothing || (cfg[\"warm_start\"] = String(warm_start))\n    isempty(trend_start) || (cfg[\"trend_start\"] = trend_start)\n",
"always runs in a process per angle.\n\"\"\"\nmutable struct LowspeedSweep\n    process::Any; owned::Any; input::Any; output::Any; snapshot::String; started::Float64\n    LowspeedSweep() = new(nothing, nothing, nothing, nothing, \"\", 0.0)\nend"=>
"always runs in a process per angle.
`trend` lists the folders of the latest two angles in a row that ended in a steady, qualified solution, the latest first (lowspeed_angle).
\"\"\"
mutable struct LowspeedSweep
    process::Any; owned::Any; input::Any; output::Any; snapshot::String; started::Float64; trend::Vector{String}
    LowspeedSweep() = new(nothing, nothing, nothing, nothing, \"\", 0.0, String[])
end",
"close_sweep!(::Nothing) = nothing\n"=>"""close_sweep!(::Nothing) = nothing

"The saved states an angle starts from: (a single one or nothing, those of a trend). The steady mode takes a single one only as a required
initial flow: a neighbour's state costs it more steps than a fresh start."
function _lowspeed_start(ls, warmdir, warm_required, sweep)
    warm = warmdir === nothing ? nothing : joinpath(warmdir, "state_checkpoint.jls")
    warm === nothing || isfile(warm) || (warm = nothing)
    warm_required && warm === nothing && throw(ArgumentError("The required saved initial-flow checkpoint is missing"))
    (warm_required || get(ls, "march", "time") != "steady") && return warm, String[]
    nothing, sweep === nothing || length(sweep.trend) < 2 ? String[] : [replace(joinpath(d, "state_checkpoint.jls"), '\\\\'=>'/') for d in sweep.trend]
end

\"\"\"
One angle of a low-speed job. In the steady mode an angle with two solved angles before it starts from their trend. If that does not end in a
steady, qualified solution, the angle is computed again from a fresh start, so a trend never costs a result; only a run that used up its time is not repeated.
\"\"\"
function lowspeed_angle(case, path, flow, alpha, dir, progress, log, warmdir=nothing; warm_required::Bool=false, sweep=nothing)
    point(; kw...) = _lowspeed_point(case, path, flow, alpha, dir, progress, log, warmdir; warm_required, kw...)
    sweep === nothing && return point()
    good(p) = _next_warm_start("lowspeed", p, dir, nothing, true) !== nothing
    result = joinpath(dir, "result.toml"); offered = length(sweep.trend) == 2
    p = try
        point(; sweep)
    catch
        AirfoilJobControl.check_cancelled()
        offered && !isfile(result) || (empty!(sweep.trend); rethrow())
        nothing
    end
    if offered && !good(p)
        AirfoilJobControl.check_cancelled()
        meta = isfile(result) ? TOML.parsefile(result) : Dict{String,Any}(); empty!(sweep.trend)
        if p === nothing || !isempty(get(meta, "trend_from", [])) && get(meta, "outcome", "") != "INCOMPLETE"
            _deliver_log(log, @sprintf("Alpha %.3f deg did not reach a steady solution from the trend of the angles before it; computing it again from a fresh start.", alpha))
            isfile(joinpath(dir, "solver.log")) && mv(joinpath(dir, "solver.log"), joinpath(dir, "solver_trend_start.log"); force=true)
            for f in ("result.toml", "state_checkpoint.jls", "state_checkpoint.pbrestart"); rm(joinpath(dir, f); force=true); end
            p = point(; sweep)
        end
    end
    good(p) ? (pushfirst!(sweep.trend, dir); length(sweep.trend) > 2 && pop!(sweep.trend)) : empty!(sweep.trend)
    p
end
""",
"""    warm = warmdir === nothing ? nothing : joinpath(warmdir, "state_checkpoint.jls")
    warm_required && (warm===nothing || !isfile(warm)) && throw(ArgumentError("The required saved initial-flow checkpoint is missing"))
    cfg = _lowspeed_input(snap, head, foil, ls, alpha, dir;
                          warm_start=warm !== nothing && isfile(warm) ? warm : nothing)
"""=>"""    warm_start, trend_start = _lowspeed_start(ls, warmdir, warm_required, sweep)
    cfg = _lowspeed_input(snap, head, foil, ls, alpha, dir; warm_start, trend_start)
""",
"        isempty(String(get(meta,\"warm_start_source\",\"\"))) ? \"Kutta potential-flow start.\" :\n"=>"""        !isempty(get(meta,"trend_from",[])) ? @sprintf("Started from the trend of the angles %.4g and %.4g degrees.", meta["trend_from"]...) :
        isempty(String(get(meta,"warm_start_source",""))) ? "Kutta potential-flow start." :
""")
rep(joinpath(A,"lowspeed","lowspeed_ch_backend.jl"),
"""    warm = warmdir === nothing ? nothing : joinpath(warmdir, "state_checkpoint.jls")
    warm_required && (warm===nothing || !isfile(warm)) && throw(ArgumentError("The required saved initial-flow checkpoint is missing"))
    warm !== nothing && isfile(warm) && (cfg["warm_start"] = warm)
"""=>"""    warm, trend = _lowspeed_start(ls, warmdir, warm_required, sweep)
    warm === nothing || (cfg["warm_start"] = warm); isempty(trend) || (cfg["trend_start"] = trend)
""",
"    startword = haskey(cfg,\"warm_start\") ? "=>"    startword = haskey(cfg,\"trend_start\") ? \"start from the trend of the two angles before (worker verifies compatibility)\" :\n        haskey(cfg,\"warm_start\") ? ",
"            (meta[\"start_mode\"] == \"warm\" ? \"Checked previous-angle state; the start is skipped for this point. \" :\n"=>
"            (meta[\"start_mode\"] == \"warm\" ? \"Checked previous-angle state; the start is skipped for this point. \" :\n             meta[\"start_mode\"] == \"trend\" ? @sprintf(\"Started from the trend of the angles %.4g and %.4g degrees. \", meta[\"trend_from\"]...) :\n",
"            (meta[\"start_mode\"] == \"warm\" ? \"The point vortex begins at the previous angle's circulation.\" :\n"=>
"            (meta[\"start_mode\"] == \"warm\" ? \"The point vortex begins at the previous angle's circulation.\" :\n             meta[\"start_mode\"] == \"trend\" ? \"The point vortex begins at the trend's circulation.\" :\n")
rep(joinpath(A,"backends","cfd_backend.jl"),
"backend == \"lowspeed\" ? _lowspeed_point(case,path,flow,alpha,dir,progress,log,warmdir;"=>"backend == \"lowspeed\" ? lowspeed_angle(case,path,flow,alpha,dir,progress,log,warmdir;")
