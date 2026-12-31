# The app's predicted-transition option (24 Dec 2026): apps/airfoil_web of the repository given.   edit_app.jl <repo>
include(joinpath(@__DIR__,"..","steady_solver","crlf_rep.jl"))
const A=joinpath(ARGS[1],"apps","airfoil_web");L=joinpath(A,"src","lowspeed")
rep(joinpath(L,"lowspeed_backend.jl"),
"\"lowspeed_cpl_restart\", \"lowspeed_turb_step_tol\"," => "\"lowspeed_cpl_restart\", \"lowspeed_transition\", \"lowspeed_turb_step_tol\",",
"    march == \"steady\" && (settings[\"march\"] = march)      # absent for the time march\n    settings\n" => "    march == \"steady\" && (settings[\"march\"] = march)      # absent for the time march\n    lowspeed_transition!(settings, flow)\n",
"    \"turbulence\"=>\"fully turbulent k-omega SST (SST-2003m)\", \"threads\"" => "    \"turbulence\"=>\"fully turbulent k-omega SST (SST-2003m); optionally laminar ahead of the predicted transition\", \"threads\"",
"    \"mach\"=>\"ignored (incompressible)\", \"resolutions\"" => "    \"transition_option\"=>Dict{String,Any}(\"request_key\"=>\"lowspeed_transition\", \"choices\"=>collect(LOWSPEED_TRANSITIONS), \"default\"=>\"turbulent\", \"needs\"=>\"JXfoil in the app server; no Gurney flap\"),\n    \"mach\"=>\"ignored (incompressible)\", \"resolutions\"",
"""    x = Float64[]; y = Float64[]; name = ""
    for line in eachline(f)
        v = split(strip(line))
        xy = length(v) >= 2 ? tryparse.(Float64, v[1:2]) : (nothing, nothing)
        if any(isnothing, xy)
            isempty(name) && !isempty(strip(line)) && (name = String(strip(line)))
            continue
        end
        push!(x, xy[1]); push!(y, xy[2])
    end
    length(x) >= 20 || throw(ArgumentError("the low-speed CFD section file has too few points"))
    x[1] > 0.5 || throw(ArgumentError("the low-speed CFD section file is not in Selig order"))
    # XFOIL's spline buffer overflows above a few hundred input points (SPLIND: array overflow at 1,201): keep every s-th
    # point of the same file, with both trailing-edge points and the leading-edge point, at most 401 points.
    n = length(x); s = max(1, cld(n - 1, 400)); ile = argmin(x)
    keep = sort!(unique(vcat(collect(1:s:n), [1, n, ile])))
    Dict{String,Any}("path"=>f, "sha256"=>bytes2hex(open(sha256, f)), "name"=>isempty(name) ? basename(f) : name,
        "x"=>x[keep], "y"=>y[keep], "file_points"=>n, "stride"=>s, "transform"=>meta["transform"],
        "label"=>"same closed-trailing-edge section as the low-speed CFD (\$(meta["transform"]))" *
                 (s > 1 ? "; every \$(s) of its \$(n) points (\$(length(keep)) points) for the panel codes" : ""))
""" => """    q = _panel_points(f)
    Dict{String,Any}("path"=>f, "sha256"=>bytes2hex(open(sha256, f)), "name"=>q.name,
        "x"=>q.x, "y"=>q.y, "file_points"=>q.points, "stride"=>q.stride, "transform"=>meta["transform"],
        "label"=>"same closed-trailing-edge section as the low-speed CFD (\$(meta["transform"]))" *
                 (q.stride > 1 ? "; every \$(q.stride) of its \$(q.points) points (\$(length(q.x)) points) for the panel codes" : ""))
""",
"    cfg = _lowspeed_input(snap, head, foil, ls, alpha, dir; warm_start, trend_start)\n" => "    cfg = _lowspeed_input(snap, head, foil, ls, alpha, dir; warm_start, trend_start)\n    nose = lowspeed_laminar_nose!(ls, foil, alpha, log); nose === nothing || (cfg[\"knobs\"][\"PB_SST_LAMINAR\"] = nose)\n",
"pressure-based incompressible, fully turbulent SST, Tu %.3g%%, mu_t/mu %.3g) %s; %s; wall cap %.0f s.\",\n                               head[1:min(8, end)], 100ls[\"tu\"]" => "pressure-based incompressible, %s, Tu %.3g%%, mu_t/mu %.3g) %s; %s; wall cap %.0f s.\",\n                               head[1:min(8, end)], lowspeed_turbulence(ls), 100ls[\"tu\"]",
"        \"Fully turbulent k-omega SST (SST-2003m; no transition model): freestream Tu \$(round(100*ls[\"tu\"]; sigdigits=3))%, mu_t/mu \$(ls[\"mut_ratio\"]). XFOIL comparisons should use fixed transition near the leading edge.\",\n" => "        lowspeed_turbulence_note(ls) * \" \" * lowspeed_comparison_note(ls),\n",
"            \"turbulence\"=>\"fully turbulent k-omega SST-2003m\", \"mesh\"" => "            \"turbulence\"=>lowspeed_turbulence(ls), (haskey(ls, \"laminar_nose\") ? (\"laminar_nose\"=>ls[\"laminar_nose\"],) : ())..., \"mesh\"")
rep(joinpath(L,"lowspeed_ch_backend.jl"),
"    march == \"steady\" && (cfgd[\"march\"] = march)\n" => "    march == \"steady\" && (cfgd[\"march\"] = march)\n    lowspeed_transition!(cfgd, flow)\n",
"    knobs = _lowspeed_ch_knobs(ls, gap)\n    isempty(geometry[\"change\"]) ||" => "    knobs = _lowspeed_ch_knobs(ls, gap)\n    nose = lowspeed_laminar_nose!(ls, foil, alpha, log); nose === nothing || (knobs[\"PB_SST_LAMINAR\"] = nose)\n    isempty(geometry[\"change\"]) ||",
"pressure-based incompressible, fully turbulent SST, Tu %.3g%%" => "pressure-based incompressible, %s, Tu %.3g%%",
"                               head[1:min(8, end)], snap, 100ls[\"tu\"]" => "                               head[1:min(8, end)], snap, lowspeed_turbulence(ls), 100ls[\"tu\"]",
"            \"turbulence\"=>\"fully turbulent k-omega SST-2003m\", \"mesh\"" => "            \"turbulence\"=>lowspeed_turbulence(ls), (haskey(ls, \"laminar_nose\") ? (\"laminar_nose\"=>ls[\"laminar_nose\"],) : ())..., \"mesh\"",
"        \"Fully turbulent k-omega SST (SST-2003m; no transition model): freestream Tu \$(round(100*ls[\"tu\"]; sigdigits=3))%, mu_t/mu \$(ls[\"mut_ratio\"]). \" *\n" => "        lowspeed_turbulence_note(ls) * \" \" *\n")
rep(joinpath(A,"src","backends","cfd_backend.jl"),
"include(joinpath(@__DIR__,\"..\",\"lowspeed\",\"lowspeed_backend.jl\"))\n" => "include(joinpath(@__DIR__,\"..\",\"lowspeed\",\"lowspeed_backend.jl\"))\ninclude(joinpath(@__DIR__,\"..\",\"lowspeed\",\"lowspeed_transition.jl\"))\n")
rep(joinpath(A,"src","server.jl"),
"CFDBackend.STREAMLINE_PROVIDER[] = streamline_paths_for\n" => """CFDBackend.STREAMLINE_PROVIDER[] = streamline_paths_for
\"\"\"JXfoil's transition and laminar separation on the low-speed CFD's own section file, in chords (lowspeed_transition.jl). The separation is where the
friction reaches zero ahead of the transition, behind the stagnation point; Inf when the layer stays attached.\"\"\"
function transition_points_for(path::AbstractString, alpha::Float64, reynolds::Real, ncrit::Real)
    s = CFDBackend._panel_points(path)
    p = AirfoilJXBackend.solve_point(AirfoilJXBackend.JXfoil.Airfoil(s.name, s.x, s.y), alpha; reynolds, ncrit)
    side(q) = (xt = something(q["transition_x"], 1.0); a = nothing; xs = Inf;       # a: the last station with friction, (x, cf)
        for (x, cf) in zip(q["x"], q["cf"])
            (x === nothing || cf === nothing) && continue
            cf > 0 ? (a = (x, cf)) : a !== nothing && x <= xt && (xs = a[1] + (x - a[1])*a[2]/(a[2] - cf); break)
        end; (transition=Float64(xt), separation=Float64(xs)))
    p["converged"] || return (converged=false, message=String(p["message"]), upper=nothing, lower=nothing)
    (converged=true, message="", upper=side(p["boundary_layer"]["upper"]), lower=side(p["boundary_layer"]["lower"]))
end
CFDBackend.TRANSITION_PROVIDER[] = transition_points_for
""")
