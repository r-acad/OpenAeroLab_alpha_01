# Where the low-speed CFD's boundary layer turns turbulent (request key lowspeed_transition; 24 Dec 2026).
"""
"turbulent", the default: SST from the leading edge. "predicted": the boundary layer stays laminar up to a station on each side (the solver's
PB_SST_LAMINAR), the first of
  - JXfoil's transition (e^N method, request key ncrit, 9 by default) on the section that the CFD runs, at the same incidence and Reynolds number;
  - the point where JXfoil's laminar layer separates: a steady laminar layer does not exist behind it;
  - LOWSPEED_LAMINAR_MAX chords.
The two usually bound the measured drag. NACA 0012 in Ladson's tunnel (NASA TM 4074), free transition, twelve points at 0, 10 and 15 degrees and Re 2e6 to 9e6:
mean drag error 21 % without a laminar part and 14 % with it; the measurement lies between the two in ten of the twelve.
"""
const LOWSPEED_TRANSITIONS = ("turbulent", "predicted")
const LOWSPEED_LAMINAR_MAX = 0.9
"The server's panel-solver step: (section file, alpha, reynolds, ncrit) -> (converged, message, upper=(transition, separation), lower=(...)) in chords."
const TRANSITION_PROVIDER = Ref{Any}(nothing)

"Add the request's choice to the settings of a point; the default leaves them as they are."
function lowspeed_transition!(settings::AbstractDict, flow::AbstractDict)
    choice = get(flow, "lowspeed_transition", "turbulent")
    choice in LOWSPEED_TRANSITIONS || throw(ArgumentError("lowspeed_transition must be turbulent or predicted"))
    choice == "turbulent" && return settings
    gurney_enabled(flow) && throw(ArgumentError("lowspeed_transition = predicted takes its points from JXfoil, which cannot model a Gurney flap: use turbulent with a flap."))
    settings["transition"] = String(choice); settings["ncrit"] = _number(flow, "ncrit", 9.0; lo=0.01, hi=100.0)
    settings
end

"The laminar part of one point: its record, kept in the settings for the result, and the solver's knob; nothing without one."
function lowspeed_laminar_nose!(ls::AbstractDict, foil::AbstractString, alpha::Real, log)
    get(ls, "transition", "turbulent") == "predicted" || return nothing
    TRANSITION_PROVIDER[] === nothing && throw(ArgumentError("lowspeed_transition = predicted needs JXfoil in the app server; this process has none. Restart run.cmd."))
    q = TRANSITION_PROVIDER[](foil, Float64(alpha), ls["reynolds"], ls["ncrit"])
    q.converged || throw(ErrorException(@sprintf("JXfoil gave no transition points at alpha %.4g degrees (%s); run this angle with lowspeed_transition = turbulent.", alpha, q.message)))
    side(s) = (x = [s.transition, s.separation, LOWSPEED_LAMINAR_MAX]; k = argmin(x); (max(0.0, x[k]), ("transition", "laminar separation", "the limit of $(LOWSPEED_LAMINAR_MAX) chords")[k]))
    (xu, wu), (xl, wl) = side(q.upper), side(q.lower)
    ls["laminar_nose"] = Dict{String,Any}("upper"=>xu, "lower"=>xl, "upper_ends_at"=>wu, "lower_ends_at"=>wl, "ncrit"=>ls["ncrit"], "source"=>"JXfoil, e^N method, on the CFD's section")
    _deliver_log(log, @sprintf("Laminar up to %.4f (upper side, %s) and %.4f chords (lower side, %s), from JXfoil at Ncrit %.3g.", xu, wu, xl, wl, ls["ncrit"]))
    @sprintf("%.6g,%.6g", xu, xl)
end
lowspeed_turbulence(ls) = haskey(ls, "laminar_nose") ? "k-omega SST-2003m, laminar ahead of the predicted transition" : "fully turbulent k-omega SST-2003m"
"The result note on the model, and what a panel code's result can be compared with."
function lowspeed_turbulence_note(ls)
    far = "freestream Tu $(round(100*ls["tu"]; sigdigits=3))%, mu_t/mu $(ls["mut_ratio"])."
    q = get(ls, "laminar_nose", nothing)
    q === nothing && return "Fully turbulent k-omega SST (SST-2003m; no transition model): $far"
    @sprintf("k-omega SST (SST-2003m), laminar up to x/c %.4f on the upper side (%s) and %.4f on the lower side (%s), predicted by JXfoil at Ncrit %.3g: %s ", q["upper"], q["upper_ends_at"], q["lower"], q["lower_ends_at"], q["ncrit"], far) *
        "Measured drag usually lies between this result and the fully turbulent one."
end
lowspeed_comparison_note(ls) = haskey(ls, "laminar_nose") ? "XFOIL comparisons should use free transition with the same Ncrit." : "XFOIL comparisons should use fixed transition near the leading edge."

"The points of a section file (Selig order) for a panel code, and its name: every s-th point, at most 401, with both trailing-edge points and the nose."
function _panel_points(f::AbstractString)
    x = Float64[]; y = Float64[]; name = ""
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
    # XFOIL's spline buffer overflows above a few hundred input points (SPLIND: array overflow at 1,201)
    n = length(x); s = max(1, cld(n - 1, 400)); ile = argmin(x)
    keep = sort!(unique(vcat(collect(1:s:n), [1, n, ile])))
    (; x=x[keep], y=y[keep], name=isempty(name) ? basename(f) : name, points=n, stride=s)
end
