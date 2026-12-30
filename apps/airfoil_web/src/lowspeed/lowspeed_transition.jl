# Where the low-speed CFD's boundary layer turns turbulent (request key lowspeed_transition; 24 Dec 2026).
const LOWSPEED_TRANSITIONS = ("turbulent", "predicted")

"""
"turbulent": SST from the leading edge. "predicted", the default since 25 Dec 2026 (steady mode only; a time march is turbulent): the boundary layer stays laminar up to a station on each side that the
solver finds from its own surface pressure while it converges (PB_SST_NCRIT, transition.jl), and from its wall friction as well once the pressure alone finds no rest (29 Dec 2026), on a section with a deflected control from the start (30 Dec 2026):
where N = ncrit in the e^N method, 0.9 chord at most. A layer that separates before that stays laminar for a short way behind it, in which N grows on. ncrit (request key, 9 by default) stands for the disturbances of the stream. This adds the choice to the settings of a point; "turbulent" leaves
them as they are.
"""
function lowspeed_transition!(settings::AbstractDict, flow::AbstractDict)
    choice = lowspeed_transition_choice(flow)
    choice in LOWSPEED_TRANSITIONS || throw(ArgumentError("lowspeed_transition must be turbulent or predicted"))
    choice == "turbulent" && return settings
    get(settings, "march", "time") == "steady" || throw(ArgumentError("lowspeed_transition = predicted needs the fast steady mode, which finds the transition points while it converges: use lowspeed_march = steady."))
    settings["transition"] = String(choice); settings["ncrit"] = _number(flow, "ncrit", 9.0; lo=0.01, hi=100.0)
    settings
end
"The boundary layer of a request; without one the time march, which cannot predict its transition, is turbulent from the nose."
lowspeed_transition_choice(flow::AbstractDict) = get(flow, "lowspeed_transition", lowspeed_march(flow) == "steady" ? "predicted" : "turbulent")
lowspeed_predicts_transition(ls) = get(ls, "transition", "turbulent") == "predicted"
"The solver's knob of the choice; none without it."
lowspeed_transition_knob!(knobs::AbstractDict, ls) = (lowspeed_predicts_transition(ls) && (knobs["PB_SST_NCRIT"] = @sprintf("%.6g", ls["ncrit"])); knobs)

const LOWSPEED_SEPARATIONS = ("standard", "corrected")
"""
The turbulence model near stall (request key lowspeed_separation). "standard", the default: SST as published in 2003. "corrected": the change that Griffin et al. (2026,
arXiv 2610.33268) make to it where the pressure rises strongly for the layer at the wall (PB_SST_SEPARATION, turbulence.jl): the flow leaves the wall earlier and the largest lift is
smaller. Unlike theirs it acts only over the section, not behind its trailing edge. An abrupt switch: near the stall the answer can depend on the flow a run starts from.
"""
function lowspeed_separation!(settings::AbstractDict, flow::AbstractDict)
    choice = get(flow, "lowspeed_separation", "standard")
    choice in LOWSPEED_SEPARATIONS || throw(ArgumentError("lowspeed_separation must be standard or corrected"))
    choice == "corrected" && (settings["separation"] = String(choice))
    settings
end
lowspeed_corrects_separation(ls) = get(ls, "separation", "standard") == "corrected"
"The solver's knob of the choice; none without it."
lowspeed_separation_knob!(knobs::AbstractDict, ls) = (lowspeed_corrects_separation(ls) && (knobs["PB_SST_SEPARATION"] = "griffin2026"); knobs)

const _LAMINAR_ENDS = Dict("amplification"=>"transition", "separation"=>"laminar separation", "limit"=>"the limit of 0.9 chord")
"What ended the laminar part of one side. A record with the place where the attached layer ended comes from a solver that follows the waves on behind it; older ones ended there."
function _laminar_end(q, side)
    how = q["$(side)_ends_at"]; at = get(q, "$(side)_attached_to", nothing)
    how == "separation" && at !== nothing ? @sprintf("transition behind laminar separation at %.4f", at) : _LAMINAR_ENDS[how]
end
"What the solver read its stations from. Records without the entry read the pressure alone."
_read_from(q) = get(q, "separation", "pressure") == "pressure" ? "surface pressure" : "surface pressure and wall friction"
"The laminar part that the solver found (result.toml, transition), for the result; nothing without one."
function lowspeed_laminar_part(meta)
    q = get(meta, "transition", nothing); q === nothing && return nothing
    d = Dict{String,Any}("upper"=>q["upper"], "lower"=>q["lower"], "upper_ends_at"=>_laminar_end(q, "upper"), "lower_ends_at"=>_laminar_end(q, "lower"),
        "ncrit"=>q["ncrit"], "moves"=>q["moves"], "upper_reading"=>q["upper_reading"], "lower_reading"=>q["lower_reading"], "source"=>"the CFD's own $(_read_from(q)), e^N method", "read_from"=>_read_from(q))
    haskey(q, "returned_to_step") && (d["returned_to_step"] = q["returned_to_step"]); d
end
lowspeed_turbulence(ls) = (lowspeed_predicts_transition(ls) ? "k-omega SST-2003m, laminar ahead of the predicted transition" : "fully turbulent k-omega SST-2003m") *
    (lowspeed_corrects_separation(ls) ? ", with the separation correction of Griffin et al. 2026" : "")
"""The result note on the model, and what a panel code's result can be compared with. The solver's reading of its final pressure differs from the stations in
use when the two do not settle on each other, which happens near laminar separation."""
function lowspeed_turbulence_note(ls, laminar=nothing)
    far = "freestream Tu $(round(100*ls["tu"]; sigdigits=3))%, mu_t/mu $(ls["mut_ratio"])." * (lowspeed_corrects_separation(ls) ? " With the separation correction of Griffin et al. (2026)." : "")
    laminar === nothing && return "Fully turbulent k-omega SST (SST-2003m; no transition model): $far"
    off = max(abs(laminar["upper"] - laminar["upper_reading"]), abs(laminar["lower"] - laminar["lower_reading"]))
    @sprintf("k-omega SST (SST-2003m), laminar up to x/c %.4f on the upper side (%s) and %.4f on the lower side (%s), predicted from the CFD's own %s at Ncrit %.3g: %s",
        laminar["upper"], laminar["upper_ends_at"], laminar["lower"], laminar["lower_ends_at"], get(laminar, "read_from", "surface pressure"), laminar["ncrit"], far) *
        (off > 0.01 ? @sprintf(" The final pressure asks for %.4f and %.4f instead: no settled pair was found, so the drag depends on the points by that much.", laminar["upper_reading"], laminar["lower_reading"]) : "") *
        (haskey(laminar, "returned_to_step") ? @sprintf(" No flow was found in which these points are fully settled: the result rests on the converged flow of step %d, whose points stand within %.4f chord of where its own flow puts them.", laminar["returned_to_step"], off) : "") *
        lowspeed_transition_caution(ls)
end
"The laminar layer of slower flows leaves the wall over a large part of the chord. At Re 2e5 the NACA 0012 did not settle in 900 steps, at 5e5 it did."
const LOWSPEED_PREDICTED_RE = 5e5
"A caution for a run with a predicted transition below that Reynolds number, else nothing."
lowspeed_transition_caution(ls) = lowspeed_predicts_transition(ls) && ls["reynolds"] < LOWSPEED_PREDICTED_RE ?
    " Below a Reynolds number of 500,000 the laminar flow leaves the wall in long bubbles, which this steady method does not describe well: the run can take long or not settle, and its loads are uncertain." : ""
lowspeed_comparison_note(ls) = lowspeed_predicts_transition(ls) ? "XFOIL comparisons should use free transition with the same Ncrit." : "XFOIL comparisons should use fixed transition near the leading edge."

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
