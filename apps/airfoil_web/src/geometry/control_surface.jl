# A plain control surface (aileron, elevator, rudder, plain flap) on any section: the rear part turned about a hinge, the gap sealed.
# The control turns as a rigid body. Its nose is round about the hinge and touches both surfaces of the section, so its radius is the hinge's distance
# from the surface: turning carries the nose along itself, and the part of it that comes into view closes the opening side without a corner. On the
# other side the control's surface moves into the fixed part, and the outline follows whichever lies outside.
# The request names the section and `control` = {hinge, angle_deg, height}; the server builds the deflected outline once, so every solver runs the same
# shape, and keeps the section itself as `base`, so that a saved study opens with the section and the control as they were entered.
module ControlSurface
using Printf
using ..AirfoilJXBackend
const JX = AirfoilJXBackend.JXfoil
"The control is offered with these solvers; the others have not been tried on a section with corners at a hinge."
const BACKENDS = ("lowspeed", "jxfoil", "xfoil")
const HINGE = (0.4, 0.95); const ANGLE = 60.0
"Nodes that the outline has at least before the control is turned, and points on the arc that closes the opening side."
const NODES = 401; const ARC = 24

_number(c, key, default) = (v = get(c, key, default); v isa Real && !(v isa Bool) && isfinite(v) ? Float64(v) : throw(ArgumentError("control.$key must be a number")))
"The control of a request: nothing, or its hinge station (chords), angle (degrees, trailing edge down positive) and hinge height (0 lower surface, 1 upper)."
function settings(control)
    control === nothing && return nothing
    control isa AbstractDict || throw(ArgumentError("control must be a map"))
    all(k -> String(k) in ("hinge", "angle_deg", "height"), keys(control)) || throw(ArgumentError("control has hinge, angle_deg and height only"))
    hinge = _number(control, "hinge", 0.75); angle = _number(control, "angle_deg", nothing); height = _number(control, "height", 0.5)
    HINGE[1] <= hinge <= HINGE[2] || throw(ArgumentError("The control's hinge must lie between $(HINGE[1]) and $(HINGE[2]) chord"))
    abs(angle) <= ANGLE || throw(ArgumentError("The control's angle must lie within ±$(round(Int, ANGLE)) degrees"))
    0 <= height <= 1 || throw(ArgumentError("The hinge height must lie between 0 (lower surface) and 1 (upper surface)"))
    Dict{String,Any}("hinge"=>hinge, "angle_deg"=>angle, "height"=>height)
end

"The outline with nodes added on its own spline between the given ones (which all stay), so that the corner at the hinge stays local."
function refined(x, y; nodes=NODES)
    m = cld(nodes - 1, length(x) - 1); m == 1 && return collect(Float64, x), collect(Float64, y)
    s, xs, ys = JX._geom_spline(x, y); X = Float64[]; Y = Float64[]
    for i in 1:length(x)-1, k in 0:m-1
        k > 0 && s[i+1] == s[i] && continue
        t = s[i] + (s[i+1] - s[i])*k/m; push!(X, k == 0 ? x[i] : JX._seval(t, x, xs, s)); push!(Y, k == 0 ? y[i] : JX._seval(t, y, ys, s))
    end
    push!(X, x[end]); push!(Y, y[end]); X, Y
end

"The nodes without those that lie on their neighbour: about a hinge on the surface itself the closing arc is a point."
function distinct(x, y; nearest=1e-7)
    keep = [1]
    for i in 2:length(x)-1; hypot(x[i] - x[keep[end]], y[i] - y[keep[end]]) > nearest && push!(keep, i); end
    hypot(x[end] - x[keep[end]], y[end] - y[keep[end]]) > nearest || pop!(keep)
    push!(keep, length(x)); x[keep], y[keep]
end

"""
The control's nose, turned with it: the hinge (x, y), the radius of curvature on each side (the hinge's distance from that surface of the section) and, to
be drawn, the nose's line on each side from where it touches the surface to its foremost point.
"""
function nose(foil, control)
    x, y = JX._ensure_counterclockwise(Float64.(foil.x), Float64.(foil.y)); x, y = refined(x, y)
    q = JX.flap_nose(JX.Airfoil(foil.name, x, y), minimum(x) + control["hinge"]*(maximum(x) - minimum(x)); yhinge=control["height"])
    line(r, foot, front) = (a = atan(foot[2] - q.hinge[2], foot[1] - q.hinge[1]); t = [a + (front - a)*k/ARC - deg2rad(control["angle_deg"]) for k in 0:ARC];
        r <= 1e-6 ? Dict("x"=>Float64[], "y"=>Float64[]) : Dict("x"=>q.hinge[1] .+ r .* cos.(t), "y"=>q.hinge[2] .+ r .* sin.(t)))
    Dict{String,Any}("station"=>control["hinge"], "angle_deg"=>control["angle_deg"], "height"=>control["height"], "hinge"=>[q.hinge...],
        "radius_upper"=>q.upper_radius, "radius_lower"=>q.lower_radius, "nose_upper"=>line(q.upper_radius, q.upper_foot, pi), "nose_lower"=>line(q.lower_radius, q.lower_foot, -pi))
end

"The arc length on a section's spline at the point nearest to `p`."
function station(x, y, s, xs, ys, p)
    off(t) = hypot(JX._seval(t, x, xs, s) - p[1], JX._seval(t, y, ys, s) - p[2])
    k = argmin(hypot.(x .- p[1], y .- p[2])); a, b = s[max(k - 1, 1)], s[min(k + 1, length(s))]
    for _ in 1:80; c, d = a + (b - a)/3, b - (b - a)/3; off(c) < off(d) ? (b = d) : (a = c); end
    (a + b)/2
end

"The distances, in chords, of the nodes on each side of a corner: a curve drawn through the outline then rounds it by no more than the first of them."
const CORNER = (2e-5, 6e-5, 1.8e-4, 5.4e-4, 1.6e-3)
"The section with nodes on its own spline on both sides of the points `at`; nodes that would lie almost on one of them give way."
function graded(x, y, at)
    s, xs, ys = JX._geom_spline(x, y); t = Float64[]
    for p in at
        c = station(x, y, s, xs, ys, p); k = clamp(searchsortedlast(s, c), 1, length(s) - 1); room = 0.7*(s[k+1] - s[k])
        for d in CORNER, sign in (-1, 1); d < room && s[1] < c + sign*d < s[end] && push!(t, c + sign*d); end
    end
    sort!(t); t = [v for (i, v) in enumerate(t) if i == 1 || v - t[i-1] > 5e-6]
    own = [i for i in eachindex(s) if i in (1, length(s)) || all(v -> abs(v - s[i]) > 1e-5, t)]
    u = vcat([(s[i], x[i], y[i]) for i in own], [(v, JX._seval(v, x, xs, s), JX._seval(v, y, ys, s)) for v in t]); sort!(u; by=first)
    [q[2] for q in u], [q[3] for q in u]
end

"The corner of the turned outline on the side that closes, and the same point on the control's own surface before it is turned."
function corner(X, Y, hinge, angle)
    turn(k) = (a = (X[k] - X[k-1], Y[k] - Y[k-1]); b = (X[k+1] - X[k], Y[k+1] - Y[k]); atan(a[1]*b[2] - a[2]*b[1], a[1]*b[1] + a[2]*b[2]))
    near = [k for k in 2:length(X)-1 if abs(X[k] - hinge[1]) < 0.15]; k = near[argmin(turn.(near))]
    u, v = X[k] - hinge[1], Y[k] - hinge[2]; s, c = sincosd(angle)
    (X[k], Y[k]), (hinge[1] + u*c - v*s, hinge[2] + u*s + v*c)
end

"The section with the control turned: an outline in the same axes, chord and incidence still those of the section itself."
function outline(foil, control)
    x, y = JX._ensure_counterclockwise(Float64.(foil.x), Float64.(foil.y)); x, y = refined(x, y)
    abs(maximum(x) - minimum(x) - 1) <= 0.02 || throw(ArgumentError("A control needs a section of unit chord"))
    angle = control["angle_deg"]; xh = minimum(x) + control["hinge"]*(maximum(x) - minimum(x))
    turn(a, b) = JX.deflect_flap(JX.Airfoil(foil.name, a, b), xh, angle; arc=:tangent, yhinge=control["height"], narc=ARC, merge=0.1)
    turned = try
        f = turn(x, y)
        if abs(angle) >= 1                                        # the corners get close nodes on both sides, twice: the first finds where they are
            q = JX.flap_nose(JX.Airfoil(foil.name, x, y), xh; yhinge=control["height"])
            open = angle > 0 ? (q.upper_radius, q.upper_foot) : (q.lower_radius, q.lower_foot)
            for _ in 1:2; f = turn(graded(x, y, [corner(f.x, f.y, q.hinge, angle)...; open[1] < 1e-6 ? [open[2]] : []])...); end
        end
        f
    catch err
        err isa ArgumentError || rethrow(); throw(ArgumentError("The control cannot be turned by $angle degrees on this section: " * err.msg))
    end
    X, Y = distinct(Float64.(turned.x), Float64.(turned.y))
    try; AirfoilJXBackend._validate_dat_contour(X, Y)
    catch err; err isa ArgumentError || rethrow(); throw(ArgumentError("The control turned by $(control["angle_deg"]) degrees does not give a valid section: " * err.msg)); end
    X, Y
end

"A readable name for the turned section, as a coordinate source."
function label(name, control)
    stem = replace(String(name), r"\.dat$"i => "", r"[/\\\p{Cc}]" => " "); tail = @sprintf(" control %+g deg at %gc.dat", control["angle_deg"], control["hinge"])
    while ncodeunits(stem) + ncodeunits(tail) > 128; stem = chop(stem); end
    stem * tail
end

"The section of a checked section record."
function section(base)
    if base["kind"] == "naca4"                                    # as many points as XFOIL gets from the same equations
        JX.naca4_airfoil(parse(Int, base["id"]); n=NODES)
    else
        AirfoilJXBackend.resolve_airfoil(base).airfoil
    end
end

"The coordinate source of `base` (a checked section record) with its control turned."
function source(base, control)
    foil = section(base)
    x, y = outline(foil, control); keep = Dict{String,Any}(base)
    base["kind"] == "uiuc" && !haskey(base, "coordinates") && (keep["coordinates"] = Dict("x"=>Float64.(foil.x), "y"=>Float64.(foil.y)))
    Dict{String,Any}("kind"=>"dat", "id"=>label(base["kind"] == "naca4" ? "NACA " * base["id"] : base["id"], control),
        "coordinates"=>Dict("x"=>x, "y"=>y), "control"=>control, "base"=>keep)
end
"The nose of a checked case's control, or nothing for a section without one."
nose(airfoil::AbstractDict) = haskey(airfoil, "control") ? nose(section(airfoil["base"]), airfoil["control"]) : nothing
"Its radius on the side that opens, in chords."
opening_radius(q) = q["angle_deg"] < 0 ? q["radius_lower"] : q["radius_upper"]
end
