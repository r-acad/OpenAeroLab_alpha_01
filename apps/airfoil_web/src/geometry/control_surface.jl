# A plain control surface (aileron, elevator, rudder, plain flap) on any section: the rear part turned about a hinge, the gap sealed.
# The control turns as a rigid body. On the side that opens its nose is a circle about the hinge that touches the surface, so its radius is the hinge's
# distance from that surface: turning carries the nose along itself, and the part of it that comes into view closes that side without a corner. On the
# other side the control's surface moves into the fixed part, and the outline follows whichever lies outside: one corner. With the hinge midway the nose
# is one circle for both directions. Off the middle the two radii differ, and when the surface nearer the hinge is the one that opens, the larger nose of
# the other side comes out through that surface once the control is turned far enough, and has to be cut back. The nose in view is always round: a hinge on the
# surface that opens, or nearer to it than ROUND, would leave a corner there and is refused.
# The request names the section and `control` = {hinge, angle_deg, height}; the server builds the deflected outline once, so every solver runs the same
# shape, and keeps the section itself as `base`, so that a saved study opens with the section and the control as they were entered.
module ControlSurface
using Printf
using ..AirfoilJXBackend
const JX = AirfoilJXBackend.JXfoil
"The control is offered with these solvers; the others have not been tried on a section with corners at a hinge."
const BACKENDS = ("lowspeed", "jxfoil", "xfoil")
const HINGE = (0.4, 0.95); const ANGLE = 60.0
"The least distance of the hinge from the surface that opens, as a share of its distances from both: the nose in view is a circle of that radius, and a hinge on the surface has none."
const ROUND = 0.1
"Nodes that the outline has at least before the control is turned, and intervals on the arc that closes the opening side (fewer on a tiny nose: none shorter than 2e-5 chords, but for the last four)."
const NODES = 401; const ARC = 24; const SHOWN = 20.0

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
    angle == 0 || (angle > 0 ? 1 - height : height) >= ROUND - 1e-9 || throw(ArgumentError("The control would have no round nose: its hinge lies on the $(angle > 0 ? "upper" : "lower") surface, or too close to it, and that side opens. " *
        (angle > 0 ? "With the trailing edge down the hinge height must be at most $(1 - ROUND)" : "With the trailing edge up the hinge height must be at least $ROUND")))
    Dict{String,Any}("hinge"=>hinge, "angle_deg"=>angle, "height"=>height)
end

"The control of an older study, with a hinge too close to the surface that opens moved to the nearest height that gives a round nose; and the height it had, or nothing when it stays as it is."
function made_round(control)
    angle = get(control, "angle_deg", nothing); height = get(control, "height", 0.5)
    angle isa Real && height isa Real && !(height isa Bool) && angle != 0 && 0 <= height <= 1 && (angle > 0 ? 1 - height : height) < ROUND - 1e-9 || return control, nothing
    merge(control, Dict("height"=>angle > 0 ? 1 - ROUND : ROUND)), height
end

"The outline that an earlier version made of the same section and control may lie this far from today's, in chords (the first version of the control: 6.5e-4; another section: some 3e-2)."
const SAME_SHAPE = 2e-3
"The greatest distance of a node of one closed outline from the line of the other, both ways."
function gap(a, b)
    away(p, q) = maximum(zip(p...)) do (u, v)
        minimum(eachindex(q[1])) do k
            j = mod1(k + 1, length(q[1])); x, y = q[1][k], q[2][k]; dx, dy = q[1][j] - x, q[2][j] - y; l = dx^2 + dy^2
            t = l > 0 ? clamp(((u - x)*dx + (v - y)*dy)/l, 0, 1) : 0.0; hypot(u - x - t*dx, v - y - t*dy)
        end
    end
    max(away(a, b), away(b, a))
end

"The outline with nodes added on its own spline between the given ones (which all stay), so that the corner at the hinge stays local: `nodes` in all at least, and no interval longer than `longest`."
function refined(x, y; nodes=NODES, longest=0.0085)
    share = cld(nodes - 1, length(x) - 1); parts = [max(share, ceil(Int, hypot(x[i+1] - x[i], y[i+1] - y[i])/longest - 1e-9)) for i in 1:length(x)-1]; all(==(1), parts) && return collect(Float64, x), collect(Float64, y)
    s, xs, ys = JX._geom_spline(x, y); X = Float64[]; Y = Float64[]
    for i in 1:length(x)-1, k in 0:parts[i]-1
        k > 0 && s[i+1] == s[i] && continue
        t = s[i] + (s[i+1] - s[i])*k/parts[i]; push!(X, k == 0 ? x[i] : JX._seval(t, x, xs, s)); push!(Y, k == 0 ? y[i] : JX._seval(t, y, ys, s))
    end
    push!(X, x[end]); push!(Y, y[end]); X, Y
end

"The nodes without those that lie on their neighbour."
function distinct(x, y; nearest=2e-6)
    keep = [1]
    for i in 2:length(x)-1; hypot(x[i] - x[keep[end]], y[i] - y[keep[end]]) > nearest && push!(keep, i); end
    hypot(x[end] - x[keep[end]], y[end] - y[keep[end]]) > nearest || pop!(keep)
    push!(keep, length(x)); x[keep], y[keep]
end

"The section with the control turned, the hinge with the control's nose on each side (JXfoil's `flap_nose`), and the outline's corner on the side that closes (the hinge for a control that is not turned)."
function deflected(foil, control)
    x, y = JX._ensure_counterclockwise(Float64.(foil.x), Float64.(foil.y)); x, y = refined(x, y); angle = control["angle_deg"]; xh = minimum(x) + control["hinge"]*(maximum(x) - minimum(x))
    q = JX.flap_nose(JX.Airfoil(foil.name, x, y), xh; yhinge=control["height"]); r, foot = angle > 0 ? (q.upper_radius, q.upper_foot) : (q.lower_radius, q.lower_foot)
    narc = clamp(ceil(Int, r*abs(deg2rad(angle))/2e-5), 4, ARC)
    turn(a, b) = JX.deflect_flap(JX.Airfoil(foil.name, a, b), xh, angle; arc=:tangent, yhinge=control["height"], narc, merge=0.1)
    f = turn(x, y); angle == 0 && return f, q, q.hinge
    c = corner(f.x, f.y, x, y, q.hinge, angle); abs(angle) < 1 && return f, q, c[1]
    x, y = graded(x, y, [c..., foot]); f = turn(x, y)                                   # close nodes on both sides of the corner and of the ends of the nose's arc
    f, q, corner(f.x, f.y, x, y, q.hinge, angle)[1]
end

"Whether the closed outline (X, Y) contains the point (u, v)."
contains(X, Y, u, v) = isodd(count(k -> (j = mod1(k + 1, length(X)); (Y[k] > v) != (Y[j] > v) && u < X[k] + (v - Y[k])*(X[j] - X[k])/(Y[j] - Y[k])), eachindex(X)))

"""
The control's nose, turned with it: the hinge (x, y), the radius of curvature on each side when that side opens (the hinge's distance from that surface of
the section), whether the nose of the side that closes has to be cut back for this turn, as it would come out of the section, the station that matters on each
side (of the hinge on the side that opens, of the outline's corner on the other), and, to be drawn, the nose's line on each side from where it touches the
surface to its foremost point (none for a side that is cut back). With the hinge nearer to one surface the smaller
circle runs through what the turn shows of it; a tangent and a rounding, which touches the larger circle from inside, close the nose.
"""
function nose(foil, control)
    f, q, c = deflected(foil, control); d = control["angle_deg"]; H = q.hinge
    place(r, t) = (H[1] .+ r .* cos.(t .- deg2rad(d)), H[2] .+ r .* sin.(t .- deg2rad(d))); foot_angle(foot) = atan(foot[2] - H[2], foot[1] - H[1])
    circle(r, foot, front, n) = (a = foot_angle(foot); place(r, [a + (front - a)*k/n for k in 0:n]))
    up, low = (q.upper_radius, q.upper_foot, pi), (q.lower_radius, q.lower_foot, -pi); closing, opening = d > 0 ? (low, up) : (up, low); at = d > 0 ? (H[1], c[1]) : (c[1], H[1])
    cut = d != 0 && closing[1] > 1.001opening[1] && !all(p -> contains(f.x, f.y, p...), zip(circle(closing[1] - 1e-5, closing[2], closing[3], 10ARC)...))
    none(side) = side[1] <= 1e-6 || cut && (side[3] > 0) == (d < 0)
    small, large = up[1] < low[1] ? (up, low) : (low, up); s = sign(small[3]); D = large[1] - small[1]; from, to = foot_angle(small[2]), foot_angle(large[2]) + 2pi*s     # s: the sense from the smaller circle's foot over the front to the larger one's
    shown = deg2rad(max(abs(d) + 10, SHOWN)); turn = clamp(s*(to - from) - shown - deg2rad(40), pi/2, deg2rad(130)); m = -cos(turn)/(1 - cos(turn))*D     # the angle of the rounding; its radius is the smaller circle's plus m
    function joined(side)
        side === large && return circle(large[1], large[2], from + s*(shown + turn) - 2pi*s, ARC)
        q = from + s*shown; e, t = (cos(q), sin(q)), (-s*sin(q), s*cos(q)); X = sqrt(max((D - m)^2 - m^2, 0)); c = X .* t .- m .* e       # the centre of the rounding, seen from the hinge
        v = vcat([(small[1]*cos(w), small[1]*sin(w)) for w in range(from, q; length=ARC ÷ 2 + 1)], [c .+ (small[1] + m) .* (cos(w), sin(w)) for w in range(q, q + s*turn; length=ARC ÷ 2)]); D > 1e-9 || deleteat!(v, ARC ÷ 2 + 2)
        ([H[1] + x*cosd(d) + y*sind(d) for (x, y) in v], [H[2] - x*sind(d) + y*cosd(d) for (x, y) in v])
    end
    line(side) = none(side) ? Dict("x"=>Float64[], "y"=>Float64[]) : Dict(zip(("x", "y"), none(up) || none(low) ? circle(side..., ARC) : joined(side)))
    Dict{String,Any}("station"=>control["hinge"], "angle_deg"=>d, "height"=>control["height"], "hinge"=>[H...], "station_upper"=>at[1], "station_lower"=>at[2],
        "radius_upper"=>q.upper_radius, "radius_lower"=>q.lower_radius, "cut_back"=>cut, "nose_upper"=>line(up), "nose_lower"=>line(low))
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

"""
The corner of the outline (X, Y) of the section (x, y) turned by `angle` on the side that closes, and the same point on the control's own surface before it is
turned. It is the first node that is not the section's own; or, with the hinge on that surface, the hinge, which does not move and may be one of the section's nodes.
"""
function corner(X, Y, x, y, hinge, angle)
    own = Set(zip(x, y)); fixed = [k for k in eachindex(X) if (X[k], Y[k]) in own]; k = angle > 0 ? last(fixed) : first(fixed)
    hypot(X[k] - hinge[1], Y[k] - hinge[2]) > 1e-9 && (k += angle > 0 ? 1 : -1)
    u, v = X[k] - hinge[1], Y[k] - hinge[2]; s, c = sincosd(angle)
    (X[k], Y[k]), (hinge[1] + u*c - v*s, hinge[2] + u*s + v*c)
end

"The section with the control turned: an outline in the same axes, chord and incidence still those of the section itself."
function outline(foil, control)
    abs(maximum(foil.x) - minimum(foil.x) - 1) <= 0.02 || throw(ArgumentError("A control needs a section of unit chord"))
    angle = control["angle_deg"]
    turned = try
        first(deflected(foil, control))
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
"The nose in words, for the run's log."
function words(q)
    up, low = q["radius_upper"], q["radius_lower"]; side = q["angle_deg"] < 0 ? "lower" : "upper"; r = opening_radius(q)
    abs(up - low) <= 1e-3*max(up, low) && return @sprintf("nose round about the hinge, radius %.3f %% c", 100up)
    q["angle_deg"] == 0 && return @sprintf("nose round about the hinge, radius %.3f %% c on the upper side, %.3f %% c on the lower", 100up, 100low)
    text = @sprintf("nose round about the hinge, radius %.3f %% c on the %s side, which opens", 100r, side)
    q["cut_back"] ? text * "; this turn needs the nose cut back on the other side" : text
end
end
