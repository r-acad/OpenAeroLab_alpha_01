# =====================================================================================================================
# mesh_refine_curve.jl -- the smooth refinement of a C-mesh (PB_MESH_REFINE=curve; 25 Dec 2026).
#
# `subdivide` (mesh_faces.jl) puts every new node at the midpoint of its neighbours. The section then stays the polygon of the
# generated mesh however often it is refined: with 192 surface cells the nose turns by 15 degrees at each of the first nodes, on
# every level, and the spacing keeps the generated mesh's jumps, now at every second node.
#
# Here the new nodes come from the four-point rule (Dyn, Gregory and Levin 1987): (9 (b + c) - (a + d))/16 for the node between b
# and c on a grid line ... a b c d ...; it is exact for a cubic in the index, so a line keeps its curvature and a spacing that
# grows by r a cell grows by about sqrt(r) after one level. At the ends of a line, and at the trailing-edge corners, where the
# lines may turn, the one-sided rule (3a + 6b - c)/8 is used. Then every new wall node is put on the section's own curve (the
# generator's: `_cr_eval` on the section file's points), at the arc length the same rule gives; its column moves with it, less
# and less away from the wall. The existing nodes stay where they are, bit for bit, as in `subdivide`: the levels are nested.
#
# The strip block behind a finite base gets the same rule. Its sides are the C block's wake lines node for node; the rule is
# symmetric, so the two blocks still share their nodes bit for bit (checked).
# =====================================================================================================================

"The node between b and c by the four-point rule. Symmetric in the direction of the line, bit for bit."
@inline _four_point(a, b, c, d) = (9.0*(b + c) - (a + d))/16.0
"The node between a and b, at the end a of a line."
@inline _end_point(a, b, c) = (3.0a + 6.0b - c)/8.0

"""
    refine_line(v, breaks) -> the 2n - 1 nodes of a line of n

`breaks` (sorted, with 1 and n) are the nodes at which the line may turn: the rule does not reach across them.
"""
function refine_line(v::AbstractVector{Float64}, breaks::Vector{Int})
    n = length(v); f = zeros(2n - 1)
    f[1:2:end] .= v
    for (a, b) in zip(breaks[1:end-1], breaks[2:end]), k in a:b-1
        f[2k] = b - a < 2 ? 0.5*(v[k] + v[k+1]) :
                k == a ? _end_point(v[a], v[a+1], v[a+2]) :
                k == b - 1 ? _end_point(v[b], v[b-1], v[b-2]) : _four_point(v[k-1], v[k], v[k+1], v[k+2])
    end
    f
end
_refine_i(X, breaks) = reduce(hcat, [refine_line(X[:, j], breaks) for j in axes(X, 2)])
_refine_j(X) = permutedims(_refine_i(permutedims(X), [1, size(X, 2)]))

"The generator's surface curve of a section: its points and their arc length."
struct SectionCurve
    x::Vector{Float64}; y::Vector{Float64}; s::Vector{Float64}
end
function section_curve(path::AbstractString)
    af = CMeshGen.read_airfoil_dat(path)
    x = Float64.(af.x); y = Float64.(af.y)
    SectionCurve(x, y, CMeshGen._arclen(x, y))
end
(c::SectionCurve)(s) = CMeshGen._cr_eval(c.x, c.y, c.s, s)

"""
Arc length of the curve's point nearest to (x, y), at or after `from`, and the distance to it: from `guess`, steps along the tangent until
they no longer change the arc length. Along the wall the guess is the node before plus the distance to it. (The nearest of the file's
points is no guess: near a thin trailing edge it can lie on the other surface.)
"""
function nearest_arc(c::SectionCurve, x, y, guess, from=0.0)
    s = clamp(guess, from, c.s[end]); h = 1e-7*c.s[end]
    for _ in 1:60
        a = max(s - h, 0.0); b = min(s + h, c.s[end]); (pa, qa) = c(a); (pb, qb) = c(b); (p, q) = c(s)
        tx = (pb - pa)/(b - a); ty = (qb - qa)/(b - a)
        t = clamp(s + ((x - p)*tx + (y - q)*ty)/(tx^2 + ty^2), from, c.s[end])
        abs(t - s) <= 1e-15 && break
        s = t
    end
    (p, q) = c(s)
    s, hypot(p - x, q - y)
end

"""
    nose_interval(c::SectionCurve, share)

The surface interval at the nose for PB_MESH_LE_DS=nose:<share>: that share of the smallest radius of the generator's curve near the leading edge,
between 0.0002 and 0.002 chord. The radius is that of the circle through three points of the curve, 0.00025 chord apart.
"""
function nose_interval(c::SectionCurve, share::Real)
    s0 = c.s[argmin(c.x)]; h = 2.5e-4; r = Inf; at(q) = c(clamp(q, 0.0, c.s[end]))
    for q in range(s0 - 0.03, s0 + 0.03; length=601)
        a = at(q - h); b = at(q); d = at(q + h); area2 = abs((b[1] - a[1])*(d[2] - a[2]) - (b[2] - a[2])*(d[1] - a[1]))
        area2 > 0 && (r = min(r, hypot((b .- a)...)*hypot((d .- b)...)*hypot((d .- a)...)/(2area2)))
    end
    clamp(share*r, 2e-4, 2e-3)
end

"The movement of a new wall node fades over this distance from the wall, chords."
const REFINE_FADE = 0.05

"""
    refine_curve(b::CBlocks, curve::SectionCurve, k=1) -> (blocks, record)

`k` levels of the smooth refinement. The counts, the outer kinds and the generated mesh's hashes are `subdivide`'s. `record` has, per level, the
largest distance of an existing wall node from the curve, and of a new one before it was put there. A wall that is not the
section's (further from it than 1e-6 chord) is refused.
"""
function refine_curve(b::CBlocks, curve::SectionCurve, k::Integer=1)
    k >= 0 || throw(ArgumentError("refinement count must be >= 0 (got $k)"))
    record = NamedTuple[]
    for _ in 1:k
        w = b.NIW+1:b.NIW+b.NIF+1                                # the wall nodes
        s = zeros(length(w)); off = 0.0; from = 0.0
        for (m, i) in enumerate(w)
            guess = m == 1 ? 0.0 : from + hypot(b.X[i, 1] - b.X[i-1, 1], b.Y[i, 1] - b.Y[i-1, 1])
            s[m], d = nearest_arc(curve, b.X[i, 1], b.Y[i, 1], guess, from); off = max(off, d); from = s[m]
        end
        off <= 1e-6 || throw(ArgumentError(@sprintf("PB_MESH_REFINE=curve: a wall node is %.2e c from the section's curve", off)))
        all(diff(s) .> 0) || throw(ArgumentError("PB_MESH_REFINE=curve: the wall nodes are not in order along the section's curve"))
        breaks = [1, first(w), last(w), b.NI + 1]
        X = _refine_i(b.X, breaks); Y = _refine_i(b.Y, breaks)
        sf = refine_line(s, [1, length(s)]); moved = 0.0
        for m in 1:length(s)-1
            i = 2*(first(w) + m - 1)                             # the new node's column
            px, py = curve(sf[2m]); ex = px - X[i, 1]; ey = py - Y[i, 1]
            moved = max(moved, hypot(ex, ey)); d = 0.0; x0 = X[i, 1]; y0 = Y[i, 1]
            X[i, 1] = px; Y[i, 1] = py
            for j in 2:size(X, 2)
                x = X[i, j]; y = Y[i, j]; d += hypot(x - x0, y - y0); x0 = x; y0 = y
                d < REFINE_FADE || break
                t = d/REFINE_FADE; f = (1 - t)^2*(1 + 2t)
                X[i, j] = x + f*ex; Y[i, j] = y + f*ey
            end
        end
        X = _refine_j(X); Y = _refine_j(Y); st = b.NS > 0
        Xs = st ? _refine_j(_refine_i(b.Xs, [1, b.NIs + 1])) : zeros(0, 0)
        Ys = st ? _refine_j(_refine_i(b.Ys, [1, b.NIs + 1])) : zeros(0, 0)
        c = CBlocks(b.label, 2b.NI, 2b.NJ, 2b.NIW, 2b.NIF, X, Y, repeat(b.kind, inner=2), 2b.NIs, 2b.NS, Xs, Ys, b.level + 1, b.hashes)
        st && (_strip_joined(c) || error("PB_MESH_REFINE=curve: the strip's sides are not the C block's wake lines"))
        push!(record, (; level=c.level, wall_offset=off, wall_move=moved)); b = c
    end
    b, record
end

"The strip's two sides are the C block's wake lines, node for node."
function _strip_joined(b::CBlocks)
    lo = b.NIW + 1; up = b.NIW + b.NIF + 1
    all(st -> b.Xs[st, 1] == b.X[lo+1-st, 1] && b.Ys[st, 1] == b.Y[lo+1-st, 1] &&
              b.Xs[st, end] == b.X[up-1+st, 1] && b.Ys[st, end] == b.Y[up-1+st, 1], 1:b.NIs+1)
end

"""
    refine_blocks(b, vals, call) -> blocks

The mesh's levels as the knobs ask: PB_MESH_LEVEL of them, by PB_MESH_REFINE (midpoint: `subdivide`, the default; curve: above, with its receipt).
"""
function refine_blocks(b::CBlocks, vals::AbstractDict, call::CMeshCall)
    k = vals["PB_MESH_LEVEL"]
    (vals["PB_MESH_REFINE"] === :curve && k > 0) || return subdivide(b, k)
    # the rule would round the corners of a tunnel between inlet and walls; a free-air boundary has none that matter
    vals["PB_DOMAIN"] === :freeair || throw(ArgumentError("PB_MESH_REFINE=curve is for free air (PB_DOMAIN=freeair)"))
    c, rec = refine_curve(b, section_curve(foil_path(call)), k)
    println("PB MESH REFINE: curve, ", join([@sprintf("level %d: existing wall nodes within %.1e c of the section, new ones moved by at most %.1e c", r.level, r.wall_offset, r.wall_move) for r in rec], "; "),
            "; largest turn of the wall at a node ", @sprintf("%.2f", wall_turn(c)), " deg")
    c
end

"The largest angle between consecutive wall faces, degrees."
function wall_turn(b::CBlocks)
    w = b.NIW+1:b.NIW+b.NIF+1; x = b.X[w, 1]; y = b.Y[w, 1]
    a = atand.(diff(y), diff(x)); maximum(abs(rem(a[k+1] - a[k], 360, RoundNearest)) for k in 1:length(a)-1)
end
