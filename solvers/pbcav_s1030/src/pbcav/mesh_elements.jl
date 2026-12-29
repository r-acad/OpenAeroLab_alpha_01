# =====================================================================================================================
# mesh_elements.jl -- THE MESH OF SEVERAL ELEMENTS, MADE FROM THEIR OUTLINES (29 Dec 2026; slats, slotted flaps).
#
# Round every element a block of wall rows with the strip of cells behind its thick trailing edge (the real base is kept: C+H), squeezed
# where another element is near; the strip of an element that another one follows bends along that one. Between the blocks and the far field
# graded triangles (mesh_triangles.jl), each cut into three cells of four sides, so that every cell of the mesh has four faces
# (mesh_hybrid.jl). The result is conforming: no interpolation anywhere, mass is kept to rounding.
#
#     main = element_outline(x, y); flap = in_slot(element_outline(xf, yf), trailing_edge(main), 35.0, 0.03, 0.012)
#     mesh = elements_mesh([main, flap]; label="flap 35")          # a HybridBlocks; lengths in reference chords, stream along x
#
# Order of the elements: from the front to the back. Points of an outline: from the LOWER corner of the trailing edge round the nose to the
# UPPER corner.
# =====================================================================================================================
module ElementMesh
using LinearAlgebra
using ..Triangles

# ---- the outline ---------------------------------------------------------------------------------------------------------
"""An element's outline from the lower corner of its trailing edge round the nose to the upper corner: cubic splines of the chord length t,
with second derivatives gx, gy at the knots; s, u: arc length and parameter, a fine table."""
struct ElementOutline
    t::Vector{Float64}
    x::Vector{Float64}
    y::Vector{Float64}
    gx::Vector{Float64}
    gy::Vector{Float64}
    s::Vector{Float64}
    u::Vector{Float64}
end

"Smoothing spline (Reinsch, Numer. Math. 10, 1967), the end points held: values and second derivatives at the knots."
function _reinsch(t, y, lam, slack)
    n = length(t); h = diff(t); R = SymTridiagonal([(h[i] + h[i+1])/3 for i in 1:n-2], [h[i]/6 for i in 2:n-2]); Q = zeros(n, n - 2)
    for j in 1:n-2; Q[j, j] = 1/h[j]; Q[j+1, j] = -1/h[j] - 1/h[j+1]; Q[j+2, j] = 1/h[j+1]; end
    w = copy(slack); w[1] = w[n] = 0.0; g = (Matrix(R) + lam*Q'*(w .* Q)) \ (Q'*y)
    y .- lam .* w .* (Q*g), [0; g; 0]
end

"""
    element_outline(x, y; tol=1e-4, slack) -> ElementOutline

The smoothest outline through the points within `tol` (root mean square; single points at the nose lie up to five times as far off). A point with `slack` s may lie sqrt(s) times as far off: for
tables rounded to few digits, whose waves would otherwise be meshed.
"""
function element_outline(x::AbstractVector{<:Real}, y::AbstractVector{<:Real}; tol::Real=1e-4, slack=ones(length(x)))
    length(x) == length(y) == length(slack) >= 5 || throw(ArgumentError("element_outline: x, y and slack need the same length, 5 or more"))
    all(isfinite, x) && all(isfinite, y) && all(>(0), slack) && tol > 0 || throw(ArgumentError("element_outline: finite points, a positive tolerance and positive slack are required"))
    x = Float64.(x); y = Float64.(y); t = [0; cumsum(hypot.(diff(x), diff(y)))]
    all(>(0), diff(t)) || throw(ArgumentError("element_outline: two successive points coincide"))
    y[end] > y[1] || throw(ArgumentError("element_outline: the points run from the lower corner of the trailing edge round the nose to the upper one, with a thick edge"))
    A = sum(x[i]*y[mod1(i + 1, end)] - x[mod1(i + 1, end)]*y[i] for i in eachindex(x)); A < 0 || throw(ArgumentError("element_outline: the points run the wrong way round"))
    lo, hi = 1e-16, 1e-2; X = x; Y = y; gx = gy = zeros(length(t))
    for _ in 1:60
        l = sqrt(lo*hi); X, gx = _reinsch(t, x, l, slack); Y, gy = _reinsch(t, y, l, slack)
        e = sqrt(sum((X .- x).^2 ./ slack)/length(x) + sum((Y .- y).^2 ./ slack)/length(y)); e > tol ? (hi = l) : (lo = l)
    end
    o = ElementOutline(t, X, Y, gx, gy, Float64[], Float64[])
    u = reduce(vcat, [collect(range(t[k], t[k+1]; length=201))[1:end-1] for k in 1:length(t)-1]); push!(u, t[end])
    p = [_at(o, v) for v in u]; s = [0; cumsum(hypot.(diff(first.(p)), diff(last.(p))))]
    ElementOutline(t, X, Y, gx, gy, s, u)
end
"The point (d = 0) or a derivative (1, 2) at the parameter u."
function _at(o::ElementOutline, u, d=0)
    k = clamp(searchsortedlast(o.t, u), 1, length(o.t) - 1); h = o.t[k+1] - o.t[k]; b = (u - o.t[k])/h; a = 1 - b
    f(v, g) = d == 0 ? a*v[k] + b*v[k+1] + ((a^3 - a)*g[k] + (b^3 - b)*g[k+1])*h*h/6 :
              d == 1 ? (v[k+1] - v[k])/h + ((1 - 3a^2)*g[k] + (3b^2 - 1)*g[k+1])*h/6 : a*g[k] + b*g[k+1]
    (f(o.x, o.gx), f(o.y, o.gy))
end
_param(o, s) = (k = clamp(searchsortedlast(o.s, s), 1, length(o.s) - 1); o.u[k] + (s - o.s[k])/(o.s[k+1] - o.s[k])*(o.u[k+1] - o.u[k]))
"The point at the arc length s."
at(o::ElementOutline, s) = _at(o, _param(o, s))
"The outward normal and the curvature (positive: convex) at the arc length s."
function frame(o::ElementOutline, s)
    u = _param(o, s); d = _at(o, u, 1); e = _at(o, u, 2); l = hypot(d...)
    ((-d[2]/l, d[1]/l), -(d[1]*e[2] - d[2]*e[1])/l^3)
end
polygon(o::ElementOutline; n=4000) = [at(o, o.s[end]*k/n) for k in 0:n]
"The lower corner of the trailing edge, from which gap and overlap are measured."
trailing_edge(o::ElementOutline) = at(o, 0.0)
"The largest distance of the outline from the middle of its trailing edge."
_chord(o) = (S = o.s[end]; lo = at(o, 0.0); up = at(o, S); maximum(p -> hypot(p[1] - (lo[1] + up[1])/2, p[2] - (lo[2] + up[2])/2), polygon(o)))

"Turned by `deg` (trailing edge down) about the origin, then moved by (dx, dy)."
function placed(o::ElementOutline, deg::Real, dx::Real, dy::Real)
    c, s = cosd(deg), sind(deg)
    ElementOutline(o.t, c .* o.x .+ s .* o.y .+ dx, -s .* o.x .+ c .* o.y .+ dy, c .* o.gx .+ s .* o.gy, -s .* o.gx .+ c .* o.gy, o.s, o.u)
end
"The highest point of the closed polygon P at the station x; that of its foremost or rearmost point when x lies ahead of it or behind."
function _top(P, x)
    y = -Inf; j = length(P)
    for i in eachindex(P); a = P[j]; b = P[i]; (a[1] - x)*(b[1] - x) <= 0 && a[1] != b[1] && (y = max(y, a[2] + (x - a[1])/(b[1] - a[1])*(b[2] - a[2]))); j = i; end
    isfinite(y) ? y : x < P[1][1] ? P[argmin(first.(P))][2] : P[argmax(first.(P))][2]
end

"""
    in_slot(o, te, deg, gap, overlap) -> ElementOutline

The element `o` turned by `deg` (trailing edge down) and placed below the point `te` (the trailing edge before it): its foremost point
`overlap` ahead of `te`, its nearest point `gap` away from it.
"""
function in_slot(o::ElementOutline, te, deg::Real, gap::Real, overlap::Real)
    gap > 0 || throw(ArgumentError("in_slot: the gap must be positive"))
    r = placed(o, deg, 0.0, 0.0); p = polygon(r); dx = te[1] - overlap - minimum(first, p); near = [q[2] for q in p if abs(q[1] + dx - te[1]) < 0.02]
    isempty(near) && throw(ArgumentError("in_slot: with the overlap $overlap no part of the element lies below the trailing edge"))
    d(dy) = minimum(hypot(q[1] + dx - te[1], q[2] + dy - te[2]) for q in p); hi = te[2] - maximum(near); d(hi) > gap && (hi = te[2] - _top(p, te[1] - dx)); lo = hi - 3gap - 0.1
    for _ in 1:60; m = (lo + hi)/2; d(m) > gap ? (lo = m) : (hi = m); end
    abs(d((lo + hi)/2) - gap) < 1e-9 || throw(ArgumentError("in_slot: with the overlap $overlap the element cannot be $gap from the trailing edge"))
    placed(o, deg, dx, (lo + hi)/2)
end

"""
    ahead_of(o, next, turn, gap, overlap) -> ElementOutline

The element `o` (a slat, given where it belongs with the slot shut) turned nose down by `turn` and placed ahead of the element `next`: its
trailing edge `overlap` behind the foremost point of `next`, above it, and `gap` away from it.
"""
function ahead_of(o::ElementOutline, next::ElementOutline, turn::Real, gap::Real, overlap::Real)
    gap > 0 || throw(ArgumentError("ahead_of: the gap must be positive"))
    r = placed(o, -turn, 0.0, 0.0); te = trailing_edge(r); q = polygon(next); X = minimum(first, q) + overlap
    d(y) = minimum(hypot(p[1] - X, p[2] - y) for p in q); lo = _top(q, X); hi = lo + 3gap + 0.1
    for _ in 1:60; m = (lo + hi)/2; d(m) > gap ? (hi = m) : (lo = m); end
    abs(d((lo + hi)/2) - gap) < 1e-9 || throw(ArgumentError("ahead_of: with the overlap $overlap the trailing edge cannot be $gap from the next element"))
    placed(o, -turn, X - te[1], (lo + hi)/2 - te[2])
end

# ---- the wall block of one element -----------------------------------------------------------------------------------------
"Nodes 0 to L with the spacing f(s), scaled to a whole (even) number of cells."
function _spread(f, L, even)
    N = 20000; u = range(0, L; length=N + 1); c = [0; cumsum([L/N/f((u[k] + u[k+1])/2) for k in 1:N])]
    n = max(2, even ? 2round(Int, c[end]/2) : round(Int, c[end])); c .*= n/c[end]
    q = [(k = clamp(searchsortedlast(c, Float64(m)), 1, N); u[k] + (m - c[k])/(c[k+1] - c[k])*(u[k+1] - u[k])) for m in 0:n]; q[end] = L
    q
end
"Values limited to the slope g along s, both ways."
function _limit!(v, s, g)
    for k in 2:length(v); v[k] = min(v[k], v[k-1] + g*(s[k] - s[k-1])); end
    for k in length(v)-1:-1:1; v[k] = min(v[k], v[k+1] + g*(s[k+1] - s[k])); end
    v
end
"Heights of n cells from h1 growing evenly to the total H."
function _layers(h1, H, n)
    n*h1 >= H && return collect(range(0, H; length=n + 1))
    h1*(3.0^n - 1)/2 < H && throw(ArgumentError("element_block: $n cells from the height $h1 to $H would grow more than threefold each: more rows are needed"))
    lo, hi = 1.0, 3.0; for _ in 1:80; r = (lo + hi)/2; h1*(r^n - 1)/(r - 1) > H ? (hi = r) : (lo = r); end
    r = (lo + hi)/2; d = [h1*(r^j - 1)/(r - 1) for j in 0:n]; d .*= H/d[end]
    d
end
_near(p, polys) = minimum(minimum(hypot(p[1] - q[1], p[2] - q[2]) for q in P) for P in polys; init=Inf)
"Does the closed polygon P hold the point q?"
_holds(P, q) = (c = false; j = length(P); for i in eachindex(P); a = P[i]; b = P[j]; (a[2] > q[2]) != (b[2] > q[2]) && q[1] < (b[1] - a[1])*(q[2] - a[2])/(b[2] - a[2]) + a[1] && (c = !c); j = i; end; c)
"The middle of the trailing edge and the direction in which the strip behind it starts (the bisector of the two walls)."
function _edge(o)
    S = o.s[end]; lo = at(o, 0.0); up = at(o, S); nl = frame(o, 0.0)[1]; nu = frame(o, S)[1]; b = (nu[2] - nl[2], -(nu[1] - nl[1])); l = hypot(b...)
    ((up[1] + lo[1])/2, (up[2] + lo[2])/2), (b[1]/l, b[2]/l)
end

"Wall rows of one element (nodes (i, j), `nw` wake columns at both ends, as CBlocks) and the strip (st, js) behind its edge, from the lower side to the upper."
struct ElementBlock
    X::Matrix{Float64}
    Y::Matrix{Float64}
    nw::Int
    Xs::Matrix{Float64}
    Ys::Matrix{Float64}
end

"""
    element_block(o, others; dn1, H, rows, dsmax, dste, dsend, turn, Lw, ns, share, path, fan, ends) -> ElementBlock

`others`: the points of everything the block has to keep clear of. Spacing along the wall: `dsmax` at most, `turn` degrees of bend a cell,
`dste` at the trailing edge, 0.1 of the distance to the others, growing by 0.12 a unit of length. Rows: `rows` cells, the first `dn1` high,
together `H`, or `share` of the distance to the others, or 0.4 of a hollow's radius. `ends`: corners (x, y) of strips that end near the wall
and the height of their cells there; the wall's spacing opposite is about that of the triangles that grow from them. The strip: length `Lw`
along `path(s)` (point and direction; without one straight along the bisector), `ns` cells across the edge, spacing `dsend` at most, at its
end the height of its rows. `fan`: the columns beside the trailing edge, narrow at the wall, lean away from it with height, by this much
sideways a unit of height at most.
"""
function element_block(o::ElementOutline, others; dn1=7e-6, H=0.06, rows=48, dsmax=0.01, dste=4e-4, turn=5.0, Lw=0.2, ns=24, share=0.36, path=nothing, dsend=dsmax, fan=0.5, ends=NTuple{3,Float64}[])
    (iseven(rows) && iseven(ns)) || throw(ArgumentError("element_block: rows and ns must be even"))
    S = o.s[end]; m = 6000; sg = collect(range(0, S; length=m + 1)); F = [frame(o, s) for s in sg]; D = [_near(at(o, s), others) for s in sg]
    f = [min(dsmax, deg2rad(turn)/max(abs(F[k][2]), 1e-9), 0.1D[k], dste + 0.12min(sg[k], S - sg[k])) for k in 1:m+1]
    for k in 1:(isempty(ends) ? 0 : m + 1); p = at(o, sg[k]); f[k] = min(f[k], minimum(1.2e[3] + 0.05hypot(p[1] - e[1], p[2] - e[2]) for e in ends)); end
    _limit!(f, sg, 0.12)
    lin(v, s) = (k = clamp(floor(Int, s/S*m) + 1, 1, m); w = s/S*m - (k - 1); v[k]*(1 - w) + v[k+1]*w)
    q = _spread(s -> lin(f, s), S, true); nf = length(q) - 1; h = [min(H, share*D[k], F[k][2] < 0 ? -0.4/F[k][2] : H) for k in 1:m+1]; _limit!(h, sg, 0.25)
    # the columns' directions: the normals, evened out along the wall over a length that grows with the height
    nx = [F[k][1][1] for k in 1:m+1]; ny = [F[k][1][2] for k in 1:m+1]; cs(v) = [0; cumsum((v[1:end-1] .+ v[2:end]) ./ 2 .* (S/m))]; cx, cy = cs(nx), cs(ny)
    function dir(s, w)
        a = max(0.0, s - w); b = min(S, s + w); w = min(s - a, b - s); w < 1e-9 && return (lin(nx, s), lin(ny, s))
        x = lin(cx, s + w) - lin(cx, s - w); y = lin(cy, s + w) - lin(cy, s - w); l = hypot(x, y); (x/l, y/l)
    end
    lean(a, d) = fan*d*a/(a + 0.004)*exp(-a/0.12)
    function top(s, n)                                          # the point n rows above the foot s
        d = _layers(dn1, lin(h, s), rows); p = at(o, s)
        for j in 1:n; e = dir(s, 0.4*(d[j] + d[j+1])); p = (p[1] + (d[j+1] - d[j])*e[1], p[2] + (d[j+1] - d[j])*e[2]); end
        p
    end
    wall = zeros(nf + 1, rows + 1, 2)
    for i in 1:nf+1
        d = _layers(dn1, lin(h, q[i]), rows)
        for j in 0:rows; s = q[i] + lean(q[i], d[j+1]) - lean(S - q[i], d[j+1]); wall[i, j+1, 1], wall[i, j+1, 2] = top(s, j); end
    end
    # the strip behind the edge
    lo = at(o, 0.0); up = at(o, S); t0 = hypot(up[1] - lo[1], up[2] - lo[2]); c0, e0 = _edge(o)
    path === nothing && (path = s -> ((c0[1] + s*e0[1], c0[2] + s*e0[2]), e0)); hw(s) = min(H, share*_near(path(s)[1], others))
    hend = max(0.7hw(Lw)/rows, t0/ns); wd = _spread(s -> min(dste + 0.12s, dsmax, dsend, hend + 0.12(Lw - s)), Lw, false)      # square cells at its end, where the triangles begin
    nw = length(wd) - 1; ht = _limit!([hw(s) for s in wd], wd, 0.25)
    half = ns ÷ 2; z0 = _layers(2.5dn1, t0/2, half); base = [-(t0/2) .+ z0; (t0/2) .- reverse(z0)[2:end]]                          # across the edge from below: fine at both corners
    NI = 2nw + nf; X = zeros(NI + 1, rows + 1); Y = zeros(NI + 1, rows + 1); Xs = zeros(nw + 1, ns + 1); Ys = zeros(nw + 1, ns + 1)
    X[nw+1:nw+nf+1, :] = wall[:, :, 1]; Y[nw+1:nw+nf+1, :] = wall[:, :, 2]
    hl(s) = (k = clamp(searchsortedlast(wd, s), 1, nw); w = (s - wd[k])/(wd[k+1] - wd[k]); ht[k]*(1 - w) + ht[k+1]*w)
    sm(x) = (x = clamp(x, 0.0, 1.0); x*x*(3 - 2x))
    function across(s)                                          # the strip's points at the distance s, the direction across it there, and how far it has turned and opened
        c, e = path(s); n = (-e[2], e[1]); w = sm(s/(0.3Lw)); v = min(1.0, s/Lw)^1.5; hs = max(0.7hl(s)/rows, t0/ns)
        x = (up[1] - lo[1])/t0*(1 - w) + w*n[1]; y = (up[2] - lo[2])/t0*(1 - w) + w*n[2]; l = hypot(x, y)
        [(z = (1 - v)*base[k] + v*hs*(k - 1 - half); (c[1] + z*x/l, c[2] + z*y/l)) for k in 1:ns+1], n, w, v
    end
    function leg(s, sd, nn)                                     # the point nn rows from the strip, sd = 1 above, -1 below, and the heights on the way
        z, n, w, v = across(s); i0 = sd > 0 ? nf + 1 : 1; hh = hl(s) + (h[sd > 0 ? end : 1] - ht[1])*(1 - w); he = hh/rows; d = _layers(dn1, hh, rows)
        p = z[sd > 0 ? end : 1]; r = 0.0; rise = [0.0]
        for j in 1:nn
            ex = wall[i0, j+1, 1] - wall[i0, j, 1]; ey = wall[i0, j+1, 2] - wall[i0, j, 2]; l = hypot(ex, ey)
            ax = (1 - w)*ex/l + w*sd*n[1]; ay = (1 - w)*ey/l + w*sd*n[2]; l = hypot(ax, ay)
            dh = (1 - v)*(d[j+1] - d[j]) + v*he; p = (p[1] + dh*ax/l, p[2] + dh*ay/l); r += dh; push!(rise, r)
        end
        p, rise
    end
    for m1 in 0:nw
        s = wd[m1+1]; z = m1 == 0 ? [(c0[1] + b*(up[1] - lo[1])/t0, c0[2] + b*(up[2] - lo[2])/t0) for b in base] : across(s)[1]
        for k in 1:ns+1; Xs[m1+1, k], Ys[m1+1, k] = z[k]; end
        m1 == 0 && continue
        for (sd, i) in ((1, nw + nf + 1 + m1), (-1, nw + 1 - m1))
            up_ = leg(s, sd, rows)[2]
            for j in 0:rows; X[i, j+1], Y[i, j+1] = leg(min(Lw, s + lean(s, up_[j+1])*(1 - s/Lw)), sd, j)[1]; end
        end
    end
    ElementBlock(X, Y, nw, Xs, Ys)
end

"""A path from the trailing edge of `o` that turns, over the length `turn`, from the bisector into the direction of the nearest side of the element
behind. Where that leads too near this element, or its nose lies ahead, the path is steered clear of it, over the length of the gap or half of it."""
function path_along(o::ElementOutline, behind, Lw; turn=0.05)
    p, e = _edge(o); gap, i = findmin([hypot(p[1] - q[1], p[2] - q[2]) for q in behind]); near(q) = minimum(_near(q(s)[1], (behind,)) for s in range(0, Lw; length=100))
    ahead = (behind[i][1] - p[1])*e[1] + (behind[i][2] - p[2])*e[2] > 0.7gap; path = _path(o, behind, Lw, turn, 0.0); c = ahead ? 0.0 : near(path)
    for r in (min(turn, gap), min(turn, gap/2))
        c >= 0.6gap && break
        q = _path(o, behind, Lw, r, 0.7gap); d = near(q); d > c && ((path, c) = (q, d))
    end
    c >= 0.4gap || throw(ArgumentError(string("path_along: the wake strip comes within ", round(c; sigdigits=2), " of the element behind, whose distance from the trailing edge is ", round(gap; sigdigits=2))))
    path
end
"The path of path_along; `clear` > 0: it turns away, to the side that takes less, as long as the straight way on would pass the element behind nearer than that."
function _path(o, behind, Lw, turn, clear)
    p0, e0 = _edge(o); pts, es, ds = clear > 0 ? _walk(p0, e0, behind[1:4:end], Lw, 1000, turn, clear) : _walk(p0, e0, behind, Lw, 2000, turn, clear); n = length(pts) - 1
    s -> (k = clamp(floor(Int, s/ds) + 1, 1, n); w = s/ds - (k - 1); ((pts[k][1]*(1 - w) + pts[k+1][1]*w, pts[k][2]*(1 - w) + pts[k+1][2]*w), es[k]))
end
_closest(p, P) = (b = Inf; j = 0; for i in eachindex(P); d = hypot(p[1] - P[i][1], p[2] - P[i][2]); d < b && (b = d; j = i); end; j)
"The directions, seen from p and against e, in which P lies nearer than `clear` to a way of the length L."
function _blocked(p, e, P, L, clear)
    lo = Inf; hi = -Inf
    for q in P
        v = (q[1] - p[1], q[2] - p[2]); d = hypot(v...); d < L + clear || continue
        a = atan(e[1]*v[2] - e[2]*v[1], v[1]*e[1] + v[2]*e[2]); w = d > clear ? asin(clear/d) : pi/2; lo = min(lo, a - w); hi = max(hi, a + w)
    end
    lo, hi
end
function _walk(p, e, behind, Lw, n, turn, clear)
    ds = 1.02Lw/n; pts = [p]; es = [e]
    for k in 1:n
        i = _closest(p, behind); a = behind[max(1, i - 3)]; c = behind[min(length(behind), i + 3)]
        t = (c[1] - a[1], c[2] - a[2]); l = hypot(t...); t = (t[1]/l, t[2]/l); t[1]*e[1] + t[2]*e[2] < 0 && (t = (-t[1], -t[2]))
        i in (1, length(behind)) && (t = e)
        if clear > 0
            lo, hi = _blocked(p, e, behind, ds*(n - k), clear); v = (behind[i][1] - p[1], behind[i][2] - p[2])
            lo < 0 < hi ? (t = hi < -lo ? (e[1] - e[2], e[2] + e[1]) : (e[1] + e[2], e[2] - e[1])) : v[1]*e[1] + v[2]*e[2] > 0.7hypot(v...) && (t = e)
        end
        r = min(1.0, ds/turn); e = ((1 - r)*e[1] + r*t[1], (1 - r)*e[2] + r*t[2]); l = hypot(e...); e = (e[1]/l, e[2]/l); p = (p[1] + ds*e[1], p[2] + ds*e[2])
        push!(pts, p); push!(es, e)
    end
    pts, es, ds
end

# ---- the cells between the blocks and the far field ------------------------------------------------------------------------
"""
    fill_quads(blocks; R, nfar, g, sources, smooth, center) -> (xn, yn, cells, far)

Four-sided cells between the outer edges of the blocks and a circle of radius `R` about `center`. Nodes: those of the blocks first (block by
block, (i-1)*(rows+1) + j, then the strip's (st-1)*(ns+1) + js), then new ones. Every second node of an outer edge is a corner of a triangle,
the one between the middle of its side. `g`: growth of the triangles' sides with the distance; `sources`: (x, y, side) of further points.
"""
function fill_quads(blocks::Vector{ElementBlock}; R=40.0, nfar=48, g=0.2, sources=NTuple{3,Float64}[], smooth=30, center=(0.5, 0.0))
    xn = Float64[]; yn = Float64[]; loops = Vector{NTuple{2,Float64}}[]; ids = Int[]; mid = Dict{NTuple{2,Int},Int}()
    for b in blocks
        NI, jm = size(b.X) .- (1, 0); n1, ns = size(b.Xs) .- (0, 1)
        (iseven(NI) && isodd(jm) && iseven(ns)) || throw(ArgumentError("fill_quads: even numbers of cells are needed along the outer edge"))
        o = length(xn); n(i, j) = o + (i - 1)*jm + j; e(js) = o + (NI + 1)*jm + (n1 - 1)*(ns + 1) + js
        for (v, A, B) in ((xn, b.X, b.Xs), (yn, b.Y, b.Ys)); append!(v, vec(permutedims(A))); append!(v, vec(permutedims(B))); end
        ring = [[n(i, jm) for i in 1:NI]; [n(NI + 1, j) for j in jm:-1:2]; [n(NI + 1, 1)]; [e(js) for js in ns:-1:2]; [n(1, 1)]; [n(1, j) for j in 2:jm-1]]
        push!(loops, [(xn[k], yn[k]) for k in ring[1:2:end]]); append!(ids, ring[1:2:end])
        for q in 1:2:length(ring); mid[Triangles.ek(ring[q], ring[mod1(q + 2, length(ring))])] = ring[q+1]; end
    end
    nb = length(ids); sx = Float64[]; sy = Float64[]; sh = Float64[]                      # the wanted side length starts from the blocks' own and grows with the distance
    for l in loops, k in eachindex(l)
        p = l[k]; a = l[mod1(k + 1, length(l))]; b = l[mod1(k - 1, length(l))]
        push!(sx, p[1]); push!(sy, p[2]); push!(sh, (hypot(a[1] - p[1], a[2] - p[2]) + hypot(b[1] - p[1], b[2] - p[2]))/2)
    end
    for s in sources; push!(sx, s[1]); push!(sy, s[2]); push!(sh, s[3]); end
    hf = 2pi*R/nfar
    h(x, y) = (m = hf; @inbounds @simd for k in eachindex(sx); m = min(m, sh[k] + g*sqrt((x - sx[k])^2 + (y - sy[k])^2)); end; m)
    push!(loops, [(center[1] + R*cos(2pi*k/nfar), center[2] + R*sin(2pi*k/nfar)) for k in 0:nfar-1])
    tx, ty, tv, _, bid = Triangles.triangle_mesh(loops, h; smooth)
    node_of = Dict{Int,Int}(); for k in 1:nb; node_of[bid[k]] = ids[k]; end
    onfar = Dict{Int,Int}(); for k in 1:nfar; onfar[bid[nb+k]] = k; end
    node(p) = get!(node_of, p) do; push!(xn, tx[p]); push!(yn, ty[p]); length(xn); end
    next(pa, pb) = haskey(onfar, pa) && haskey(onfar, pb) ? mod(onfar[pb] - onfar[pa], nfar) : 0                                       # 1: b follows a on the far circle
    side(a, b, pa, pb) = get!(mid, Triangles.ek(a, b)) do
        if next(pa, pb) in (1, nfar - 1)                                                  # the middle of a far side lies on the circle
            t = 2pi*((next(pa, pb) == 1 ? onfar[pa] : onfar[pb]) - 1 + 0.5)/nfar; push!(xn, center[1] + R*cos(t)); push!(yn, center[2] + R*sin(t))
        else
            push!(xn, (xn[a] + xn[b])/2); push!(yn, (yn[a] + yn[b])/2)
        end
        length(xn)
    end
    far = NTuple{2,Int}[]; cells = NTuple{4,Int}[]
    for v in tv
        a = node.(v); m = (side(a[1], a[2], v[1], v[2]), side(a[2], a[3], v[2], v[3]), side(a[3], a[1], v[3], v[1]))
        push!(xn, sum(xn[q] for q in (a..., m...))/6); push!(yn, sum(yn[q] for q in (a..., m...))/6); c = length(xn)
        push!(cells, (a[1], m[1], c, m[3]), (a[2], m[2], c, m[1]), (a[3], m[3], c, m[2]))
        for s in 1:3; next(v[s], v[mod1(s + 1, 3)]) == 1 && push!(far, (a[s], m[s]), (m[s], a[mod1(s + 1, 3)])); end
    end
    (xn, yn, cells, far)
end
"Sources of the size `h0 + slope*s` along the wake behind (x0, y0) in the direction `e`, up to the length `L`; half width w0 + spread*s."
function wake_sources(x0, y0; h0, slope, L, e=(1.0, 0.0), w0=0.0, spread=0.0)
    S = Float64[]; s = 0.0; while s < L; push!(S, s); s += (h0 + slope*s)/2; end
    NTuple{3,Float64}[(x0 + s*e[1] - w*e[2], y0 + s*e[2] + w*e[1], h0 + slope*s) for s in S for w in ((w0 + spread*s)*c for c in (-1, -0.5, 0, 0.5, 1))]
end

# ---- all of it -------------------------------------------------------------------------------------------------------------
"""
    element_settings(o, followed; fine=1) -> NamedTuple

The block settings of an element, `followed` by another one or not, from its chord c: those of the slotted-flap study of 29 Dec 2026, whose
main elements had a chord of 0.96 and whose flaps 0.29 and 0.30. `fine` divides every spacing but the first row's height.
"""
function element_settings(o::ElementOutline, followed::Bool; fine::Real=1)
    c = _chord(o); even(n) = 2round(Int, n*fine/2)
    (H=clamp(0.09c, 0.03, 0.055), rows=even(48), dsmax=clamp(0.015c, 0.005, 0.010)/fine, turn=5/fine,
     dste=(followed ? 2.5e-4 : 3e-4)/fine, ns=even(followed ? 24 : 28), Lw=followed ? 0.12 : 0.2, dsend=(followed ? 0.0012 : 0.0015)/fine)
end

"""
    element_blocks(outlines; fine=1, dn1=7e-6, settings=[NamedTuple() ...]) -> Vector{ElementBlock}

The blocks of all elements, front to back. `settings`: per element, what is to differ from `element_settings`.
"""
function element_blocks(outlines::Vector{ElementOutline}; fine::Real=1, dn1::Real=7e-6, settings=fill(NamedTuple(), length(outlines)))
    n = length(outlines); (1 <= n && length(settings) == n) || throw(ArgumentError("element_blocks: one settings tuple for each element"))
    set = [merge(element_settings(outlines[k], k < n; fine), (dn1=dn1,), settings[k]) for k in 1:n]; polys = [polygon(o) for o in outlines]
    for k in 1:n-1; minimum(first, polys[k]) < minimum(first, polys[k+1]) || throw(ArgumentError("element_blocks: the elements must be given from the front to the back, but element $(k+1) begins ahead of element $k")); end
    for k in 1:n-1, j in k+1:n
        (_holds(polys[k], polys[j][1]) || _holds(polys[j], polys[k][1])) && throw(ArgumentError("element_blocks: elements $k and $j lie one in the other"))
        d = minimum(_near(p, (polys[j],)) for p in polys[k][1:8:end]); d > 0.002 || throw(ArgumentError(string("element_blocks: elements $k and $j are only ", round(d; sigdigits=2), " apart")))
    end
    paths = Any[k < n ? path_along(outlines[k], polys[k+1], set[k].Lw) : nothing for k in 1:n]
    wakes = [k < n ? [[paths[k](s)[1] for s in range(0, set[k].Lw; length=400)]; [paths[k](set[k].Lw)[1] .+ j*0.001 .* paths[k](set[k].Lw)[2] for j in 1:150]] : NTuple{2,Float64}[] for k in 1:n]
    blocks = ElementBlock[]; ends = NTuple{3,Float64}[]
    for k in 1:n                                                # clear of the other elements and of the strips of those before it
        others = [polys[j] for j in 1:n if j != k]; append!(others, wakes[j] for j in 1:k-1)
        b = element_block(outlines[k], others; ends, set[k]..., path=paths[k]); push!(blocks, b)
        for i in (1, size(b.X, 1)); push!(ends, (b.X[i, end], b.Y[i, end], hypot(b.X[i, end] - b.X[i, end-1], b.Y[i, end] - b.Y[i, end-1]))); end
    end
    blocks
end

"""
    elements_nodes(outlines; fine=1, dn1=7e-6, R=40, settings, wake_angle=15) -> (blocks, xn, yn, cells, far)

The whole mesh as node arrays (elements_mesh makes the solver's blocks of them): the wake behind the last element is refined along a line that falls by `wake_angle` degrees.
"""
function elements_nodes(outlines::Vector{ElementOutline}; fine::Real=1, dn1::Real=7e-6, R::Real=40.0, settings=fill(NamedTuple(), length(outlines)), wake_angle::Real=15, smooth::Integer=30)
    blocks = element_blocks(outlines; fine, dn1, settings); b = blocks[end]; k = size(b.Xs, 2) ÷ 2 + 1
    src = wake_sources(b.Xs[end, k], b.Ys[end, k]; h0=0.008/fine, slope=0.06/fine, L=0.5R, w0=0.03, spread=0.02, e=(cosd(wake_angle), -sind(wake_angle)))
    blocks, fill_quads(blocks; sources=src, smooth, g=0.2/fine, nfar=2round(Int, 24fine), R=Float64(R))...
end

end # module ElementMesh

using .ElementMesh: ElementOutline, element_outline, in_slot, ahead_of, trailing_edge

"""
    elements_mesh(outlines; label="elements", kw...) -> HybridBlocks

The mesh of several elements (front to back) for the solver: `ElementMesh.elements_nodes`'s keywords.
"""
function elements_mesh(outlines::Vector{ElementOutline}; label::AbstractString="elements", kw...)
    blocks, xn, yn, cells, far = ElementMesh.elements_nodes(outlines; kw...); nb = sum(length(b.X) + length(b.Xs) for b in blocks)
    HybridBlocks(label, [hybrid_cblock(b.X, b.Y, b.nw, b.Xs, b.Ys; label="element $k") for (k, b) in enumerate(blocks)], xn[nb+1:end], yn[nb+1:end], cells, far)
end
