# =====================================================================================================================
# mesh_triangles.jl -- GRADED TRIANGLES BETWEEN CLOSED LOOPS OF FIXED NODES (29 Dec 2026; used by mesh_elements.jl).
#
# Delaunay triangulation by insertion (Bowyer; Watson, both Comput. J. 24, 1981), the boundary's edges recovered by swaps (Sloan, Comput.
# Struct. 47, 1993), new points placed by the frontal rule of Rebay (J. Comput. Phys. 106, 1993, 125-138), then smoothed. The boundary's
# nodes and edges are kept exactly. The signs of the two tests are decided in Float64 and, when too close to call, in BigFloat.
# =====================================================================================================================
module Triangles

mutable struct Triangulation
    x::Vector{Float64}
    y::Vector{Float64}
    v::Vector{NTuple{3,Int}}          # counter-clockwise nodes
    n::Vector{NTuple{3,Int}}          # the neighbour across the side opposite node k (0: none)
    live::BitVector
    fixed::Set{NTuple{2,Int}}         # boundary edges (small, large): no cavity crosses them
    last::Int                         # where the next search starts
end

ek(a, b) = a < b ? (a, b) : (b, a)

"Positive when a, b, c turn counter-clockwise."
function orient(ax, ay, bx, by, cx, cy)
    l = (bx - ax)*(cy - ay); r = (by - ay)*(cx - ax); d = l - r
    abs(d) > 4e-16*(abs(l) + abs(r)) && return d
    A(x) = BigFloat(x; precision=400)
    Float64((A(bx) - A(ax))*(A(cy) - A(ay)) - (A(by) - A(ay))*(A(cx) - A(ax)))
end

"Positive when d lies inside the circle through a, b, c (counter-clockwise)."
function incircle(ax, ay, bx, by, cx, cy, dx, dy)
    function f(ax, ay, bx, by, cx, cy)
        a2 = ax*ax + ay*ay; b2 = bx*bx + by*by; c2 = cx*cx + cy*cy
        ax*(by*c2 - b2*cy) - ay*(bx*c2 - b2*cx) + a2*(bx*cy - by*cx)
    end
    u = (ax - dx, ay - dy, bx - dx, by - dy, cx - dx, cy - dy); d = f(u...); m = maximum(abs, u)
    abs(d) > 4e-14*m^4 && return d
    A(x) = BigFloat(x; precision=600)
    Float64(f(A(ax) - A(dx), A(ay) - A(dy), A(bx) - A(dx), A(by) - A(dy), A(cx) - A(dx), A(cy) - A(dy)))
end

ori(t, a, b, c) = orient(t.x[a], t.y[a], t.x[b], t.y[b], t.x[c], t.y[c])
"The side of triangle k (its two nodes) beyond which the point lies, or 0."
function _beyond(t, k, px, py)
    a = t.v[k]
    for s in 1:3
        b = a[mod1(s + 1, 3)]; c = a[mod1(s + 2, 3)]
        orient(t.x[b], t.y[b], t.x[c], t.y[c], px, py) < 0 && return s
    end
    0
end

function locate(t, px, py)
    k = t.live[t.last] ? t.last : findfirst(t.live)
    for _ in 1:4length(t.v)
        s = _beyond(t, k, px, py); nxt = s == 0 ? 0 : t.n[k][s]
        nxt == 0 && return k
        k = nxt
    end
    error("the point ($px, $py) was not found in the mesh")
end
"Walk from k to the triangle that holds the point without crossing the mesh's edge: 0 when that is in the way."
function locate_in(t, px, py, k)
    for _ in 1:10_000
        s = _beyond(t, k, px, py); s == 0 && return k
        k = t.n[k][s]; k == 0 && return 0
    end
    0
end

"In triangle k the neighbour `old` becomes `new`."
setn!(t, k, old, new) = (k == 0 || (t.n[k] = map(q -> q == old ? new : q, t.n[k])); nothing)

"Insert a point; the new triangles, or nothing when it falls on a node or the cavity is not star-shaped (a point too near a fixed edge)."
function insert_point!(t, px, py; start=0)
    cav = [start > 0 ? start : locate(t, px, py)]; inside = Set(cav); q = 1
    while q <= length(cav)
        k = cav[q]; q += 1
        for s in 1:3
            m = t.n[k][s]; (m == 0 || m in inside) && continue
            a = t.v[k]; ek(a[mod1(s + 1, 3)], a[mod1(s + 2, 3)]) in t.fixed && continue
            w = t.v[m]
            incircle(t.x[w[1]], t.y[w[1]], t.x[w[2]], t.y[w[2]], t.x[w[3]], t.y[w[3]], px, py) > 0 && (push!(cav, m); push!(inside, m))
        end
    end
    rim = NTuple{4,Int}[]                                  # (a, b, the triangle outside, the one inside)
    for k in cav, s in 1:3
        m = t.n[k][s]; a = t.v[k]
        (m != 0 && m in inside) || push!(rim, (a[mod1(s + 1, 3)], a[mod1(s + 2, 3)], m, k))
    end
    all(r -> orient(t.x[r[1]], t.y[r[1]], t.x[r[2]], t.y[r[2]], px, py) > 0, rim) || return nothing
    push!(t.x, px); push!(t.y, py); p = length(t.x); new = Int[]; from = Dict{Int,Int}()
    for r in rim
        push!(t.v, (p, r[1], r[2])); push!(t.n, (r[3], 0, 0)); push!(t.live, true); k = length(t.v)
        push!(new, k); from[r[1]] = k; setn!(t, r[3], r[4], k)
    end
    for k in new
        b = t.v[k][2]; c = t.v[k][3]; o = 0
        for j in new; t.v[j][3] == b && (o = j; break); end
        t.n[k] = (t.n[k][1], from[c], o)
    end
    for k in cav; t.live[k] = false; end
    t.last = new[1]
    new
end

"Centre and radius of the circle through the nodes of triangle k."
function circum(t, k)
    a, b, c = t.v[k]; ax = t.x[a]; ay = t.y[a]; bx = t.x[b] - ax; by = t.y[b] - ay; cx = t.x[c] - ax; cy = t.y[c] - ay
    d = 2(bx*cy - by*cx); b2 = bx^2 + by^2; c2 = cx^2 + cy^2; ux = (cy*b2 - by*c2)/d; uy = (bx*c2 - cx*b2)/d
    ax + ux, ay + uy, hypot(ux, uy)
end

"Swap the diagonal of triangle k and its neighbour across side s."
function swap!(t, k, s)
    m = t.n[k][s]; a = t.v[k][s]; b = t.v[k][mod1(s + 1, 3)]; c = t.v[k][mod1(s + 2, 3)]; r = findfirst(==(k), t.n[m]); d = t.v[m][r]
    kb = t.n[k][mod1(s + 1, 3)]; kc = t.n[k][mod1(s + 2, 3)]                                    # across (c, a) and (a, b)
    mb = t.n[m][findfirst(==(b), t.v[m])]; mc = t.n[m][findfirst(==(c), t.v[m])]              # across (c, d) and (d, b)
    t.v[k] = (a, b, d); t.n[k] = (mc, m, kc); t.v[m] = (a, d, c); t.n[m] = (mb, kb, k)
    setn!(t, mc, m, k); setn!(t, kb, k, m)
    nothing
end

"""
    triangle_mesh(loops, h; maxpts, smooth) -> (x, y, triangles, first free node - 1, the loops' node numbers)

`loops`: closed loops of nodes (vectors of (x, y)) with the domain on their left, the outer one last or first, counter-clockwise, the inner
ones clockwise. `h(x, y)`: the wanted edge length.
"""
function triangle_mesh(loops, h; maxpts=400_000, smooth=30)
    P = reduce(vcat, loops); x = first.(P); y = last.(P); n = length(x)
    cx = (maximum(x) + minimum(x))/2; cy = (maximum(y) + minimum(y))/2; L = 20max(maximum(x) - minimum(x), maximum(y) - minimum(y))
    t = Triangulation([cx - L; cx + L; cx], [cy - L; cy - L; cy + L], [(1, 2, 3)], [(0, 0, 0)], trues(1), Set{NTuple{2,Int}}(), 1)
    ids = zeros(Int, n)
    for i in 1:n
        insert_point!(t, x[i], y[i]) === nothing && error("boundary node $i coincides with another")
        ids[i] = length(t.x)
    end
    edges = NTuple{2,Int}[]; o = 0
    for l in loops; m = length(l); for i in 1:m; push!(edges, (ids[o+i], ids[o+mod1(i + 1, m)])); end; o += m; end
    recover!(t, edges); t.fixed = Set(ek(e...) for e in edges)
    left = Dict{NTuple{2,Int},Int}()                           # the triangles inside: left of a boundary edge, and all reached from them without crossing one
    for k in eachindex(t.v); t.live[k] || continue; a = t.v[k]; for s in 1:3; left[(a[s], a[mod1(s + 1, 3)])] = k; end; end
    all(e -> haskey(left, e), edges) || error("triangle_mesh: the loops cross each other")
    inside = falses(length(t.v)); st = Int[left[e] for e in edges]; for k in st; inside[k] = true; end
    while !isempty(st)
        k = pop!(st); a = t.v[k]
        for s in 1:3
            m = t.n[k][s]; (m == 0 || inside[m] || ek(a[mod1(s + 1, 3)], a[mod1(s + 2, 3)]) in t.fixed) && continue
            inside[m] = true; push!(st, m)
        end
    end
    for k in eachindex(t.v)
        (t.live[k] && !inside[k]) || continue
        t.live[k] = false; for s in 1:3; setn!(t, t.n[k][s], k, 0); end
    end
    nb = n + 3; length(t.x) == nb || error("triangle_mesh: node count")
    front!(t, h, maxpts)
    for _ in 1:smooth; relax!(t, nb, h); delaunay!(t); end
    t.x, t.y, t.v[findall(t.live)], nb, ids
end

"""Make every wanted edge an edge of the triangulation by swaps. Of the convex pairs along the edge pass n swaps the n-th, counted round: always the
first can swap one diagonal to and fro for ever."""
function recover!(t, edges)
    for (a, b) in edges
        for pass in 1:10_001
            hit = _crossing(t, a, b); hit === nothing && break                                   # the edge is there
            pass > 10_000 && error("the boundary edge $((t.x[a], t.y[a])) to $((t.x[b], t.y[b])) was not recovered")
            hit[1] == 0 && error("the boundary edge $((t.x[a], t.y[a])) to $((t.x[b], t.y[b])) passes through a node")
            k, s = hit; pairs = NTuple{2,Int}[]                                               # along the edge: the convex pairs of triangles
            for _ in 1:length(t.v)
                m = t.n[k][s]; r = findfirst(==(k), t.n[m]); p = t.v[k][s]; q = t.v[m][r]; c = t.v[k][mod1(s + 1, 3)]; d = t.v[k][mod1(s + 2, 3)]
                ori(t, p, q, c)*ori(t, p, q, d) < 0 && push!(pairs, (k, s))
                q == b && break
                s = ori(t, a, b, q) > 0 ? findfirst(==(d), t.v[m]) : findfirst(==(c), t.v[m]); k = m
            end
            isempty(pairs) && error("the boundary edge $((t.x[a], t.y[a])) to $((t.x[b], t.y[b])) was not recovered")
            swap!(t, pairs[mod1(pass, length(pairs))]...)
        end
    end
end
"The triangle at a, and its side, through which the way to b leads: nothing when (a, b) is an edge already, (0, 0) when none is found."
function _crossing(t, a, b)
    hit = (0, 0)
    for k in eachindex(t.v)
        t.live[k] || continue
        v = t.v[k]; (a in v && b in v) && return nothing
        s = findfirst(==(a), v); s === nothing && continue
        c = v[mod1(s + 1, 3)]; d = v[mod1(s + 2, 3)]
        (ori(t, a, b, c) < 0 && ori(t, a, b, d) > 0 && ori(t, c, d, a)*ori(t, c, d, b) < 0) && (hit = (k, s))
    end
    hit
end

"New points from the finished region outwards: the largest triangle (against the wanted length) that touches a finished one or the edge comes first."
function front!(t, h, maxpts)
    function ratio(k)
        cx, cy, R = circum(t, k); a = t.v[k]; gx = (t.x[a[1]] + t.x[a[2]] + t.x[a[3]])/3; gy = (t.y[a[1]] + t.y[a[2]] + t.y[a[3]])/3
        r = R*sqrt(3)/h(gx, gy); isfinite(r) ? r : 1e300
    end
    done = 1.25; rt = [t.live[k] ? ratio(k) : 0.0 for k in eachindex(t.v)]
    queue = [(rt[k], k) for k in eachindex(t.v) if t.live[k] && rt[k] > done]; sort!(queue); banned = Set{Int}()
    isfront(k, s) = (m = t.n[k][s]; m == 0 || rt[m] <= done || m in banned)
    while !isempty(queue)
        i = 0
        for q in length(queue):-1:1
            k = queue[q][2]
            if !t.live[k]; deleteat!(queue, q); elseif any(s -> isfront(k, s), 1:3); i = q; break; end
        end
        i == 0 && break
        k = queue[i][2]; deleteat!(queue, i); length(t.x) > maxpts && error("triangle_mesh: more than $maxpts points")
        cx, cy, R = circum(t, k); a = t.v[k]; best = 0; bl = Inf
        for s in 1:3
            isfront(k, s) || continue
            l = hypot(t.x[a[mod1(s + 1, 3)]] - t.x[a[mod1(s + 2, 3)]], t.y[a[mod1(s + 1, 3)]] - t.y[a[mod1(s + 2, 3)]]); l < bl && (bl = l; best = s)
        end
        b = a[mod1(best + 1, 3)]; c = a[mod1(best + 2, 3)]; mx = (t.x[b] + t.x[c])/2; my = (t.y[b] + t.y[c])/2; p = bl/2
        ex = cx - mx; ey = cy - my; q = hypot(ex, ey); nx = -(t.y[c] - t.y[b])/bl; ny = (t.x[c] - t.x[b])/bl; inward = ex*nx + ey*ny       # on the triangle's side of the edge?
        rho = h(mx, my)/sqrt(3)
        if !isfinite(q) || q > 1e6*bl
            d = max(rho, p); d += sqrt(d^2 - p^2); X = (mx + d*nx, my + d*ny)
        elseif q < 1e-12*bl || inward <= 0
            X = (cx, cy)
        else
            Rm = min(max(rho, p), (p^2 + q^2)/(2q)); d = Rm + sqrt(max(Rm^2 - p^2, 0.0)); X = (mx + d*nx, my + d*ny)
        end
        t.last = k; at = locate_in(t, X..., k)
        new = (at == 0 || crowded(t, at, X..., h)) ? nothing : insert_point!(t, X...; start=at)
        if new === nothing; push!(banned, k); continue; end
        resize!(rt, length(t.v))
        for j in new; rt[j] = ratio(j); rt[j] > done && (z = (rt[j], j); insert!(queue, searchsortedfirst(queue, z), z)); end
    end
end
"Is a point too near a node (0.6 of the wanted length) or a boundary edge (0.4) of the triangle that holds it?"
function crowded(t, k, px, py, h)
    a = t.v[k]; H = h(px, py)
    for s in 1:3
        b = a[s]; c = a[mod1(s + 1, 3)]; l = hypot(t.x[c] - t.x[b], t.y[c] - t.y[b])
        hypot(px - t.x[b], py - t.y[b]) < 0.6H && return true
        ek(b, c) in t.fixed && orient(t.x[b], t.y[b], t.x[c], t.y[c], px, py)/l < 0.4min(H, l) && return true
    end
    false
end

"""One step of smoothing: every neighbour proposes the point at the wanted distance from itself on the line to the node; the node goes to the
mean of them, when no triangle is turned over or gets a worse shape."""
function relax!(t, nb, h)
    N = length(t.x); star = [Int[] for _ in 1:N]
    for k in eachindex(t.v); t.live[k] || continue; for s in 1:3; push!(star[t.v[k][s]], k); end; end
    function shape(k)                                          # 1 for equal sides
        v = t.v[k]; A = ori(t, v...); l = 0.0
        for s in 1:3; l += (t.x[v[s]] - t.x[v[mod1(s + 1, 3)]])^2 + (t.y[v[s]] - t.y[v[mod1(s + 1, 3)]])^2; end
        A/l*3.4641016
    end
    for p in nb+1:N
        isempty(star[p]) && continue
        px = t.x[p]; py = t.y[p]; X = 0.0; Y = 0.0; W = 0
        for k in star[p]
            v = t.v[k]; q = v[mod1(findfirst(==(p), v) + 1, 3)]; dx = px - t.x[q]; dy = py - t.y[q]; l = hypot(dx, dy)
            H = h((px + t.x[q])/2, (py + t.y[q])/2); X += t.x[q] + H*dx/l; Y += t.y[q] + H*dy/l; W += 1
        end
        q0 = minimum(shape, star[p])
        for f in (1.0, 0.5, 0.25)
            t.x[p] = px + f*(X/W - px); t.y[p] = py + f*(Y/W - py)
            minimum(shape, star[p]) > min(q0, 0.75) && break
            t.x[p] = px; t.y[p] = py
        end
    end
end

"Swap every free edge whose opposite node lies inside the circle of the triangle."
function delaunay!(t)
    for sweep in 1:20
        n = 0
        for k in eachindex(t.v)
            t.live[k] || continue
            for s in 1:3
                m = t.n[k][s]; m == 0 && continue
                a = t.v[k]; ek(a[mod1(s + 1, 3)], a[mod1(s + 2, 3)]) in t.fixed && continue
                d = t.v[m][findfirst(==(k), t.n[m])]
                if incircle(t.x[a[1]], t.y[a[1]], t.x[a[2]], t.y[a[2]], t.x[a[3]], t.y[a[3]], t.x[d], t.y[d]) > 1e-14*hypot(t.x[a[1]] - t.x[d], t.y[a[1]] - t.y[d])^4
                    swap!(t, k, s); n += 1; break
                end
            end
        end
        n == 0 && break
    end
end

end # module Triangles
