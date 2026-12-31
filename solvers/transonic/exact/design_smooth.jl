# Stage 20 (ledger section 101): a design-intent-preserving smoother for surface sensitivities.
#
# The designer's intent is stated as a design space: a set of shape functions b_k(s), each the normal displacement of the
# surface per unit of a design variable. Whatever is done to the node sensitivities g (dC/dn per unit surface length) must
# leave the gradient with respect to every design variable unchanged,
#     sum_m g_m b_k(s_m) ds_m   for every k,   that is   B' W g   with W = diag(ds),
# because that is the only thing a design step in that space can feel. Two smoothers with that property, exactly:
#
#   :project   the W-weighted projection of g on the design space, g^ = B (B'WB)^-1 B'W g. It is the unique member of the
#              design space with the same gradient as g for every admissible shape change. A step along it is itself an
#              admissible shape, and its predicted change of C is the same with g and with g^.
#   :minrough  the smoothest field (least sum of squared second differences in arc length, optionally held to g with a
#              weight lambda) that has the same gradient as g for every admissible shape change. It is not confined to
#              the design space and keeps what g has outside it where that costs no roughness.
#
# The default design space: cubic B-splines of the arc-length fraction from the leading edge on each surface, `n` functions
# per surface with the first and the last removed, so that every shape function vanishes at the leading and the trailing
# edge (the two points stay where they are). `map=:sqrt` spaces the functions in the square root of the arc-length
# fraction, finer towards the nose; `map=:cos` in the angle acos(1 - 2u), finer towards both the nose and the trailing edge. Any other matrix B (Hicks-Henne bumps, CST modes, free-form deformation modes) can be
# passed instead.
using LinearAlgebra, Statistics, SparseArrays

"Values of the `n` B-spline functions of degree `p` (open uniform knots on [0, 1]) at the points `u`: a length(u) x n matrix."
function bspline_matrix(u::AbstractVector{<:Real}, n::Int; p::Int=3)
    n > p || error("need more than $p functions")
    t = vcat(zeros(p), collect(range(0.0, 1.0, n - p + 1)), ones(p))          # n + p + 1 knots
    B = zeros(length(u), n); N = zeros(p + 1); left = zeros(p + 1); right = zeros(p + 1)
    for (r, x0) in enumerate(u)
        x = clamp(Float64(x0), 0.0, 1.0)
        k = x >= 1 ? n : clamp(searchsortedlast(t, x), p + 1, n)               # span: t[k] <= x < t[k+1]
        fill!(N, 0.0); N[1] = 1.0
        for j in 1:p
            left[j+1] = x - t[k+1-j]; right[j+1] = t[k+j] - x; saved = 0.0
            for q in 0:j-1
                tmp = N[q+1] / (right[q+2] + left[j-q+1])
                N[q+1] = saved + right[q+2] * tmp; saved = left[j-q+1] * tmp
            end
            N[j+1] = saved
        end
        B[r, k-p:k] .= N
    end
    B
end

"Arc length of the nodes (x, y), cumulative from the first."
arc(x, y) = vcat(0.0, cumsum(hypot.(diff(x), diff(y))))

"""
    surface_parameter(x, y) -> (u, ile)

Arc-length fraction from the leading edge (the node of least x) to the trailing edge on each surface, for nodes ordered
lower trailing edge, leading edge, upper trailing edge. 0 at the leading edge, 1 at both trailing-edge nodes.
"""
function surface_parameter(x, y)
    s = arc(x, y); ile = argmin(x); u = similar(s)
    u[1:ile] .= (s[ile] .- s[1:ile]) ./ (s[ile] - s[1]); u[ile:end] .= (s[ile:end] .- s[ile]) ./ (s[end] - s[ile])
    u, ile
end

"""
    spline_design_space(x, y; n=24, p=3, map=:arc) -> B

The default design space: on each surface the B-splines of the arc-length fraction (or of its square root, `map=:sqrt`)
without the first and the last, so each column vanishes at the leading and trailing edges. Columns 1:n-2 act on the lower
surface, the rest on the upper one.
"""
function spline_design_space(x, y; n::Int=24, p::Int=3, map::Symbol=:arc)
    u, ile = surface_parameter(x, y); N = length(x)
    f = map === :sqrt ? sqrt : map === :arc ? identity : map === :cos ? (v -> acos(clamp(1 - 2v, -1.0, 1.0)) / pi) :
        error("map must be :arc, :sqrt or :cos")
    B = zeros(N, 2 * (n - 2))
    B[1:ile, 1:n-2] .= bspline_matrix(f.(u[1:ile]), n; p)[:, 2:n-1]
    B[ile:N, n-1:end] .= bspline_matrix(f.(u[ile:N]), n; p)[:, 2:n-1]
    B
end

"Hicks-Henne bumps sin(pi x^(log 0.5 / log xk))^t with peaks `peaks` on one surface (`upper`): a matrix for use as a design space or as test functions."
function hicks_henne(x, y; peaks=0.1:0.1:0.9, t::Real=3, upper::Bool=true)
    ile = argmin(x); N = length(x); idx = upper ? (ile:N) : (1:ile); B = zeros(N, length(peaks))
    xs = clamp.(x[idx], 1e-12, 1 - 1e-12)
    for (k, xk) in enumerate(peaks); B[idx, k] .= sin.(pi .* xs .^ (log(0.5) / log(xk))) .^ t; end
    B
end

"The design gradient B' W g: the derivative of C with respect to each design variable."
design_gradient(g, ds, B) = B' * (ds .* g)

"""
    design_project(g, ds, B) -> (g^, coefficients)

The W-weighted projection of the node sensitivities on the design space (W = diag(ds)). B' W g^ = B' W g to round-off.
"""
function design_project(g, ds, B)
    w = sqrt.(ds); F = qr(w .* B, ColumnNorm())
    c = F \ (w .* g)
    B * c, c
end

"Second-difference operator on a non-uniform abscissa `s` (rows for the interior nodes): the second derivative of the parabola through three neighbours."
function second_difference(s)
    n = length(s); D = zeros(n - 2, n)
    for m in 2:n-1
        h1 = s[m] - s[m-1]; h2 = s[m+1] - s[m]
        D[m-1, m-1] = 2 / (h1 * (h1 + h2)); D[m-1, m] = -2 / (h1 * h2); D[m-1, m+1] = 2 / (h2 * (h1 + h2))
    end
    D
end

"""
    design_minrough(g, ds, B, x, y; lambda=0) -> g^

The field of least roughness (sum over interior nodes of the squared second derivative in arc length times ds, each surface
on its own) with the same design gradient as g; `lambda` > 0 adds lambda * sum (g^ - g)^2 ds, which holds it to g where g is
smooth. Solved as an equality-constrained least-squares problem. B' W g^ = B' W g to round-off.
"""
function design_minrough(g, ds, B, x, y; lambda::Real=0.0)
    s = arc(x, y); ile = argmin(x); N = length(x)
    R = zeros(N, N)
    for idx in (1:ile, ile:N)
        D = second_difference(s[idx]); wd = ds[idx][2:end-1]
        R[idx, idx] .+= D' * (wd .* D)
    end
    scale = tr(R) / N; R ./= scale                                             # roughness of order one per node
    H = R + lambda * Diagonal(ds ./ mean(ds)); C = ds .* B; m = size(B, 2)
    # the constraint columns may be nearly dependent (overlapping bumps): work in an orthonormal basis of their span
    Q = Matrix(qr(C, ColumnNorm()).Q)[:, 1:rank(C; rtol=1e-10)]
    K = [H Q; Q' zeros(size(Q, 2), size(Q, 2))]
    rhs = vcat(lambda .* (ds ./ mean(ds)) .* g, Q' * g)
    sol = lu(K + 1e-13 * maximum(abs, K) * Diagonal(vcat(ones(N), zeros(size(Q, 2))))) \ rhs
    sol[1:N]
end

"rms of the second difference over rms of the signal on the nodes `idx` (the campaign's noise measure, 0.05 < x/c < 0.95)."
function noise_measure(x, v, idx)
    k = [m for m in idx if 0.05 < x[m] < 0.95 && m - 1 in idx && m + 1 in idx]
    sqrt(mean([(v[m-1] - 2v[m] + v[m+1])^2 for m in k])) / sqrt(mean([v[m]^2 for m in k]))
end

"""
    constrained_direction(gD, gL, ds) -> (d, beta)

The steepest-descent direction of drag at fixed lift in the W metric: d = -(gD - beta gL), beta = <gD, gL> / <gL, gL>. With
both gradients in the design space the direction is an admissible shape and changes the lift by zero to first order.
"""
function constrained_direction(gD, gL, ds)
    beta = sum(ds .* gD .* gL) / sum(ds .* gL .* gL)
    -(gD .- beta .* gL), beta
end

# ---- the Sobolev (H1) representative: a design length scale instead of a design space ----------------------------------
# The projection above is exact for the shape functions it is given. Its steepest-descent step in the surface-length metric
# follows the node sensitivity wherever the design space can, and the node sensitivity is hundreds of times larger at the
# nose and the trailing edge than at mid-chord: with a design space fine enough to be exact for near-nose shape functions
# the step collapses onto the nose (ledger section 103). What the designer also states is a length scale `ell` below which
# the shape is not to change. The field d with
#     sum_m ds_m (d v + ell^2 d' v')_m = sum_m ds_m g_m v_m     for every shape change v that leaves the fixed nodes in place
# (the Riesz representative of the gradient in the H1 metric with length `ell`) is smooth at that scale, and through that
# pairing it gives the gradient of EVERY such shape change exactly: nothing is declared in advance and nothing is lost.
# A step along -d is the steepest descent in that metric; its predicted change is -<d, d>_H1 < 0.

"The stiffness matrix of linear elements on the node chain with arc lengths `s` (sum over segments of [1 -1; -1 1] / h)."
function chain_stiffness(s)
    n = length(s); K = zeros(n, n)
    for m in 1:n-1
        h = s[m+1] - s[m]; K[m, m] += 1 / h; K[m+1, m+1] += 1 / h; K[m, m+1] -= 1 / h; K[m+1, m] -= 1 / h
    end
    K
end

"The H1 operator W + ell^2 K on the surface nodes (W = diag(ds))."
h1_operator(x, y, ds; ell::Real) = Diagonal(ds) + ell^2 * chain_stiffness(arc(x, y))

"""
    sobolev_riesz(g, x, y, ds; ell=0.05, fixed=(1, argmin(x), length(x))) -> d

The H1 representative of the node sensitivities g (per unit surface length), zero at the `fixed` nodes (default: both
trailing-edge nodes and the leading edge). `ell` is the design length scale in chords.
"""
function sobolev_riesz(g, x, y, ds; ell::Real=0.05, fixed=(1, argmin(x), length(x)))
    N = length(x); A = h1_operator(x, y, ds; ell); free = setdiff(1:N, collect(fixed)); d = zeros(N)
    d[free] .= Symmetric(A[free, free]) \ (ds[free] .* g[free])
    d
end

"""
    held_nodes(x; le=0.0, te=0.0)

The nodes a designer holds fixed: both trailing-edge nodes, the leading edge, every node with x/c <= `le` and every node with
x/c >= 1 - `te`. For `sobolev_riesz(...; fixed=held_nodes(x; le, te))`.
"""
function held_nodes(x; le::Real=0.0, te::Real=0.0)
    N = length(x); sort(unique(vcat(1, argmin(x), N, findall(v -> v <= le, x), findall(v -> v >= 1 - te, x))))
end

"The H1 pairing <d, v> = v' (W + ell^2 K) d: with d = sobolev_riesz(g, ...) it equals sum g v ds for every v that is zero at the fixed nodes."
h1_pair(d, v, x, y, ds; ell::Real) = dot(v, h1_operator(x, y, ds; ell) * d)

"""
    constrained_direction_h1(dD, dL, x, y, ds; ell) -> (direction, beta)

Steepest descent of drag at fixed lift in the H1 metric from the two representatives: -(dD - beta dL), beta = <dD, dL> / <dL, dL>.
"""
function constrained_direction_h1(dD, dL, x, y, ds; ell::Real)
    A = h1_operator(x, y, ds; ell); beta = dot(dL, A * dD) / dot(dL, A * dL)
    -(dD .- beta .* dL), beta
end

# ---- a chordwise low-pass: the representative in a higher-order metric ---------------------------------------------------
# The H1 representative damps a wave of chordwise wavenumber k by 1 / (1 + (ell k)^2): a slow roll-off, which leaves visible
# undulations shorter than the design length times 2 pi. A low-pass filter with a stated cut-off is the same construction in
# the metric of order m,
#     sum ds (d v) + ell^(2m) * integral over x of (d^m d / dx^m) (d^m v / dx^m)  =  sum ds (g v)   for every admissible v,
# whose response to a wave of chordwise period lambda is 1 / (1 + (2 pi ell / lambda)^(2m)) (a Butterworth shape of order m in
# the chordwise coordinate x/c, each surface on its own). `cutoff` is the period at which the response equals `atten`
# (default: periods of half a chord are reduced to 3 per cent; shorter ones more, as the 2m-th power; with a tenth, the trend-following
# map of the 4-deg case kept a ripple of period 0.41 chord, ledger section 108). Like the H1 form it
# loses nothing: through its own pairing it returns the raw adjoint gradient for every shape change that respects the held
# nodes, and a step along -d is the steepest descent in that metric.

"m-th derivative with respect to the abscissa t by repeated first differences (rows at the m times staggered points), and the row weights."
function derivative_operator(t::AbstractVector{T}, m::Int) where {T}
    p = collect(t); D = sparse(one(T) * I, length(p), length(p)); w = ones(T, length(p))
    for _ in 1:m
        n = length(p); h = diff(p)
        D1 = sparse(vcat(1:n-1, 1:n-1), vcat(1:n-1, 2:n), vcat(-one(T) ./ h, one(T) ./ h), n - 1, n)
        w = abs.(h); D = D1 * D; p = (p[1:end-1] .+ p[2:end]) ./ 2
    end
    D, w
end

"Solve A z = b for a symmetric positive definite A of half-bandwidth p (Gaussian elimination inside the band, no pivoting), in the element type of b."
function band_solve(A::AbstractMatrix, b::AbstractVector{T}, p::Int) where {T}
    n = length(b); band = zeros(T, n, 2p + 1); z = copy(b)
    for i in 1:n, j in max(1, i - p):min(n, i + p); band[i, j-i+p+1] = A[i, j]; end
    for k in 1:n-1, i in k+1:min(n, k + p)
        fct = band[i, k-i+p+1] / band[k, p+1]; fct == 0 && continue
        for j in k:min(n, k + p); band[i, j-i+p+1] -= fct * band[k, j-k+p+1]; end
        z[i] -= fct * z[k]
    end
    for i in n:-1:1
        for j in i+1:min(n, i + p); z[i] -= band[i, j-i+p+1] * z[j]; end
        z[i] /= band[i, p+1]
    end
    z
end

"The length ell of the order-m metric whose response at the chordwise period `cutoff` is `atten`."
lowpass_length(; cutoff::Real=0.5, order::Int=3, atten::Real=0.03) = (1 / atten - 1)^(1 / (2order)) * cutoff / (2pi)

"The operator W + ell^(2m) K_m on the nodes of one surface (abscissa x, lengths ds), in the element type of x."
function lowpass_block(x::AbstractVector{T}, ds::AbstractVector{T}; ell, order::Int) where {T}
    D, w = derivative_operator(x, order)
    spdiagm(0 => ds) + T(ell)^(2order) * (transpose(D) * (spdiagm(0 => w) * D))
end

"""
    chord_lowpass(g, x, y, ds; cutoff=0.5, order=3, atten=0.1, fixed=held_nodes(x)) -> d

The chordwise low-pass representative of the node sensitivities g: zero at the `fixed` nodes, waves of chordwise period
`cutoff` (in chords) reduced to `atten` of their amplitude and shorter ones more (order-`order` roll-off). Solved in
extended precision (the entries of the operator span many decades); returns Float64.

Two uses, by `ends`:
- `:held` (default): the STEP. The result is zero on the held nodes and rises smoothly from them; it is the direction in
  which the shape is moved, and through `lowpass_pair` it gives the gradient of every admissible shape change exactly.
  It is not a smoothed copy of g: where g is large beside a held region the step still starts from zero there.
- `:free`: the MAP. The same filter applied on the span between the held regions with free ends. It follows the trend of
  g (it returns any polynomial of degree below `order` unchanged and keeps the first `order` moments of g over the span),
  and is the curve to look at when judging where the sensitivity is. It is zero only outside the span.
"""
function chord_lowpass(g, x, y, ds; cutoff::Real=0.5, order::Int=3, atten::Real=0.03, fixed=held_nodes(x), ends::Symbol=:held)
    N = length(x); ile = argmin(x); ell = lowpass_length(; cutoff, order, atten); d = zeros(N); fx = Set(fixed)
    ends in (:held, :free) || error("ends must be :held or :free")
    setprecision(BigFloat, 256) do
        for idx in (1:ile, ile:N)
            free = [k for (k, m) in enumerate(idx) if !(m in fx)]; isempty(free) && continue
            rhs = BigFloat.(ds[idx][free]) .* BigFloat.(g[idx][free])
            sol = if ends === :held
                # the step: zero on the held nodes (the operator is that of the whole surface, restricted to the free nodes)
                band_solve(lowpass_block(BigFloat.(x[idx]), BigFloat.(ds[idx]); ell, order)[free, free], rhs, order)
            else
                # the map: the same filter on the span between the held regions with free ends (a smoothing spline of order 2m - 1):
                # it follows the trend of g there, reproduces any polynomial of degree below m exactly and keeps the first m moments
                band_solve(lowpass_block(BigFloat.(x[idx][free]), BigFloat.(ds[idx][free]); ell, order), rhs, order)
            end
            d[idx[free]] .= Float64.(sol)
        end
    end
    d
end

"The pairing of the low-pass metric, sum over both surfaces of v (W + ell^(2m) K_m) d: with d = chord_lowpass(g, ...) it equals sum g v ds for every v that is zero at the fixed nodes."
function lowpass_pair(d, v, x, y, ds; cutoff::Real=0.5, order::Int=3, atten::Real=0.03)
    N = length(x); ile = argmin(x); ell = lowpass_length(; cutoff, order, atten)
    setprecision(BigFloat, 256) do
        acc = big(0.0)
        for idx in (1:ile, ile:N)
            A = lowpass_block(BigFloat.(x[idx]), BigFloat.(ds[idx]); ell, order)
            acc += dot(BigFloat.(v[idx]), A * BigFloat.(d[idx]))
        end
        Float64(acc - big(ds[ile]) * v[ile] * d[ile])                           # the leading-edge node belongs to both surfaces
    end
end

"Steepest descent of drag at fixed lift in the low-pass metric from the two representatives; by the defining identity the raw gradients give the two inner products."
function constrained_direction_lowpass(dD, dL, gD, gL, ds)
    beta = sum(ds .* gD .* dL) / sum(ds .* gL .* dL)                            # <dD, dL> / <dL, dL> in the metric
    -(dD .- beta .* dL), beta
end

"""
    shortest_period(x, v, idx; lo=0.0, hi=1.0)

Twice the smallest chordwise distance between successive local extrema of v on the nodes `idx` with lo < x < hi: the period
of the shortest undulation the curve shows. Inf when it has fewer than two extrema there.
"""
function shortest_period(x, v, idx; lo::Real=0.0, hi::Real=1.0)
    k = [m for m in idx if lo < x[m] < hi]; length(k) < 3 && return Inf
    ext = [x[k[i]] for i in 2:length(k)-1 if (v[k[i]] - v[k[i-1]]) * (v[k[i+1]] - v[k[i]]) < 0]
    length(ext) < 2 ? Inf : 2 * minimum(abs.(diff(ext)))
end

# ---- smooth displacement fields along the whole contour: freedom at the leading and trailing edges ---------------------------
# The chordwise low-pass above acts on the NORMAL displacement of each surface in x/c and needs held regions: in x/c the nose
# is a singular place (the surface is vertical there), and a normal displacement that is smooth along the surface cannot move
# the nose bodily (a droop is a displacement whose normal component changes sign around the nose within a few per cent of
# chord). That made it too constraining at the leading and trailing edges (the user, 21 Nov 2026).
# What must be free of short undulations is the SHAPE, and a shape stays free of them when the displacement VECTOR of the
# surface is a smooth function of the arc length along the contour, from the lower trailing edge round the nose to the upper
# trailing edge. So the admissible steps are
#     d = a n_x + b n_y + c        (normal displacement at each node; n the outward unit normal)
# with a (a horizontal displacement field), b (a vertical one) and c (a normal one, which carries thickness and nose-radius
# changes) each low-pass limited in arc length. This is the smoothness a free-form deformation imposes, written on the contour.
# It contains a bodily shift or droop of the nose, a change of nose radius, camber and thickness changes, and changes of the
# trailing-edge angle; only the two end nodes (beside the trailing-edge point, which the mesh's wake cut fixes) stay.
# The step is the steepest descent in the product metric of the three fields:
#     a = F (g n_x),  b = F (g n_y),  c = F g,   F the low-pass of `chord_lowpass` in arc length over the whole contour,
# and the first-order change of C along d is  <a, a> + <b, b> + <c, c> > 0  in that metric (so -d lowers C).

"Outward unit normals at the surface nodes (ordered lower trailing edge, leading edge, upper trailing edge) from the neighbouring nodes; one-sided at the two ends."
function surface_normals(x, y)
    N = length(x); nx = zeros(N); ny = zeros(N)
    for m in 1:N
        a = max(m - 1, 1); b = min(m + 1, N); tx = x[b] - x[a]; ty = y[b] - y[a]; h = hypot(tx, ty)
        nx[m] = -ty / h; ny[m] = tx / h                                          # left of the direction of travel: outward for this ordering
    end
    nx, ny
end

"""
    contour_lowpass(g, x, y, ds; cutoff=0.5, order=3, atten=0.03, components=(:x, :y, :n), fixed=(1, length(x)), ends=:held)
        -> (d, fields)

The step (normal displacement per node) made of low-pass limited displacement fields along the whole contour, and the fields
themselves as a NamedTuple (a = horizontal, b = vertical, c = normal; absent components are zero). `cutoff` is the period in
arc length (chords) whose amplitude is reduced to `atten`. Only the `fixed` nodes are held (default: the two end nodes).
`ends=:free` gives the fields with free ends instead (maps of the sensitivity to a horizontal, vertical and normal
displacement, for looking at).
"""
function contour_lowpass(g, x, y, ds; cutoff::Real=0.5, order::Int=3, atten::Real=0.03, components=(:x, :y, :n),
        fixed=(1, length(x)), ends::Symbol=:held)
    N = length(x); s = arc(x, y); nx, ny = surface_normals(x, y); ell = lowpass_length(; cutoff, order, atten)
    fx = Set(fixed); free = [m for m in 1:N if !(m in fx)]; fld = Dict(:x => zeros(N), :y => zeros(N), :n => zeros(N))
    wgt = Dict(:x => nx, :y => ny, :n => ones(N))
    setprecision(BigFloat, 256) do
        A = ends === :held ? lowpass_block(BigFloat.(s), BigFloat.(ds); ell, order)[free, free] :
            ends === :free ? lowpass_block(BigFloat.(s[free]), BigFloat.(ds[free]); ell, order) : error("ends must be :held or :free")
        for c in components
            haskey(wgt, c) || error("components are :x, :y and :n")
            fld[c][free] .= Float64.(band_solve(A, BigFloat.(ds[free]) .* BigFloat.(g[free] .* wgt[c][free]), order))
        end
    end
    d = fld[:x] .* nx .+ fld[:y] .* ny .+ fld[:n]
    d, (a=fld[:x], b=fld[:y], c=fld[:n], nx=nx, ny=ny, s=s)
end

"The normal displacement of a step given by its three fields."
contour_step(a, b, c, x, y) = ((nx, ny) = surface_normals(x, y); a .* nx .+ b .* ny .+ c)

"The pairing of the product metric: sum over the three fields of v_k (W + ell^(2m) K_m) f_k. With f from contour_lowpass(g, ...) it equals sum g v ds for the step v = contour_step(va, vb, vc)."
function contour_pair(f, va, vb, vc, x, y, ds; cutoff::Real=0.5, order::Int=3, atten::Real=0.03)
    s = arc(x, y); ell = lowpass_length(; cutoff, order, atten)
    setprecision(BigFloat, 256) do
        A = lowpass_block(BigFloat.(s), BigFloat.(ds); ell, order)
        Float64(dot(BigFloat.(va), A * BigFloat.(f.a)) + dot(BigFloat.(vb), A * BigFloat.(f.b)) + dot(BigFloat.(vc), A * BigFloat.(f.c)))
    end
end

"Twice the smallest distance in the abscissa t between successive local extrema of v (all nodes): the period of its shortest undulation; Inf with fewer than two extrema."
function shortest_period_along(t, v; tol::Real=0.0)
    k = [i for i in 2:length(v)-1 if (v[i] - v[i-1]) * (v[i+1] - v[i]) < 0]
    # `tol` > 0: ripples whose height is below tol times the range of v are not counted (successive extrema that close in
    # value are removed in pairs, smallest first), so that the measure is of undulations one can see
    lim = tol * (maximum(v) - minimum(v))
    while tol > 0 && length(k) >= 2
        dv = [abs(v[k[j+1]] - v[k[j]]) for j in 1:length(k)-1]; j = argmin(dv)
        dv[j] < lim || break
        deleteat!(k, (j, j + 1))
    end
    length(k) < 2 ? Inf : 2 * minimum(abs.(diff(t[k])))
end


"""
    constrained_direction_multi(dD, dCs, gD, gCs, ds) -> (direction, betas)

Steepest descent of the objective with several quantities held to first order (lift, enclosed area, ...). `dD` is the
objective's step (representative), `dCs` the representatives of the held quantities, `gD` and `gCs` the raw gradients they
were made from. direction = -(dD - sum_k beta_k dCs[k]) with the betas from the Gram system in the metric, whose entries are
<dCs[i], dCs[j]> = sum ds gCs[i] dCs[j] by the defining identity. With freedom at the leading and trailing edges the
unconstrained descent of drag is mostly "make the section thinner" (ledger section 110), so the enclosed area is held as well:
its raw gradient is 1 per unit surface length (an outward displacement d adds sum d ds of area).
"""
function constrained_direction_multi(dD, dCs, gD, gCs, ds)
    n = length(dCs); G = [sum(ds .* gCs[i] .* dCs[j]) for i in 1:n, j in 1:n]; r = [sum(ds .* gCs[i] .* dD) for i in 1:n]
    beta = G \ r
    -(dD .- sum(beta[k] .* dCs[k] for k in 1:n)), beta
end
