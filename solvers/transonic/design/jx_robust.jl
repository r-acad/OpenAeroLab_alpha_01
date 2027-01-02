# Stage 21 (development notes section 117, 2 Dec 2026; the user: "Commit and implement 2"): the robust maximum-lift reading and the dual-
# number derivatives of the two stall readings, for jx_worker.jl (included there; needs JXfoil with dual derivatives: the public
# repository's branch jxfoil-dual-derivatives, commit 5f7c526 or later).
#   clmax2 <re> <ncrit> <a0> <a1> <da> <tol> <window> [grad]   the robust maximum lift (clmax_robust.jl: symmetric outlier
#        rejection, least-squares quadratic through up to `window` points about the largest); with `grad` and a directions file
#        req_<id>.dir its gradient by dual restarts (JXfoil viscal_derivatives) of the fitted points, refused where a point is
#        fragile (its restart unsettled or its re-solve off the result, or its gradient more than GFRAG times the median of the
#        fitted points': the sign of a branch close to a fold)
#   pdrd <dcrit> <a0> <a1> <da>    the pressure difference rule and its gradient (directions file required): the inviscid solve on
#        duals at the rule's incidence, the incidence's own derivative eliminated (d alpha*/dv = -d dcp/dv / d dcp/dalpha)
# A directions file holds one line per node of req_<id>.dat in that file's order: dx_1 .. dx_m dy_1 .. dy_m.
isdefined(@__MODULE__, :JX_MODEL) || include(joinpath(@__DIR__, "jx_equations.jl"))      # (30 Dec 2026) XFOIL's equations unless named otherwise
include(joinpath(@__DIR__, "clmax_robust.jl"))
const GFRAG = 10.0

"The directions in the loaded airfoil's node order (load_airfoil may reverse the file's order to make the outline counter-clockwise)."
function read_dirs(dirfile, datfile, af)
    rows = [parse.(Float64, split(l)) for l in eachline(dirfile) if !isempty(strip(l))]
    M = permutedims(reduce(hcat, rows)); m = size(M, 2) ÷ 2
    pts = [parse.(Float64, split(l)) for l in readlines(datfile)[2:end] if !isempty(strip(l))]
    length(pts) == length(af.x) == size(M, 1) || error("directions: ", size(M, 1), " rows for ", length(af.x), " nodes")
    same = pts[1][1] == af.x[1] && pts[1][2] == af.y[1] && pts[end][2] == af.y[end]
    M = same ? M : reverse(M; dims=1)
    return M[:, 1:m], M[:, m+1:2m]
end

_median(v) = (s = sort(v); n = length(s); isodd(n) ? s[(n + 1) ÷ 2] : (s[n ÷ 2] + s[n ÷ 2 + 1]) / 2)

"""The robust maximum lift of the airfoil (and its gradient in the directions `dirs`, when given). Returns (clmax, alpha,
converged points, status, the points, the dropped points, gradient or nothing, gradient status)."""
function clmax2_of(af; re, ncrit, a0, a1, da, tol, window, dirs=nothing)
    R = Dict{Float64,Any}(); alphas = collect(a0:da:a1)
    okpts() = sort([(a, r.cl) for (a, r) in R if r.provenance.converged && isfinite(r.cl) && 0 < r.cl < 0.11 * (a + 6.0)])
    while true
        for r in solve_coupled_polar_viscal(af, alphas; reynolds=re, ncrit=ncrit, model=JX_MODEL, sweep_anchor=alphas[1]); R[r.alpha_deg] = r; end
        kept, _ = despike_sym(okpts(); tol=tol)
        length(kept) < 3 && break
        k = argmax(last.(kept))
        (k == length(kept) && kept[end][1] < 26.0 - 1e-9 && kept[end][1] >= maximum(keys(R)) - 1e-9) || break
        alphas = collect(kept[end][1]+da:da:min(kept[end][1] + 3da, 26.0))      # still rising at the top: continue upwards
        isempty(alphas) && break
    end
    ok = okpts(); kept, dropped = despike_sym(ok; tol=tol)
    length(kept) < 3 && return (NaN, NaN, length(ok), "too_few_points", ok, dropped, nothing, "none")
    rb = clmax_fit(kept; window=window)
    dirs === nothing && return (rb[1], rb[2], length(ok), rb[4], ok, dropped, nothing, "not_requested")
    rb[4] in ("fit_vertex", "largest_point") || return (rb[1], rb[2], length(ok), rb[4], ok, dropped, nothing, "refused:" * rb[4])
    afd = dual_airfoil(af, dirs...); pts = Tuple{Float64,Any}[]; norms = Float64[]; bad = String[]
    for p in rb[3]
        g = viscal_derivatives(afd, p[1], R[p[1]]; reynolds=re, ncrit=ncrit, model=JX_MODEL, deriv_tol=1e-4)
        g.converged || push!(bad, @sprintf("%.0f:%s", p[1], g.status))
        push!(pts, (p[1], g.cl)); push!(norms, sqrt(sum(abs2, jx_gradient(g.cl))))
    end
    med = _median(norms)
    for (p, nm) in zip(pts, norms)
        (isfinite(nm) && nm <= GFRAG * med) || push!(bad, @sprintf("%.0f:gradient_%.0fx_median", p[1], nm / med))
    end
    isempty(bad) || return (rb[1], rb[2], length(ok), rb[4], ok, dropped, nothing, "fragile:" * join(bad, ","))
    rd = clmax_fit(pts; window=window)                       # the same fit, on duals; their values are the double-precision ones and up to 2e-4 beside the points above
    return (rb[1], rb[2], length(ok), rb[4], ok, dropped, jx_gradient(rd[1]), "dual")
end

"The pressure difference rule (pdr_of) and its gradient in the directions `dirs`: (cl, alpha, evaluations, status, gradient, gradient status)."
function pdr_grad(af, dirs; dcrit, a0, a1, da)
    c = pdr_of(af; dcrit=dcrit, a0=a0, a1=a1, da=da)
    isfinite(c[1]) || return (c[1], c[2], c[3], c[4], nothing, "no_value")
    m = size(dirs[1], 2)
    r = solve_inviscid_case(dual_airfoil(af, dirs...; extra=1), dual_scalar(c[2], m + 1, m + 1))
    dcp = (r.cp[1] + r.cp[end]) / 2 - minimum(r.cp)
    gD = jx_gradient(dcp); gL = jx_gradient(r.cl)
    abs(gD[m+1]) > 1e-12 || return (c[1], c[2], c[3], c[4], nothing, "flat_dcp")
    return (c[1], c[2], c[3], c[4], gL[1:m] .- gL[m+1] .* gD[1:m] ./ gD[m+1], "dual")
end
