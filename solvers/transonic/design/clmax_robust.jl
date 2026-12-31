# Stage 21 (development notes section 117, 2 Dec 2026; the user: "Commit and implement 2" = keep the JXfoil maximum-lift bound, made
# robust, with derivatives skipped where a branch is fragile). Near stall JXfoil's polar is jagged (k21 design: 16 deg 1.6268,
# 17 deg 1.6012, 18 deg 1.6382) and shape changes of 5e-5 chord switch single points between branches (19 deg: 1.63 to 1.81);
# re-solving a point from either neighbour returns the same value (the solver's audit decides), so the robustness has to come
# from the reading: (1) symmetric outlier rejection: each point against the quadratic through its four nearest converged
# neighbours (two per side where they exist), the worst point beyond `tol` dropped first, until none is left; (2) the maximum
# from a least-squares quadratic through up to `window` points about the largest remaining one (its vertex when concave and
# inside the fitted points, else the largest point). Generic in the number type: with dual C_L values the reading carries its
# derivatives. Included by jx_worker.jl; no package of its own.

"Quadratic least-squares fit y = c0 + c1 (a - a0) + c2 (a - a0)^2 through the points (a, y); returns (c0, c1, c2) about a0."
function _quadfit(a::AbstractVector, y::AbstractVector, a0)
    s = [ai - a0 for ai in a]; A = hcat(ones(length(a)), s, s .^ 2)
    return A \ collect(y)            # generic in y's element type (Float64 or duals)
end

"""Symmetric outlier rejection on the converged polar points `ok` (sorted (alpha, cl) pairs): returns the kept points and the
dropped ones. A point is tested against the quadratic through its four nearest neighbours (two per side where they exist; three
on one side at the ends; fewer than four neighbours: not tested)."""
function despike_sym(ok::AbstractVector; tol::Real)
    kept = collect(ok); dropped = eltype(ok)[]
    while length(kept) >= 5
        worst = 0; wdev = 0.0
        for k in eachindex(kept)
            lo = max(1, k - 2); hi = min(length(kept), k + 2)
            idx = [j for j in lo:hi if j != k]
            if length(idx) < 4                          # near an end: take the next point inwards on the long side
                idx = k <= 2 ? [j for j in 1:min(length(kept), 5) if j != k] : [j for j in max(1, length(kept) - 4):length(kept) if j != k]
            end
            length(idx) < 4 && continue
            c = _quadfit([kept[j][1] for j in idx], [_plain(kept[j][2]) for j in idx], kept[k][1])
            dev = abs(_plain(kept[k][2]) - c[1])
            dev > tol && dev > wdev && (worst = k; wdev = dev)
        end
        worst == 0 && break
        push!(dropped, kept[worst]); deleteat!(kept, worst)
    end
    return kept, dropped
end
_plain(x) = x isa AbstractFloat ? x : Float64(x.value isa AbstractFloat ? x.value : x.value.value)   # a dual's value

"""The robust maximum lift of the kept points: the least-squares quadratic through up to `window` points centred on the largest;
returns (clmax, alpha_at_max, used points, status)."""
function clmax_fit(kept::AbstractVector; window::Int = 5)
    length(kept) < 3 && return (NaN, NaN, kept, "too_few_points")
    k = argmax([_plain(p[2]) for p in kept]); h = window ÷ 2
    lo = max(1, k - h); hi = min(length(kept), k + h)
    while hi - lo + 1 < min(window, length(kept))         # keep the window full at the ends
        lo > 1 ? (lo -= 1) : (hi += 1)
    end
    use = kept[lo:hi]
    a0 = kept[k][1]; c = _quadfit([p[1] for p in use], [p[2] for p in use], a0)
    if _plain(c[3]) < 0
        av = a0 - c[2] / (2c[3])
        if use[1][1] <= _plain(av) <= use[end][1]
            return (c[1] - c[2]^2 / (4c[3]), av, use, "fit_vertex")
        end
    end
    return (kept[k][2], a0, use, k == length(kept) ? "at_the_last_point" : k == 1 ? "at_the_first_point" : "largest_point")
end
