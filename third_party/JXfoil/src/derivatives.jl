# The derivative interface (2 Dec 2026; dual_support.jl explains the machinery). An airfoil whose coordinates carry design directions
# makes every JXfoil result carry its derivatives in those directions:
#   afd = dual_airfoil(af, dX, dY)            # dX[i, j] = d x_i / d v_j, dY likewise (n nodes x m directions)
#   r = solve_inviscid_case(afd, 5.0)          # r.cl is a dual
#   jx_value(r.cl), jx_gradient(r.cl)          # C_L and dC_L/dv (length m)
# The incidence may carry a direction of its own (dual_scalar), e.g. as direction m + 1 with dual_airfoil(...; extra=1).

"""
    dual_airfoil(af, dX, dY; extra=0) -> Airfoil

The airfoil `af` with coordinates carrying the derivative directions dX, dY (n x m: d x_i / d v_j and d y_i / d v_j) as duals of
JXfoil's tag (JXfoilTag), with `extra` further directions left zero (for the incidence, say: dual_scalar).
"""
function dual_airfoil(af::Airfoil, dX::AbstractMatrix{<:Real}, dY::AbstractMatrix{<:Real}; extra::Int = 0)
    n = length(af.x)
    size(dX, 1) == n && size(dY, 1) == n && size(dX, 2) == size(dY, 2) ||
        throw(ArgumentError("dual_airfoil: dX and dY must be $(n) x m (the airfoil's nodes by the directions)"))
    m = size(dX, 2) + extra
    D = _Dual{JXfoilTag,Float64,m}
    z = ntuple(_ -> 0.0, extra)
    x = [D(af.x[i], ForwardDiff.Partials((ntuple(j -> Float64(dX[i, j]), size(dX, 2))..., z...))) for i in 1:n]
    y = [D(af.y[i], ForwardDiff.Partials((ntuple(j -> Float64(dY[i, j]), size(dY, 2))..., z...))) for i in 1:n]
    return Airfoil(af.name, x, y)
end

"""
    dual_scalar(v, m, k) -> Dual

The number v as a dual of JXfoil's tag with m directions, carrying a unit derivative in direction k (k = 0: none).
"""
dual_scalar(v::Real, m::Int, k::Int) = _Dual{JXfoilTag,Float64,m}(Float64(v), ForwardDiff.Partials(ntuple(j -> j == k ? 1.0 : 0.0, m)))

"The value of a JXfoil result without its derivative parts (plain numbers unchanged)."
jx_value(x::Real) = _primal(x)
jx_value(x::AbstractArray) = jx_value.(x)

"The derivatives of a JXfoil result in the dual's directions (an empty vector for a plain number)."
jx_gradient(x::_Dual) = collect(ForwardDiff.partials(x).values)
jx_gradient(x::Real) = Float64[]
