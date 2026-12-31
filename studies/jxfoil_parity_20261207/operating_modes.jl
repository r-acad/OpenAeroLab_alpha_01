# Operating modes of XFOIL's OPER menu beyond "this incidence at this Reynolds and Mach number" (7 Dec 2026):
#   fixed lift           XFOIL's CL command: the incidence is found for a given lift coefficient
#   types 1, 2, 3        XFOIL's TYPE command (its routine MRCL): how the Reynolds and Mach numbers follow the lift coefficient
# XFOIL carries the lift coefficient (or the incidence) as one more unknown of its Newton systems. Here the same operating points are
# found by an outer secant iteration around the unchanged solves, each viscous solve started from the one before. The converged
# point is the same; only the path to it differs, and the solves at a given incidence, Reynolds and Mach number stay as they were.

"""
    xfoil_type_conditions(type, reynolds, mach, cl) -> (reynolds, mach)

The Reynolds and Mach numbers of an operating point with lift coefficient `cl` under XFOIL's `TYPE` (its routine MRCL):

| type | held constant              | the case                               | Reynolds number    | Mach number     |
|------|----------------------------|----------------------------------------|--------------------|-----------------|
| 1    | Re, M                      | fixed chord and speed, the lift varies | `reynolds`         | `mach`          |
| 2    | Re sqrt(C_L), M sqrt(C_L)  | fixed chord and lift, the speed varies | `reynolds/sqrt(cl)`| `mach/sqrt(cl)` |
| 3    | Re C_L, M                  | fixed lift and speed, the chord varies | `reynolds/cl`      | `mach`          |

Types 2 and 3 need positive lift. Where XFOIL silently limits the Mach number to 0.99 and the Reynolds number to 100 times its
input (near zero lift), this function throws: those limited values describe no operating point.
"""
function xfoil_type_conditions(type::Integer, reynolds::Real, mach::Real, cl::Real)
    type in (1, 2, 3) || throw(ArgumentError("type must be 1, 2 or 3 (XFOIL's TYPE)"))
    type == 1 && return float(reynolds), float(mach)
    cl > 0 || throw(ArgumentError("types 2 and 3 scale the Reynolds number with the lift coefficient and need positive lift (C_L = $(cl))"))
    re = type == 2 ? reynolds / sqrt(cl) : reynolds / cl
    m = type == 2 ? mach / sqrt(cl) : float(mach)
    m < 0.99 || throw(ArgumentError("type 2: the lift coefficient $(cl) is too low for M sqrt(C_L) = $(mach) (Mach number $(m))"))
    re <= 100 * reynolds || throw(ArgumentError("type $(type): the lift coefficient $(cl) is too low (Reynolds number $(re), more than 100 times the input)"))
    return float(re), float(m)
end

_no_duals_with_types(airfoil, x) = (_isdual(eltype(airfoil.x)) || _isdual(x)) &&
    throw(ArgumentError("fixed lift and types 2, 3 take plain numbers: for derivatives use the solved incidence and the actual Reynolds and Mach numbers"))

# the inviscid solve at a given incidence under type 2 (type 3 leaves the Mach number alone): the Mach number follows the lift
function _inviscid_alpha_type(airfoil::Airfoil, alpha_deg::Real, mach::Real, type::Integer; kw...)
    type in (1, 2, 3) || throw(ArgumentError("type must be 1, 2 or 3 (XFOIL's TYPE)"))
    (type != 2 || mach == 0) && return solve_inviscid_case(airfoil, alpha_deg; mach = mach, kw...)
    _no_duals_with_types(airfoil, alpha_deg)
    solve(c) = solve_inviscid_case(airfoil, alpha_deg; mach = xfoil_type_conditions(2, 1.0, mach, c)[2], kw...)
    c0 = solve_inviscid_case(airfoil, alpha_deg; kw...).cl                  # the incompressible lift starts the iteration
    res = solve(c0); r0 = res.cl - c0
    c1 = c0 + r0
    for _ in 1:30
        res = solve(c1); r1 = res.cl - c1
        abs(r1) <= 1.0e-7 && return res
        c2 = (r1 == r0) ? c1 + r1 : c1 - r1 * (c1 - c0) / (r1 - r0)
        c0, r0, c1 = c1, r1, c2
    end
    throw(ErrorException("type 2: the Mach number did not settle at incidence $(alpha_deg) (M sqrt(C_L) = $(mach))"))
end

"""
    solve_inviscid_case_cl(airfoil, cl; mach = 0.0, type = 1, alpha_guess = nothing, kwargs...) -> CaseResult

The inviscid flow at a given lift coefficient (XFOIL's `CL` command without `VISC`): the incidence is the unknown, returned in the
result's `alpha_deg`. With `type = 2` the keyword `mach` is M sqrt(C_L) (see [`xfoil_type_conditions`](@ref)). Other keywords go to
`solve_inviscid_case`.
"""
function solve_inviscid_case_cl(airfoil::Airfoil, cl::Real; mach::Real = 0.0, type::Integer = 1,
        alpha_guess::Union{Nothing,Real} = nothing, kwargs...)
    _no_duals_with_types(airfoil, cl)
    m = xfoil_type_conditions(type, 1.0, mach, cl)[2]
    slope = 2pi * (pi / 180) / sqrt(1 - m^2)                               # per degree: the first step only
    solve(a) = solve_inviscid_case(airfoil, a; mach = m, kwargs...)
    a0 = isnothing(alpha_guess) ? 0.0 : float(alpha_guess)
    res = solve(a0); r0 = res.cl - cl
    abs(r0) <= 1.0e-7 && return res
    best = res; a1 = a0 - r0 / slope
    for _ in 1:30
        res = solve(a1); r1 = res.cl - cl
        abs(r1) < abs(best.cl - cl) && (best = res)
        abs(r1) <= 1.0e-7 && return res
        a2 = (r1 == r0) ? a1 - r1 / slope : a1 - r1 * (a1 - a0) / (r1 - r0)
        # the panel solution is in single precision: once the steps no longer move the lift, the best incidence is the answer
        abs(a2 - a1) < 1.0e-6 && abs(best.cl - cl) <= 4 * eps(Float32) * max(1.0, abs(cl)) && return best
        a0, r0, a1 = a1, r1, a2
    end
    abs(best.cl - cl) <= 1.0e-5 && return best
    throw(ErrorException("the inviscid incidence for C_L = $(cl) was not found (closest: C_L $(best.cl) at $(best.alpha_deg) deg)"))
end

function _with_provenance(result::CoupledCaseResult, converged::Bool, status::Symbol, note::AbstractString)
    p = result.provenance
    msg = isempty(p.failure_message) ? String(note) : p.failure_message * " | " * note
    return CoupledCaseResult(result.alpha_deg, result.reynolds, result.ncrit, result.cl, result.cd, result.cm_c4, result.top_xtr,
        result.bot_xtr, result.coupling_iterations, result.coupling_residual, result.upper, result.lower, result.inviscid,
        SolverProvenance(p.backend, p.selection, converged, status, msg, p.iterations, p.selected_iteration, p.selected_residual))
end

# the viscous solve at a given incidence under types 2 and 3: the Reynolds and Mach numbers follow the lift of the solution
function _viscal_alpha_type(airfoil::Airfoil, alpha_deg::Real, type::Integer; reynolds::Real, mach::Real,
        flow::Union{Nothing,BLFlowParams}, continuation_seed::Union{Nothing,CoupledCaseResult}, cl_tol::Real = 5.0e-5,
        max_outer::Integer = 10, kw...)
    type in (2, 3) || throw(ArgumentError("type must be 1, 2 or 3 (XFOIL's TYPE)"))
    isnothing(flow) || throw(ArgumentError("with type 2 or 3 the Reynolds and Mach numbers follow the lift: give them by the keywords reynolds and mach, not by a flow record"))
    _no_duals_with_types(airfoil, alpha_deg)
    seed = continuation_seed
    function solve(c)
        re, m = xfoil_type_conditions(type, reynolds, mach, c)
        r = solve_coupled_case_viscal(airfoil, alpha_deg; reynolds = re, mach = m, flow = nothing, continuation_seed = seed, kw...)
        (r.provenance.converged && isfinite(r.cl)) && (seed = r)
        return r
    end
    c0 = (!isnothing(seed) && isfinite(seed.cl) && seed.cl > 0) ? float(seed.cl) :
        _inviscid_alpha_type(airfoil, alpha_deg, mach, type).cl
    res = solve(c0)
    (res.provenance.converged && isfinite(res.cl)) || return res
    r0 = res.cl - c0
    abs(r0) <= cl_tol && return res
    c1 = c0 + r0
    for _ in 2:max_outer
        res = solve(c1)
        (res.provenance.converged && isfinite(res.cl)) || return res
        r1 = res.cl - c1
        abs(r1) <= cl_tol && return res
        c2 = (r1 == r0) ? c1 + r1 : c1 - r1 * (c1 - c0) / (r1 - r0)
        abs(c2 - c1) > 2 * abs(r1) + 1.0e-4 && (c2 = c1 + r1)             # a secant step spoilt by the solves' own tolerance
        c0, r0, c1 = c1, r1, c2
    end
    return _with_provenance(res, false, :type_not_settled,
        "type $(type): the lift that sets the Reynolds and Mach numbers did not settle (last difference $(round(res.cl - c0; sigdigits = 3)))")
end

"""
    solve_coupled_case_viscal_cl(airfoil, cl; reynolds, mach = 0.0, type = 1, alpha_guess = nothing,
                                 cl_tol = 5e-5, max_outer = 12, continuation_seed = nothing, kwargs...) -> CoupledCaseResult

The viscous flow at a given lift coefficient (XFOIL's `CL` command): the incidence is the unknown, returned in the result's
`alpha_deg`; the result's `reynolds` is the actual Reynolds number. With `type = 2` the keywords `reynolds` and `mach` are
Re sqrt(C_L) and M sqrt(C_L), with `type = 3` Re C_L and M ([`xfoil_type_conditions`](@ref) gives the actual numbers). The other
keywords (`ncrit`, `xtr_top`, `xtr_bot`, ...) go to `solve_coupled_case_viscal`.

The incidence is found by a secant iteration on converged solves, each started from the one before, until the lift is within
`cl_tol` of `cl` (the default is half a unit of the fourth decimal, XFOIL's printed precision; two solves at the same point repeat
to about 2e-5, so a much smaller value cannot be met). A lift that is not reached (above the maximum lift, or a solve that fails on the way) is returned as not
converged with status `:cl_not_reached`, holding the closest converged solve.
"""
function solve_coupled_case_viscal_cl(airfoil::Airfoil, cl::Real; reynolds::Real = 1.0e5, mach::Real = 0.0, type::Integer = 1,
        alpha_guess::Union{Nothing,Real} = nothing, cl_tol::Real = 5.0e-5, max_outer::Integer = 12,
        continuation_seed::Union{Nothing,CoupledCaseResult} = nothing, kwargs...)
    _no_duals_with_types(airfoil, cl)
    (type == 1 || isnothing(get(kwargs, :flow, nothing))) ||
        throw(ArgumentError("with type 2 or 3 the Reynolds and Mach numbers follow the lift: give them by the keywords reynolds and mach, not by a flow record"))
    re, m = xfoil_type_conditions(type, reynolds, mach, cl)
    mflow = isnothing(get(kwargs, :flow, nothing)) ? m : Float64(kwargs[:flow].minf)
    slope0 = 2pi * (pi / 180) / sqrt(1 - mflow^2)                          # per degree: the first step, and the yardstick of later ones
    seed = continuation_seed
    a = !isnothing(alpha_guess) ? float(alpha_guess) :
        !isnothing(seed) ? float(seed.alpha_deg) + (cl - seed.cl) / slope0 :
        solve_inviscid_case_cl(airfoil, cl; mach = mflow).alpha_deg
    slope = slope0; best = nothing; last = nothing; a_good = NaN; r_good = NaN
    for _ in 1:max_outer
        res = solve_coupled_case_viscal(airfoil, a; reynolds = re, mach = m, continuation_seed = seed, kwargs...)
        last = res
        if !(res.provenance.converged && isfinite(res.cl))
            a = isfinite(a_good) ? 0.5 * (a + a_good) : 0.5 * a            # half way back to the last converged incidence (none yet: half the incidence)
            continue
        end
        r = res.cl - cl
        (isnothing(best) || abs(r) < abs(best.cl - cl)) && (best = res)
        abs(r) <= cl_tol && return res
        if isfinite(a_good) && a != a_good
            s = (r - r_good) / (a - a_good)
            (0.2 * slope0 < s < 3 * slope0) && (slope = s)                 # else keep the last trusted slope (noise, or past the maximum lift)
        end
        a_good, r_good, seed = a, r, res
        a -= clamp(r / slope, -2.0, 2.0)
    end
    out = isnothing(best) ? last : best
    return _with_provenance(out, false, :cl_not_reached,
        "C_L = $(cl) was not reached" * (isnothing(best) ? "" : " (closest converged solve: C_L $(round(best.cl; digits = 5)) at $(round(best.alpha_deg; digits = 3)) deg)"))
end

"""
    solve_coupled_polar_viscal_cl(airfoil, cls; kwargs...) -> Vector{CoupledCaseResult}

A polar at given lift coefficients (XFOIL's `CSEQ`): `solve_coupled_case_viscal_cl` at each value of `cls` in ascending order,
marching up and then down from the value of smallest magnitude, each point started from its neighbour. Keywords as there.
"""
function solve_coupled_polar_viscal_cl(airfoil::Airfoil, cls::AbstractVector{<:Real}; kwargs...)
    list = sort!(unique(Float64.(cls)))
    isempty(list) && return CoupledCaseResult[]
    out = Vector{CoupledCaseResult}(undef, length(list))
    i0 = argmin(abs.(list))
    out[i0] = solve_coupled_case_viscal_cl(airfoil, list[i0]; kwargs...)
    for idx in ((i0 + 1):length(list), (i0 - 1):-1:1)
        seed = out[i0].provenance.converged ? out[i0] : nothing
        for i in idx
            out[i] = solve_coupled_case_viscal_cl(airfoil, list[i]; continuation_seed = seed, kwargs...)
            out[i].provenance.converged && (seed = out[i])
        end
    end
    return out
end
