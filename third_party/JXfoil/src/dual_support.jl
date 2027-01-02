# Derivatives by forward-mode dual numbers (2 Dec 2026). JXfoil runs generic over the number type: with ForwardDiff.Dual inputs (the
# airfoil coordinates and/or the incidence carrying partial derivatives) every result carries its exact derivatives, to rounding, in
# all the dual's directions at once (the complex-step derivative taken to its limit, without its step). JXfoil emulates XFOIL's mixed
# precision (Float32 in the panelling, the linear solves, GGCALC and the forces; Float64 elsewhere); a precision region with plain
# numbers runs as before, and with duals runs on duals whose value and partials have that precision. With Float64 inputs nothing
# changes: _ptype(P, Float64) is P, so the Float64 path is the original code path.
import ForwardDiff
const _Dual = ForwardDiff.Dual

"""JXfoil's dual tag. ForwardDiff 1.x compares duals including their partials (== and != test the partials too; < and <= break
ties of the values on the partials), so a dual solve would branch differently from the plain solve wherever the code tests
geometric coincidence (a panel of zero length: dsm == 0) or a tie: on NACA 0012 with a camber direction that gave 158 NaN nodes.
For duals of this tag every comparison looks at the value alone, so a dual solve takes exactly the plain solve's branches and its
values are the plain solve's bit for bit. Duals of other tags keep ForwardDiff's semantics; use this tag (the derivative API
does). Where the code skips work on an exact zero (a sparse right-hand side), the derivative parts are tested explicitly
(_nonzero_any)."""
struct JXfoilTag end
"(2 Jan 2027) The tag of the derivative step of viscal_derivatives. Duals of it are in double precision also where plain numbers run in XFOIL's single precision:
a change of thickness moves the lift by the small difference of two large effects, and single precision lost a few per cent of it (2.5 % for NACA 4412 at 2 degrees, 14 % for NACA 2412 at 3)."
struct JXfoilDoubleTag end
for Tg in (:JXfoilTag, :JXfoilDoubleTag)
    for pred in (:(==), :(<), :(<=), :isless, :isequal)
        @eval Base.$pred(x::_Dual{$Tg}, y::_Dual{$Tg}) = $pred(ForwardDiff.value(x), ForwardDiff.value(y))
        for R in ForwardDiff.AMBIGUOUS_TYPES
            @eval Base.$pred(x::_Dual{$Tg}, y::$R) = $pred(ForwardDiff.value(x), y)
            @eval Base.$pred(x::$R, y::_Dual{$Tg}) = $pred(x, ForwardDiff.value(y))
        end
    end
    @eval Base.iszero(x::_Dual{$Tg}) = iszero(ForwardDiff.value(x))
end
"The number with its derivative parts under another tag; a plain number as it is."
_retag(::Type{Tg}, x::_Dual) where {Tg} = _Dual{Tg}(ForwardDiff.value(x), ForwardDiff.partials(x))
_retag(::Type, x::Real) = x

"Whether x or any of its derivative parts is nonzero (the plain test x != 0 for plain numbers)."
_nonzero_any(x::Real) = x != zero(x)
_nonzero_any(x::_Dual) = _nonzero_any(ForwardDiff.value(x)) || any(_nonzero_any, ForwardDiff.partials(x).values)

"The number type of precision P carrying the derivative parts of S: P itself for plain numbers, Dual{tag,P,N} for a Dual S."
_ptype(::Type{P}, ::Type{<:Real}) where {P<:AbstractFloat} = P
_ptype(::Type{P}, ::Type{_Dual{Tg,V,N}}) where {P<:AbstractFloat,Tg,V,N} = _Dual{Tg,_precision_under(Tg, P),N}
_precision_under(::Type, ::Type{P}) where {P} = P
_precision_under(::Type{JXfoilDoubleTag}, ::Type) = Float64

"The promoted number type of the arguments (an array counts by its element type)."
_ntype(xs...) = promote_type(map(x -> x isa AbstractArray ? eltype(x) : typeof(x), xs)...)

"x converted to precision P, keeping its derivative parts (arrays elementwise)."
_tofp(::Type{P}, x::Real) where {P<:AbstractFloat} = convert(_ptype(P, typeof(x)), x)
_tofp(::Type{P}, x::AbstractArray) where {P<:AbstractFloat} = _ptype(P, eltype(x)).(x)

"Whether a number carries derivative parts."
_isdual(::Type{<:_Dual}) = true
_isdual(::Type) = false
_isdual(x) = _isdual(typeof(x))

"The value of a number without its derivative parts (plain numbers unchanged)."
_primal(x::_Dual) = _primal(ForwardDiff.value(x))
_primal(x::Real) = x

# XFOIL's single-precision intrinsics (inviscid_solver.jl: _xfoil_log, _xfoil_atan2, _xfoil_psilin_atan2 round a promoted result, or
# call the C library, to match the Windows XFOIL binary) on duals: the value exactly as the plain path computes it, the partials
# from the analytic derivative, so a dual solve's values are the plain solve's bit for bit.
function _xfoil_log(x::_Dual{Tg,V,N}) where {Tg,V,N}
    v = ForwardDiff.value(x)
    _Dual{Tg,V,N}(_xfoil_log(v), ForwardDiff.partials(x) / v)
end
for f in (:_xfoil_atan2, :_xfoil_psilin_atan2)
    @eval function $f(y::_Dual{Tg,V,N}, x::_Dual{Tg,V,N}) where {Tg,V,N}
        yv = ForwardDiff.value(y); xv = ForwardDiff.value(x); r2 = xv * xv + yv * yv
        _Dual{Tg,V,N}($f(yv, xv), (xv * ForwardDiff.partials(y) - yv * ForwardDiff.partials(x)) / r2)
    end
    @eval $f(y::_Dual{Tg,V,N}, x::V) where {Tg,V,N} = $f(y, _Dual{Tg,V,N}(x))
    @eval $f(y::V, x::_Dual{Tg,V,N}) where {Tg,V,N} = $f(_Dual{Tg,V,N}(y), x)
end

"""In dual mode (T a dual type), throw a programming error (a missed conversion: MethodError, InexactError, TypeError) that a
numerical try/catch would otherwise swallow (skipping a station or a march, or returning NaN); plain runs are unchanged."""
_dual_rethrow(err, ::Type{T}) where {T} = (_isdual(T) && (err isa MethodError || err isa InexactError || err isa TypeError)) ? throw(err) : nothing
