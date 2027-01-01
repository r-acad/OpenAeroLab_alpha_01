# vector_dual.jl: a number that carries up to seven derivatives in one vector of the processor, for the exact matrices of the implicit solvers.
# Used by solvers/hydrofoil (cav_lin.jl) and solvers/transonic (exact/exact_lin_dual.jl). The solver's own equations run on it unchanged.
#   isdefined(Main, :Dv) || include("../shared/linear/vector_dual.jl")

"""A number with six derivatives at once, each by the arithmetic of the hydrofoil solver's one-derivative number `Dn`, digit for digit: one vector of eight, the value first, then the
derivatives (one place unused). A sum, product or quotient is one or two instructions of the processor's vector unit on all of them, and
powers, roots and exponentials are taken once. The exact matrix carries the six unknowns of a cell (jacobian_dual)."""
struct Dv <: Real
    x::NTuple{8,VecElement{Float64}}
end
const V8 = NTuple{8,VecElement{Float64}}
for (op, ir) in ((:vadd, "fadd"), (:vsub, "fsub"), (:vmul, "fmul"), (:vdiv, "fdiv"))
    @eval @inline $op(a::V8, b::V8) = Base.llvmcall($("%r = $ir <8 x double> %0, %1\nret <8 x double> %r"), V8, Tuple{V8,V8}, a, b)
end
@inline vall(s::Float64) = Base.llvmcall("%a = insertelement <8 x double> undef, double %0, i32 0\n%r = shufflevector <8 x double> %a, <8 x double> undef, <8 x i32> zeroinitializer\nret <8 x double> %r", V8, Tuple{Float64}, s)
@inline vfirst(a::V8, s::Float64) = Dv(Base.llvmcall("%r = insertelement <8 x double> %0, double %1, i32 0\nret <8 x double> %r", V8, Tuple{V8,Float64}, a, s))      # the value put in its place
@inline val(a::Dv) = a.x[1].value
@inline deriv(a::Dv, m::Int) = @inbounds a.x[m+1].value
@inline Dv(v::Float64, d::NTuple{6,Float64}) = Dv((VecElement(v), VecElement(d[1]), VecElement(d[2]), VecElement(d[3]), VecElement(d[4]), VecElement(d[5]), VecElement(d[6]), VecElement(0.0)))
@inline Dv(x::Float64) = vfirst(vall(0.0), x); @inline Dv(x::Real) = Dv(Float64(x)); @inline Dv(x::Dv) = x
@inline chain(v::Float64, g::Float64, a::Dv) = isfinite(g) ? vfirst(vmul(a.x, vall(g)), v) : vfirst(map(e -> VecElement(e.value == 0 ? 0.0 : g * e.value), a.x), v)      # the value v, the derivatives times g (nothing times an infinite slope is nothing)
Base.convert(::Type{Dv}, x::Dv) = x; @inline Base.convert(::Type{Dv}, x::Real) = Dv(x); Base.promote_rule(::Type{Dv}, ::Type{<:Real}) = Dv
@inline Base.zero(::Type{Dv}) = Dv(0.0); @inline Base.one(::Type{Dv}) = Dv(1.0); @inline Base.zero(::Dv) = Dv(0.0); @inline Base.one(::Dv) = Dv(1.0)
Base.float(x::Dv) = x; Base.isfinite(x::Dv) = all(e -> isfinite(e.value), x.x); Base.isnan(x::Dv) = any(e -> isnan(e.value), x.x)
@inline Base.:+(a::Dv, b::Dv) = Dv(vadd(a.x, b.x)); @inline Base.:-(a::Dv, b::Dv) = Dv(vsub(a.x, b.x)); @inline Base.:-(a::Dv) = Dv(vmul(a.x, vall(-1.0)))
@inline Base.:*(a::Dv, b::Dv) = (av = val(a); bv = val(b); vfirst(vadd(vmul(a.x, vall(bv)), vmul(vall(av), b.x)), av * bv))
@inline Base.:/(a::Dv, b::Dv) = (bv = val(b); q = val(a) / bv; vfirst(vdiv(vsub(a.x, vmul(vall(q), b.x)), vall(bv)), q))
@inline Base.sqrt(a::Dv) = (s = sqrt(val(a)); s > 0 ? vfirst(vdiv(a.x, vall(2s)), s) : chain(s, 1 / (2s), a))
@inline Base.abs(a::Dv) = val(a) >= 0 ? a : -a
@inline Base.tanh(a::Dv) = (t = tanh(val(a)); vfirst(vmul(a.x, vall(1 - t * t)), t))
@inline Base.exp(a::Dv) = (e = Base.exp(val(a)); vfirst(vmul(a.x, vall(e)), e)); @inline Base.log(a::Dv) = (v = val(a); vfirst(vdiv(a.x, vall(v)), Base.log(v)))
@inline Base.:^(a::Dv, n::Integer) = n == 0 ? one(Dv) : (v = val(a); chain(v^n, n * v^(n - 1), a))
@inline Base.:^(a::Dv, y::Float64) = (v = val(a); chain(v^y, y * v^(y - 1), a))
# with a plain number, whose derivatives are nothing: the same digits by one instruction instead of four
@inline Base.:*(a::Dv, s::Float64) = Dv(vmul(a.x, vall(s))); @inline Base.:*(s::Float64, a::Dv) = Dv(vmul(vall(s), a.x)); @inline Base.:/(a::Dv, s::Float64) = Dv(vdiv(a.x, vall(s)))
@inline Base.:+(a::Dv, s::Float64) = vfirst(a.x, val(a) + s); @inline Base.:+(s::Float64, a::Dv) = vfirst(a.x, s + val(a)); @inline Base.:-(a::Dv, s::Float64) = vfirst(a.x, val(a) - s); @inline Base.:-(s::Float64, a::Dv) = vfirst((-a).x, s - val(a))
for op in (:+, :-, :*, :/), I in (:Int64, :Int32, :Float32); @eval @inline Base.$op(a::Dv, s::$I) = $op(a, Float64(s)); op === :/ || @eval @inline Base.$op(s::$I, a::Dv) = $op(Float64(s), a); end
@inline Base.:<(a::Dv, b::Dv) = val(a) < val(b); @inline Base.:<=(a::Dv, b::Dv) = val(a) <= val(b); @inline Base.:(==)(a::Dv, b::Dv) = val(a) == val(b); @inline Base.isless(a::Dv, b::Dv) = val(a) < val(b)
@inline Base.max(a::Dv, b::Dv) = val(a) >= val(b) ? a : b; @inline Base.min(a::Dv, b::Dv) = val(a) <= val(b) ? a : b
for f in (:eps, :floatmin, :floatmax); @eval Base.$f(::Type{Dv}) = $f(Float64); @eval Base.$f(::Dv) = $f(Float64); end; Base.typemax(::Type{Dv}) = Dv(Inf); Base.typemin(::Type{Dv}) = Dv(-Inf)
@inline Base.hypot(a::Dv, b::Dv) = (x = val(a); y = val(b); h = hypot(x, y); h > 0 ? vfirst(vdiv(vadd(vmul(vall(x), a.x), vmul(vall(y), b.x)), vall(h)), h) : Dv(h))      # at the origin, where it has no slope: none
@inline Base.log1p(a::Dv) = (v = val(a); vfirst(vdiv(a.x, vall(1 + v)), log1p(v)))
@inline function Base.:^(a::Dv, b::Dv)
    v = val(a); y = val(b); p = a^y; all(m -> deriv(b, m) == 0, 1:7) && return p                                                  # an exponent that is a plain number in the vector's clothes
    q = val(p); vfirst(vadd(p.x, vmul(b.x, vall(q * Base.log(v)))), q)
end
@inline Base.:^(s::Real, b::Dv) = Dv(s)^b
