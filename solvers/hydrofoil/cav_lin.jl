# The cavitation equations of the Species path as a Float64 residual on a one-block C mesh in a tunnel, with its exact
# Jacobian: the port that gives the cavitating solver steady solutions (Newton), eigenvalues (global stability), an implicit
# time step and an adjoint. Written from SPEC_species_operator.md (same folder), which records what the production code
# implements; this file is self-contained (the public tree supplies only the mesh generator).
#
# Unknowns per cell, q = (rho, u, v, a, k, omega): mixture density, velocity, the reference composition a (vapour volume
# fraction at saturation densities; the vapour mass fraction is Y = a rho_v / rho_sat(a)), and the SST pair.
# Conserved U = (rho, rho u, rho v, rho Y, rho k, rho omega). Residual R(q) = sum of outward fluxes - sources x volume, so that
# the time-accurate system is  V dU/dt = -R(q).
#
# What follows the production operator: the mixture EOS (linear liquid, isothermal vapour, guarded pressure), AUSM+-up, the
# species donor rule, full viscous stress with Green-Gauss gradients and the compact face correction, thin-layer faces on the
# wake cut, Merkle's source, SST-2003 with the Reboud correction on the eddy viscosity, the wall omega, the pressure outlet,
# the impedance inlet, slip tunnel walls.
# Deliberate differences (a Newton method needs a differentiable operator; each is a recorded deviation):
#   1. reconstruction of (rho, a, u, v) with a Venkatakrishnan limiter (production: (rho, q, u, v) with Barth-Jespersen and a
#      halving retreat); a face composition outside [0, 1] is clipped;
#   2. k and omega are advected first-order upwind and diffused with the two-point (thin-layer) form (production: limited
#      second order with a non-orthogonal correction);
#   3. no viscous traction on the outlet faces; cell centres are vertex means throughout;
#   4. everything in Float64.
# Derivatives: forward-mode dual numbers (type Dn below) with the cell colouring of the steady campaign's direct tool: one
# residual evaluation per colour and unknown, exact to round-off, no step size.
using LinearAlgebra, SparseArrays, Printf, Serialization
isdefined(Main, :FastLU) || include(joinpath(@__DIR__, "..", "shared", "linear", "fast_lu.jl")); using .FastLU          # direct_lu: the factors of the exact matrix
const CAV_HERE = @__DIR__
const CAV_REPO = normpath(joinpath(CAV_HERE, "..", ".."))
const RESULTS = get(ENV, "HYDROFOIL_RESULTS", joinpath(CAV_HERE, "results"))      # a folder for each run (tag)
const DESIGNS = get(ENV, "HYDROFOIL_DESIGNS", joinpath(CAV_HERE, "designs"))      # a folder for each design run
isdefined(Main, :CMeshGen) || include(joinpath(CAV_REPO, "src", "cmesh", "cmesh_gen.jl"))
const NQ = 6

# ---- dual numbers -----------------------------------------------------------------------------------------------------------------
struct Dn <: Real
    v::Float64
    d::Float64
end
Dn(x::Real) = Dn(Float64(x), 0.0)
Base.convert(::Type{Dn}, x::Dn) = x
Base.convert(::Type{Dn}, x::Real) = Dn(Float64(x), 0.0)
Base.promote_rule(::Type{Dn}, ::Type{<:Real}) = Dn
Base.zero(::Type{Dn}) = Dn(0.0, 0.0); Base.one(::Type{Dn}) = Dn(1.0, 0.0); Base.zero(::Dn) = Dn(0.0, 0.0); Base.one(::Dn) = Dn(1.0, 0.0)
Base.float(x::Dn) = x; Base.isfinite(x::Dn) = isfinite(x.v) && isfinite(x.d); Base.isnan(x::Dn) = isnan(x.v) || isnan(x.d)
Base.:+(a::Dn, b::Dn) = Dn(a.v + b.v, a.d + b.d); Base.:-(a::Dn, b::Dn) = Dn(a.v - b.v, a.d - b.d); Base.:-(a::Dn) = Dn(-a.v, -a.d)
Base.:*(a::Dn, b::Dn) = Dn(a.v * b.v, a.d * b.v + a.v * b.d)
Base.:/(a::Dn, b::Dn) = (q = a.v / b.v; Dn(q, (a.d - q * b.d) / b.v))
Base.sqrt(a::Dn) = (s = sqrt(a.v); Dn(s, a.d == 0 ? 0.0 : a.d / (2s)))
Base.abs(a::Dn) = a.v >= 0 ? a : -a
Base.tanh(a::Dn) = (t = tanh(a.v); Dn(t, a.d * (1 - t * t)))
Base.exp(a::Dn) = (e = Base.exp(a.v); Dn(e, a.d * e)); Base.log(a::Dn) = Dn(Base.log(a.v), a.d / a.v)   # (Base.log: run_case.jl has a variable `log`)
Base.:^(a::Dn, n::Integer) = n == 0 ? one(Dn) : Dn(a.v^n, a.d == 0 ? 0.0 : n * a.v^(n - 1) * a.d)
Base.:^(a::Dn, x::Float64) = Dn(a.v^x, a.d == 0 ? 0.0 : x * a.v^(x - 1) * a.d)
Base.:<(a::Dn, b::Dn) = a.v < b.v; Base.:<=(a::Dn, b::Dn) = a.v <= b.v; Base.:(==)(a::Dn, b::Dn) = a.v == b.v; Base.isless(a::Dn, b::Dn) = a.v < b.v
Base.max(a::Dn, b::Dn) = a.v >= b.v ? a : b; Base.min(a::Dn, b::Dn) = a.v <= b.v ? a : b
val(x::Float64) = x; val(x::Dn) = x.v
"""A number with six derivatives at once, each by the arithmetic of `Dn`, digit for digit: one vector of eight, the value first, then the
derivatives (one place unused). A sum, product or quotient is one or two instructions of the processor's vector unit on all of them, and
powers, roots and exponentials are taken once. The exact matrix carries the six unknowns of a cell (jacobian_dual)."""
struct Dv <: Real
    x::NTuple{8,VecElement{Float64}}
end
const Dual = Union{Dn,Dv}; const V8 = NTuple{8,VecElement{Float64}}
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
for op in (:+, :-, :*, :/), I in (:Int64, :Int32); @eval @inline Base.$op(a::Dv, s::$I) = $op(a, Float64(s)); op === :/ || @eval @inline Base.$op(s::$I, a::Dv) = $op(Float64(s), a); end
@inline Base.:<(a::Dv, b::Dv) = val(a) < val(b); @inline Base.:<=(a::Dv, b::Dv) = val(a) <= val(b); @inline Base.:(==)(a::Dv, b::Dv) = val(a) == val(b); @inline Base.isless(a::Dv, b::Dv) = val(a) < val(b)
@inline Base.max(a::Dv, b::Dv) = val(a) >= val(b) ? a : b; @inline Base.min(a::Dv, b::Dv) = val(a) <= val(b) ? a : b

# ---- parameters -------------------------------------------------------------------------------------------------------------------
Base.@kwdef mutable struct Par
    sigma::Float64; alpha_deg::Float64; Re::Float64
    mach::Float64 = 0.2; cprod::Float64 = 300.0; cdest::Float64 = 5.0; ratio::Float64 = 100.0; a2l_factor::Float64 = 1.4; eps_pv::Float64 = 0.1
    reboud::Symbol = :none; nreb::Float64 = 10.0; tu::Float64 = 0.001
    order::Int = 2; venkat::Float64 = 5.0                  # 1: first-order faces; the limiter's smoothing coefficient
    # derived
    U::Float64 = 0.0; uinf::Float64 = 0.0; vinf::Float64 = 0.0; qinf::Float64 = 0.0; nu::Float64 = 0.0; pv::Float64 = 0.0; a2l::Float64 = 0.0
    psm::Float64 = 0.0; afloor::Float64 = 1e-4; rl::Float64 = 0.0; rv::Float64 = 0.0; kprod::Float64 = 0.0; kdest::Float64 = 0.0
    pref::Float64 = 0.0; a2m::Float64 = 0.0; minf2::Float64 = 0.0; kinf::Float64 = 0.0; winf::Float64 = 0.0
end
"""Opt-in (run_case.jl key nutinf=<ratio>, 24 Nov 2026): the free stream's eddy viscosity over the molecular one, which with the
turbulence intensity (key tu) sets the free stream's omega = k / (ratio nu). Default 0.1 (the port's value: omega of 150 U/c at
a Reynolds number of 1e7, so the free stream's turbulence has decayed away before the section and the model's own transition
sits where it likes: on W1 the pressure side's transition point at x/c 0.05 to 0.1 kept the residual at 0.1). A ratio of 2
at 1e7 is the usual "fully turbulent" far field (omega about 5 U/c): little decay, transition at the nose. It is used when
the parameters are derived (run_case.jl sets the switches first); a saved state carries its own k and omega of the free stream."""
const NUT_INF = Ref(0.1)
"""Opt-in (run_case.jl key turb=sa [sa_ntinf=<ratio>] [sa_init=1]; 3 Dec 2026, cross-transfer plan item T4): the Spalart-Allmaras model of
the transonic Newton march (src/compressible/cmesh_steady_newton_sa_ka.jl: the standard model with ft2 and the TMR's modified vorticity
S-tilde, note 1(c)) in place of SST. Unknown 5 is nt (kinematic), its equation in the port's density-weighted form
d(rho nt)/dt + div(rho u nt) = rho [cb1 (1 - ft2) St nt - (cw1 fw - cb1 ft2 / kappa^2) (nt/d)^2 + cb2/sigma |grad nt|^2]
+ div(rho (nu + nt)/sigma grad nt); the eddy viscosity of the momentum equations nt fv1 times the Reboud factor (as SST's); nt = 0 at
the wall, nt_inf = sa_ntinf nu (3, the TMR's) in the free stream. Unknown 6 (omega) is held at the free stream's value by a trivial row
(the transonic adjoint tool's form). The exact Jacobian comes from the dual numbers (the destruction's derivatives through fw, r, ft2
and S-tilde included: the transonic march needed them by hand). Not combined with kwlag (SST's lagged matrix). Default off: SST."""
const SA_ON = Ref(false); const SA_NTINF = Ref(3.0)
"""Opt-in (run_case.jl key saomega=1, with turb=sa; 12 Dec 2026, work item WN4b, validation/acosta_wn4b_20261212): under Spalart-Allmaras
the dummy omega's entries of the time-accurate system lose their density: conserved() row 6 is V omega (not V rho omega) and mass_matrix()
row 6 is V on omega alone (not V omega on the density and V rho on omega), so M = dU/dq still holds for the time-accurate march (BDF2,
tcorr). Reason (validation/acosta_fix_20261211, RESULTS.md sections 1 and 4): the residual's row 6 is the trivial (omega - omega_inf) U V,
but the pseudo-time step kept rho omega, so omega grew as 1/density in a cavity cell that empties (1.9e7 omega_inf at (234, 1) of
acfx3_1330a) and that one dummy row became the whole reported residual (9.8e4 against 0.011 in the five physical rows). The residual,
the Jacobian, the rows 1-5 of M and U and every converged state are unchanged. Under SA the residual's rows 1-5 and the trust region do
not read omega; newton!'s kwdiag (c omega times M's diagonal on the nt and omega rows: c omega rho V on both without the key; with it c omega V on omega's row, the nt row unchanged) and tlocal's measure do (the Acosta
battery uses neither). With the key omega is no longer driven, but an omega already inflated relaxes only by U / (1 / dtau + U) of its
excess a step (wall cells at CFL 20: about 1e-5): reset it first (diag/sa_omega_reset.jl). Inert under SST (SA_ON false). Default 0: bitwise as before."""
const SA_OMEGA = Ref(0)
const SA_CB1 = 0.1355; const SA_SIGMA = 2 / 3; const SA_CB2 = 0.622; const SA_KAPPA = 0.41; const SA_CW2 = 0.3; const SA_CW3 = 2.0
const SA_CV1 = 7.1; const SA_CT3 = 1.2; const SA_CT4 = 0.5; const SA_CV2 = 0.7; const SA_CV3 = 0.9
const SA_CW1 = SA_CB1 / SA_KAPPA^2 + (1 + SA_CB2) / SA_SIGMA
"Fill the derived constants (SPEC section 1: lattice units, chord 1, free-stream density 1)."
function derive!(P::Par)
    cs2 = 2 / 3; P.U = P.mach * sqrt(1.4 * cs2); P.uinf = P.U * cosd(P.alpha_deg); P.vinf = P.U * sind(P.alpha_deg)
    P.qinf = 0.5 * P.U^2; P.nu = P.U / P.Re; P.pv = P.eps_pv * P.sigma * P.qinf; P.a2l = P.a2l_factor * cs2
    P.psm = 0.05 * min(P.pv, P.sigma * P.qinf)
    target = P.pv + P.sigma * P.qinf; raw = target - P.psm^2 / (4 * target); d = (raw - P.pv) / P.a2l
    P.rl = 0.5 * (1 + sqrt(1 - 4d)); P.rv = P.rl / P.ratio
    P.kprod = P.cprod * P.U / P.pv; P.kdest = P.cdest * P.U / P.pv
    p, c2 = eos(P, 1.0, 0.0); P.pref = p; P.a2m = c2; P.minf2 = P.U^2 / max(c2, 1e-6)
    P.kinf = 1.5 * (P.tu * P.U)^2; P.winf = P.kinf / (NUT_INF[] * P.nu)
    SA_ON[] && (P.kinf = SA_NTINF[] * P.nu)                       # Spalart-Allmaras: unknown 5 is nt, its free-stream value (see SA_ON)
    P
end
make_par(; kw...) = derive!(Par(; kw...))

# ---- equation of state ---------------------------------------------------------------------------------------------------------
"Raw pressure x of the mixture root and dx/drho at fixed composition (SPEC section 1)."
@inline function eos_raw(P::Par, rho, a)
    L = (1 - a) / (P.rl * P.a2l); rsat = P.rl * (1 - a) + P.rv * a
    A = rho * L; B = rsat - rho * (1 - a) - rho * P.pv * L; C = -rho * a * P.pv
    sq = sqrt(B * B - 4 * A * C)
    x = if A > 0
        if B >= 0
            qq = -0.5 * (B + sq); qq < 0 ? C / qq : zero(sq)
        else
            (-0.5 * (B - sq)) / A
        end
    else
        B > 0 ? -C / B : zero(sq)
    end
    den = sq > 1e-30 ? sq : oftype(sq, 1e-30)
    x, x * rsat / (rho * den)
end
"Guarded pressure and squared sound speed."
@inline function eos(P::Par, rho, a)
    x, dx = eos_raw(P, rho, a); s = sqrt(x * x + P.psm^2)
    0.5 * (x + s), max(0.5 * dx * (1 + x / s), P.afloor * P.pv / P.rl)
end
"Density at a guarded pressure and composition (the inverse of `eos`)."
@inline function rho_of(P::Par, p, a)
    x = p - P.psm^2 / (4p); L = (1 - a) / (P.rl * P.a2l); rsat = P.rl * (1 - a) + P.rv * a
    rsat / (1 - (x - P.pv) * (L + a / x))
end
@inline massfrac(P::Par, a) = a * P.rv / (P.rl * (1 - a) + P.rv * a)
"Void fraction (vapour volume fraction at the local pressure)."
@inline function void(P::Par, p, a)
    x = p - P.psm^2 / (4p); Lp = 1 - (x - P.pv) / (P.rl * P.a2l)
    av = (iszero(a) && iszero(x)) ? zero(a * x) : a * P.pv / x     # a liquid cell AT the pressure guard's floor (raw pressure exactly zero): no vapour, not 0 / 0 (26 Nov 2026: the wetted solve with muratio returned not-a-number)
    av / ((1 - a) * Lp + av)
end
"""Opt-in (run_case.jl key src_smooth=<w>): the two switches of Merkle's source, max(p_v - p, 0) and max(p - p_v, 0), become a
ramp with a continuous slope over |p - p_v| < w p_v ((x + e)^2 / (4 e), e = w p_v; exactly the switch outside the band).
The Jacobian is then continuous across p = p_v. Reason (ledger, 24 Nov 2026, the stall at sigma 1.04): the cells of the
cavity's closure sit within 0.5 to 2.5 % of p_v, the source's slope differs by up to 60 times between the two sides, and the
Newton step crosses the switch in a whole column. Default 0: the sharp switch."""
const SRC_SMOOTH = Ref(0.0)
"""Opt-in (run_case.jl key nuclei=<a0>; rampable in physical time; 27 Nov 2026): a background content of NUCLEI in the liquid: the composition the
incoming liquid carries (so far exactly zero) and the level the condensation takes the composition down to (so far zero): the source is
E (1 - a) - D (a - a0). a0 is the void the nuclei have at the vapour pressure; at a pressure p they are compressed to a0 p_v / p (the vapour
phase of this model is an ideal gas), so 1e-5 is 2e-7 at the free stream's pressure of real water at these cavitation numbers: clean water.
Reason (the real-water sweep stopped at sigma 0.880 in four different set-ups; diag/front_map.jl rx5_0890 rx9_0870): as the cavity grows its
first column at the nose re-wets, and through that hand-over the column's cells hold 1e-4 to 1e-7 of vapour left over from the cavity at
pressures of 1.5 to 4 p_v. With a liquid as stiff as water a void of 6e-6 is worth 1.6 p_v of pressure, so those leftovers decide whether a
cell is liquid or cavity, the condensation removes them exponentially and never completely, and nothing in the model sets their level.
With nuclei every liquid cell carries the same known content, the equation of state near the vapour pressure is the same everywhere, and the
change from wet to cavitating is continuous (the nuclei expand as the pressure falls to p_v, then evaporation takes over). Every published
cavitation model has such a content (Schnerr and Sauer's nuclei density, Zwart's nucleation volume fraction, Singhal's gas). Default 0."""
const NUCLEI = Ref(0.0)
@inline ramp(x, e) = x >= e ? x : (x <= -e ? zero(x) : (x + e) * (x + e) / (4 * e))
"""Opt-in (run_case.jl key cond_cap=<f>, 26 Nov 2026): the condensation of nearly pure vapour is no faster than it is at a density ratio of f.
Merkle's source carries the factor rho rho_l rho_v / rsat^2 (rsat the mixture's density at saturation), which for the condensation
term rises from rho_v in a liquid with a little vapour to rho_l in pure vapour: at the real ratio 43,197 pure vapour under any
overpressure is gone in a few millionths of a chord time, 432 times faster than with the stand-in liquid (ratio 100). A cell of
the cavity's end that has to give up its vapour then sits on the toe of the (smoothed) switch, where the source's linearisation
holds over 2 % of the vapour pressure, and one linearised step asks its neighbours for several free-stream speeds: every
real-water march that had to let the cavity's end RETREAT by a cell broke there (rwz_0950, rwz3_0950, rwz4_0950; growth, which
is evaporation at a rate that carries rho_v, never did). With the cap the condensation term's 1 / rsat is cut smoothly at a
mixture of 1 / f liquid by volume: vapour under an overpressure of half the vapour pressure condenses within about a cell.
It changes the model where pure vapour meets a pressure above the vapour pressure, nowhere else. Default 0: off."""
const COND_CAP = Ref(0.0)
"""Opt-in (run_case.jl keys source=ss ss_chord=<m> [ss_n0=<m^-3>] [ss_dnuc=<m>]; 3 Dec 2026, cross-transfer plan item F1): the
Schnerr-Sauer source of the version-1 species solver (`_ss_terms`, src/cavitation/cmesh_cav_species.jl; the OpenFOAM v11 form:
Cv = Cc = 1, the 0.01 p_v regularisation, the nucleus seed alpha_nuc), a rate of the reference composition S = Da/Dt converted
to vapour mass exactly as Merkle's is (rho rl rv / rsat^2 S). A fixed number N0 = n0 c^3 of nuclei per chord^3, each of radius
R(a), 3/R = c3 [(1-a)/(a + alpha_nuc)]^(1/3), c3 = 3 cbrt(4 pi N0/3), grow or collapse at the inertia-free Rayleigh speed
V(d) = sqrt(2/(3 rl)) d / sqrt(|d| + 0.01 p_v), d = p_v - p: S = K V, K = (a + alpha_nuc)(1-a) 3/R for d > 0 (vaporisation from
the seed) and a (1-a) 3/R for d <= 0 (condensation); alpha_nuc = V_n/(1 + V_n), V_n = pi N0 D^3/6, D = d_nuc/c. Defaults n0
1.6e13 per m^3 and d_nuc 2e-6 m (version 1's, OpenFOAM's tutorial constants, not a tunnel measurement); the chord has no default.
S does not depend on the density ratio and has no rate constant: in the port's units (chord 1, free-stream speed U) it is fixed
by n0, d_nuc and the chord. Not combined with Merkle's switches (src_smooth, nuclei, cond_cap). Default off: Merkle, bitwise."""
const SS_ON = Ref(false); const SS_C3 = Ref(0.0); const SS_AN = Ref(0.0)
"Schnerr-Sauer rate of the reference composition, S = Da/Dt (see SS_ON)."
@inline function ss_rate(P::Par, a, p)
    w = 1 - a; w <= 0 && return zero(a * p)                     # no liquid: no source
    aa = a + SS_AN[]; R3 = SS_C3[] * (w / aa)^(1 / 3)            # 3/R(a)
    d = P.pv - p; V = sqrt(2 / (3 * P.rl)) * d / sqrt(abs(d) + 0.01 * P.pv)
    (d > 0 ? aa * w * R3 : a * w * R3) * V
end
"Merkle source of vapour mass per unit volume (the Schnerr-Sauer source instead when SS_ON)."
@inline function merkle(P::Par, rho, a, p)
    e = SRC_SMOOTH[] * P.pv; rsat = P.rl * (1 - a) + P.rv * a
    SS_ON[] && return rho * P.rl * P.rv / (rsat * rsat) * ss_rate(P, a, p)
    E = P.kprod * (e > 0 ? ramp(P.pv - p, e) : max(P.pv - p, zero(p))); D = P.kdest * (e > 0 ? ramp(p - P.pv, e) : max(p - P.pv, zero(p)))
    if NUCLEI[] > 0                                                # condensation takes the composition down to the nuclei's level (see NUCLEI)
        COND_CAP[] > 0 || return rho * P.rl * P.rv / (rsat * rsat) * (E * (1 - a) - D * (a - NUCLEI[]))
        rcn = sqrt(rsat * rsat + (P.rl / COND_CAP[]) * (P.rl / COND_CAP[]))
        return rho * P.rl * P.rv / rsat * (E * (1 - a) / rsat - D * (a - NUCLEI[]) / rcn)
    end
    COND_CAP[] > 0 || return rho * P.rl * P.rv / (rsat * rsat) * (E * (1 - a) - D * a)
    rc = sqrt(rsat * rsat + (P.rl / COND_CAP[]) * (P.rl / COND_CAP[]))      # the condensation's 1 / rsat cut at a mixture of 1 / f liquid by volume
    rho * P.rl * P.rv / rsat * (E * (1 - a) / rsat - D * a / rc)
end
"Reboud factor on the eddy viscosity."
@inline function reboud(P::Par, rho, a, p)
    P.reboud === :none && return one(rho)
    if P.reboud === :v1
        return (P.rv < rho < P.rl) ? (P.rv + (rho - P.rv)^P.nreb / (P.rl - P.rv)^(P.nreb - 1)) / rho : one(rho)
    end
    b = P.reboud === :v2 ? a : void(P, p, a)
    (0 < b < 1) ? (P.rv + (1 - b)^P.nreb * (P.rl - P.rv)) / (P.rv + (1 - b) * (P.rl - P.rv)) : one(rho)
end

# ---- AUSM+-up (SPEC section 2) ---------------------------------------------------------------------------------------------
@inline M1p(M) = 0.5 * (M + abs(M)); @inline M1m(M) = 0.5 * (M - abs(M))
@inline M2p(M) = 0.25 * (M + 1) * (M + 1); @inline M2m(M) = -0.25 * (M - 1) * (M - 1)
@inline M4p(M) = abs(M) >= 1 ? M1p(M) : M2p(M) * (1 - 2 * M2m(M))
@inline M4m(M) = abs(M) >= 1 ? M1m(M) : M2m(M) * (1 + 2 * M2p(M))
@inline P5p(M, al) = abs(M) >= 1 ? M1p(M) / M : M2p(M) * ((2 - M) - 16 * al * M * M2m(M))
@inline P5m(M, al) = abs(M) >= 1 ? M1m(M) / M : M2m(M) * ((-2 - M) + 16 * al * M * M2p(M))
"""Opt-in (run_case.jl key upw_smooth=<e>): the upwind choices of a face are made smooth through zero mass flux. Over a band of
the face Mach number |M| < d, d = e U / a_face (a normal speed of e times the free stream's), the density of the mass flux and
the transported velocity are blended between the two sides with the weight w = t^2 (3 - 2t), t = (M + d) / (2d), of the left
state (1 and 0 outside the band: the upwind choice), so the mass and momentum fluxes have a continuous derivative and still
vanish with M. Reason (ledger, 24 Nov 2026, the stall at sigma 1.04): at the cavity's closure the mass flux between the first
two rows of cells at the wall is near zero and changes sign from iterate to iterate, and the upwind density differs by a
factor 4 between its two sides. `UPW_SCALAR`: the transported composition, k and omega: 0 keep the sharp upwind choice (a
positive scheme), 1 take the same blend, a value between (key upw_scalar=<e_s>, 24 Nov 2026) keep an upwind flux whose |m| is
rounded at zero over a band of e_s times the free stream's speed times the face's density: f = m+ s_L + m- s_R with
m+- = (m +- |m|*) / 2, |m|* = (m^2 + es^2) / (2 es) inside the band. It is smooth through zero flux AND positive (m+ >= 0 >= m-),
at the price of a diffusion of es / 2 across a face of zero flux. Reasons: with the mass flux's blend (0.05 U) the composition
is transported without any upwinding wherever the flow is slow, the whole inside of a cavity next to the wall, and the solve
degrades (c_w093: the residual rises from 1e-4 to 0.1); a narrow blend of the two sides (first form of this key, c_x093,
c_y093) removes the kink but is not positive: the converged state then needs a composition below zero in liquid cells
downstream (568 cells, 1e-6), the solver's clamp to [0, 1] holds them at zero, and Newton proper stops at 5e-5 with the
residual in the liquid's mass and momentum rows. Default 0: the sharp upwind choice everywhere.
`UPW_SDENS` (key upw_sdens=harm): the density in the band's width is the harmonic mean of the two sides' (close to the lighter
side's) instead of the mass flux's own. Reason: across the cavity's surface the mass flux's density is near half the liquid's,
the band is then 50 times the vapour side's fluxes, and the diffusion of vapour through the surface (es / 2 per unit of
mass-fraction difference) exceeds the vapour carried along the cavity: c_z093 converged, but with the drag 2.6 % and the vapour
volume 7 % away from the sharp scheme's. Default: the mass flux's density (what c_z093 used)."""
const UPW_SMOOTH = Ref(0.0)
const UPW_SCALAR = Ref(0.0)
const UPW_SDENS = Ref(0)
"""Opt-in (run_case.jl key upw_harm=<t>, 0 to 1; 26 Nov 2026): with upw_smooth, the density of a face's mass flux is t times a blend
about the HARMONIC mean of the two sides' (the harmonic mean at zero flux, the upwind side's at the band's edge, smooth step between)
plus 1 - t times the blend of the two sides themselves (upw_smooth's own). Reason: the mass flux rho_face(u_n) u_n of upw_smooth's
blend is not monotone in the normal speed when the two densities differ by more than about three: towards the lighter side's
upwind value it rises, peaks at 0.087 rho_dense e U (near u_n = 0.4 e U) and falls back to rho_light e U at the band's edge. A light
cell that has to pass more than that peak through such a face has no state nearby (the real-water sweep: the face above cell
(192, 2) carried 40 % of its peak at sigma 0.99, 97 % at 0.93 and 99.8 % in the step that could not be solved at 0.912; scratch
face_band.jl), and cells on the flat top are soft (an iteration asked the front's wall cell for composition 0.94 to 0.76). About
the harmonic mean (between the lighter density and twice it) the flux is smooth, zero at zero speed and monotone on both sides
for any pair of densities (on the lighter side its slope stays above 0.75 of the lighter density). It changes the discretisation
at faces slower than the band (the wall-normal faces near the wall): moved from 0 to 1 in physical time (ramp=upw_harm:1:0.02).
Default 0: upw_smooth's own blend."""
const UPW_HARM = Ref(0.0)
"""Opt-in (run_case.jl key mo_smooth=<t>, 0 to 1; 26 Nov 2026): the cut-off of AUSM+-up's Mach scaling, Mo^2 = max(Mb2, M_inf^2), is t times
the smooth maximum (Mb2 + M_inf^2 + sqrt((Mb2 - M_inf^2)^2 + M_inf^4 / 4)) / 2 plus 1 - t times the sharp one. The smooth form is 6 %
above M_inf^2 at zero face Mach number and 25 % above at the corner. Reason: the sharp maximum is a corner of the mass flux's
pressure term, whose coefficient 1 / (Mo (2 - Mo)) has the slope 1250 at Mo = 0.02 (real water) against 12 at 0.2 (the stand-in
liquid); a wall-normal face in the mixture whose mean normal speed sits at M_inf times the mixture's sound speed (0.0045 U) holds
Newton in a cycle of two iterates: the design tool's real-water flows frozen at 1.2e-4 to 8e-4 with the residual in the
y-momentum of the two cells of one face (opt_sw4, opt_sw5; scan_dir.jl: linear to 0.8 of the Newton step, back to the full
residual at 1.0, the face's Mb2 crossing M_inf^2 in between). Default 0: the sharp maximum."""
const MO_SMOOTH = Ref(0.0)
"""Opt-in (run_case.jl key lim_smooth=<t>, 0 to 1; 26 Nov 2026): the slope limiter of the TWO VELOCITIES' second-order reconstruction WITHOUT its switches, weight t
(1: the smooth form alone; rampable in physical time). The limiter in use takes (a) the smallest and largest of a cell's and its four neighbours'
values, (b) the smallest of the four faces' limiters, not above 1, and (c) the smaller of density's and composition's. Each is continuous with a
jump of slope. Reason (opt_sw9's trimmed flow, stuck at 2.028e-4; diag/limiter_cell.jl): cell (199, 17) at the cavity's outer edge is a local
maximum of u within 2e-5 of its east neighbour's value; which of the two is the largest changes twice along one Newton step, the face value
follows the neighbour on one side of the switch and the cell on the other, and the y-momentum row's slope changes 2.45-fold: the step lands as far
beyond the answer as it started before it. The smooth form: (a) the extremes as hard extreme + w log(sum exp((difference - extreme) / w)) over the
cell (difference 0) and its neighbours, w the limiter's own smoothing scale (K h)^1.5 (times U for the velocities): equal to the hard extreme when
one value stands out by more than w, up to w log 5 beyond it when all are equal; (b) each face's limiter capped at 1 with a rounded corner between
0.96 and 1.04, then the power mean of exponent -8 of the four (1 when all are 1, within 19 % above the smallest otherwise). Density and composition
keep the limiter in use, switches (a) to (c) included (see the note in residual!). The first-order zone (MIX_FIRST) multiplies the result as before.
Default 0: the limiter in use, unchanged."""
const LIM_SMOOTH = Ref(0.0)
"""Opt-in (run_case.jl key shear_floor=<cf>; 27 Nov 2026, from the transonic solver: src/cmesh/cmesh_flux_core.jl, `_fvflux_ausmup` and
`_shear_floor_speed`): AUSM+-up convects the tangential velocity with the mass flux, a shear dissipation |mdot| that vanishes on faces the flow
runs along; its coefficient becomes sqrt(mdot^2 + (rho_m s)^2), s = cf (5/18) sqrt(6/1.4) min(c_face, |u|max), rho_m the mean face density.
Reason (development notes, 20 Nov): on such faces AUSM+-up leaves a cell-to-cell shear mode undamped at every Mach number; in far-wake cells of
aspect ratio about 200 the pseudo-time march amplifies it. The transonic solver's entropy floor has no counterpart here: the mixture is
barotropic (no energy equation), and its density jump at constant pressure is the cavity's phase jump. Use cf = 0.15. Default 0: off."""
const SHEAR_FLOOR = Ref(0.0)
"""Opt-in (run_case.jl key lsq_unit=1; 27 Nov 2026, from PBCav's "LUW"): the reconstruction gradients' least squares with UNIT weights
instead of 1/|d|^2. Reason (PBCav's record of 15 Oct: an outlet cell of aspect ratio 4,000): with 1/|d|^2 the deferred upwind correction had a
gain of 458 and a positive eigenvalue (+852), amplified at any time step; unit weights gave a gain below 0.87 and 400 steps without a
rejection. Default 0: the 1/|d|^2 weights."""
const LSQ_UNIT = Ref(0)
"""Opt-in (run_case.jl key venkat_chord=<kappa>; 27 Nov 2026, from the transonic solver's `:venkat_chord`): the two velocities' limiter
smoothing scale FIXED, eps^2 = kappa^3 U^2, instead of (venkat sqrt(cell area))^3 U^2. Reason (STATUS 13-14 Nov): with the cell-size form
eps is about 1e-16 in boundary-layer and near-wake cells and the limiter acts as a hard limiter (62 % of cells in the transonic solver),
whose switches a Newton step crosses; kappa 0.2 limits shocks only. Density and composition keep the limiter in use (the cavity's
interface). Default 0: the cell-size form."""
const VENKAT_CHORD = Ref(0.0)
"""Opt-in (run_case.jl key upw_sharm=<t>, 0 to 1; 26 Nov 2026): the density in the width of the scalars' band (upw_scalar) goes from the two sides'
blend (t = 0) to their harmonic mean (t = 1, what upw_sdens=harm sets at once) along the geometric path blend^(1 - t) harmonic^t, so that
it can be moved in physical time (ramp=upw_sharm:1:0.02). Reason: with the blend the band at a face between a wall cell of vapour and the
mixture above it is 0.005 U times half the DENSE side's density, a hundred to a thousand times that face's own mass flux in real water:
the composition is then exchanged across the cavity's surface by diffusion alone, the vapour cell's composition is a balance of that
diffusion against evaporation, and its vapour equation is what the time steps at the cavity's front could not solve once the mass flux
itself was monotone (sig_0930, shf6_1011: the vapour row of cells (187, 1), (188, 1)). Default 0."""
const UPW_SHARM = Ref(0.0)
@inline upw_weight(M, d) = (t = (M + d) / (2 * d); t <= 0 ? zero(t) : (t >= 1 ? one(t) : t * t * (3 - 2 * t)))
"Mass and momentum flux per unit area through a face with unit normal (nx, ny); returns (mdot, fx, fy, w): w the weight of the left state in the transported quantities."
@inline function ausm(P::Par, rL, uL, vL, pL, c2L, rR, uR, vR, pR, c2R, nx, ny)
    unL = uL * nx + vL * ny; utL = -uL * ny + vL * nx; unR = uR * nx + vR * ny; utR = -uR * ny + vR * nx
    af = 0.5 * (sqrt(c2L) + sqrt(c2R)); Mb2 = 0.5 * (unL * unL + unR * unR) / (af * af)
    mcut = max(Mb2, oftype(Mb2, P.minf2))
    if MO_SMOOTH[] > 0                                             # the cut-off as a smooth maximum (see MO_SMOOTH)
        mcut = (1 - MO_SMOOTH[]) * mcut + MO_SMOOTH[] * 0.5 * (Mb2 + P.minf2 + sqrt((Mb2 - P.minf2) * (Mb2 - P.minf2) + 0.25 * P.minf2 * P.minf2))
    end
    Mo = sqrt(min(one(Mb2), mcut)); fa = Mo * (2 - Mo)
    ML = unL / af; MR = unR / af; rf = 0.5 * (rL + rR)
    Mh = M4p(ML) + M4m(MR) - (0.25 / fa) * max(1 - Mb2, zero(Mb2)) * (pR - pL) / (rf * af * af)
    al = 0.1875 * (-4 + 5 * fa * fa); Pp = P5p(ML, al); Pm = P5m(MR, al)
    pf = Pp * pL + Pm * pR - 0.75 * Pp * Pm * (rL + rR) * (fa * af) * (unR - unL)
    if UPW_SMOOTH[] > 0
        dband = UPW_SMOOTH[] * P.U / af; wl = upw_weight(Mh, dband); rfa = wl * rL + (1 - wl) * rR
        if UPW_HARM[] > 0                                          # the monotone blend (see UPW_HARM)
            rh = 2 * rL * rR / (rL + rR); xb = Mh / dband
            sb = abs(xb) >= 1 ? one(xb) : (xb >= 0 ? xb * xb * (3 - 2 * xb) : xb * xb * (3 + 2 * xb))
            rfa = (1 - UPW_HARM[]) * rfa + UPW_HARM[] * (rh + ((xb >= 0 ? rL : rR) - rh) * sb)
        end
        mdot = af * Mh * rfa
        fn = mdot * (wl * unL + (1 - wl) * unR) + pf; ft = mdot * (wl * utL + (1 - wl) * utR)
        if SHEAR_FLOOR[] > 0                                      # (see SHEAR_FLOOR)
            sfs = SHEAR_FLOOR[] * (5 / 18) * sqrt(6 / 1.4) * min(af, sqrt(max(unL * unL + utL * utL, unR * unR + utR * utR))); rms = 0.5 * (rL + rR)
            ft -= 0.5 * (sqrt(mdot * mdot + (rms * sfs) * (rms * sfs)) - abs(mdot)) * (utR - utL)
        end
        return mdot, nx * fn - ny * ft, ny * fn + nx * ft, wl
    end
    mdot = af * Mh * (Mh > 0 ? rL : rR)
    unU, utU = mdot > 0 ? (unL, utL) : (unR, utR)
    fn = mdot * unU + pf; ft = mdot * utU
    if SHEAR_FLOOR[] > 0                                          # (see SHEAR_FLOOR)
        sfs = SHEAR_FLOOR[] * (5 / 18) * sqrt(6 / 1.4) * min(af, sqrt(max(unL * unL + utL * utL, unR * unR + utR * utR))); rms = 0.5 * (rL + rR)
        ft -= 0.5 * (sqrt(mdot * mdot + (rms * sfs) * (rms * sfs)) - abs(mdot)) * (utR - utL)
    end
    mdot, nx * fn - ny * ft, ny * fn + nx * ft, (mdot >= 0 ? one(mdot) : zero(mdot))
end

# ---- geometry ---------------------------------------------------------------------------------------------------------------------
struct Geo
    NI::Int; NJ::Int; NIW::Int; NIF::Int
    X::Matrix{Float64}; Y::Matrix{Float64}
    Six::Matrix{Float64}; Siy::Matrix{Float64}; Sjx::Matrix{Float64}; Sjy::Matrix{Float64}
    vol::Matrix{Float64}; xc::Matrix{Float64}; yc::Matrix{Float64}; wd::Matrix{Float64}
    kind::Vector{UInt8}
    # the C+H topology of a blunt trailing edge (10 Dec 2026, cross-transfer item T6; see ch_topology): NH strip half-rows (0: the
    # one-block C mesh, and then the four fields below are empty and never read); dum the dummy cells; iwall / jwall the i- and j-faces
    # that are walls although both their cells are in the index space (the base, the foil's wall, later baffles); walls the wall faces
    # as (i, j, sx, sy): the cell (i, j) and the face's area vector pointing INTO that cell
    NH::Int; dum::BitMatrix; iwall::BitMatrix; jwall::BitMatrix; walls::Vector{Tuple{Int,Int,Float64,Float64}}
end
"""The C+H topology (opt-in, run_case.jl key topo=ch with mesh=marched; 10 Dec 2026, cross-transfer plan item T6: the transonic solver's C+H
meshes for finite trailing edges; the user's rule: a finite-trailing-edge mesh is C+H, a conforming C block around the foil with straight
legs from the base corners and an H block, the strip, extruded downstream from the straight base, its edge cells at the wall spacing).
The strip is EMBEDDED in the port's one index space (i, j), so that the state stays one array (NQ, NI, NJ) and every tool keeps working:
rows 1..NH of the wake columns are the strip's two halves (row 1 next to the strip's centre line, row NH next to a leg), rows NH+1 and up
are the C block. The strip's centre line is then the wake cut (the same partner rule NI + 1 - i and the same first-order thin-layer face as
the one-block mesh's cut); the strip-to-leg interface is an ordinary interior face (one conservative flux, second-order reconstruction
across it, every coupling within the colouring's radius: the exact Jacobian needs no change); the base is the i-faces NIW + 1 (lower half)
and NIW + NIF + 1 (upper half) of rows 1..NH, flagged as walls; the foil's wall is the j-face NH + 1 of the foil columns, flagged too.
Rows 1..NH of the foil columns are DUMMY cells (no node of the mesh: their nodes sit on the wall node above them): no flux crosses their
faces, their rows are trivial ((q - q_inf) U V = 0, so they stay at the free stream) and nothing reads their state. A wall face is a face
of iwall / jwall: the interior flux is replaced by the wall's (pressure, Stokes traction, k = 0, omega_w), taken from the cell on each side
that is not a dummy (both sides for a baffle: item B5 sets further flags and two entries in `walls`), and the cell's Green-Gauss gradient
and reconstruction stencil see the wall's ghost instead of the neighbour. Saved states carry the topology in their `kind` vector: the NI
outer-face kinds followed by 0x48 ('H') and NH in two bytes (ch_rows); every tool's Geo(S.X, S.Y, S.NIW, S.NIF, S.kind) rebuilds it."""
ch_rows(kind, NI) = (length(kind) == NI + 3 && kind[NI+1] == 0x48) ? 256 * Int(kind[NI+2]) + Int(kind[NI+3]) : 0
ch_kind(kind, NH) = vcat(kind, UInt8[0x48, UInt8(NH ÷ 256), UInt8(NH % 256)])
"The wall row of the foil columns: 1 on the one-block C mesh, NH + 1 on the C+H mesh (see ch_rows)."
wall_row(G) = G.NH + 1
"C+H: the face between cell (i, j) and its neighbour (i + di, j + dj) is a wall face (see ch_rows)."
@inline ch_block(G, i, j, di, dj) = di == 1 ? G.iwall[i+1, j] : di == -1 ? G.iwall[i, j] : dj == 1 ? G.jwall[i, j+1] : G.jwall[i, j]
"""(WALL_P, WALL_V, WALL_T) The side of cell (i, j) on which its wall face of area vector (sx, sy) (pointing into the cell) lies: 1 the
j-face below, 2 the j-face above, 3 the i-face east, 4 the i-face west. The C mesh's foil faces are side 1 of row 1; on the C+H mesh the
foil's faces are side 1, the lower base's side 3, the upper base's side 4 (see geo_ch)."""
function wall_side(G, i, j, sx, sy)
    G.NH == 0 && return 1
    G.jwall[i, j] && sx == G.Sjx[i, j] && sy == G.Sjy[i, j] && return 1
    G.jwall[i, j+1] && sx == -G.Sjx[i, j+1] && sy == -G.Sjy[i, j+1] && return 2
    G.iwall[i+1, j] && sx == -G.Six[i+1, j] && sy == -G.Siy[i+1, j] && return 3
    G.iwall[i, j] && sx == G.Six[i, j] && sy == G.Siy[i, j] && return 4
    error("wall_side: cell ($i, $j) has no wall face of area vector ($sx, $sy)")
end
"(see wall_side) The area vector, pointing into the cell, of the face on side sd of cell (i, j)."
@inline wall_S(G, i, j, sd) = sd == 1 ? (G.Sjx[i, j], G.Sjy[i, j]) : sd == 2 ? (-G.Sjx[i, j+1], -G.Sjy[i, j+1]) : sd == 3 ? (-G.Six[i+1, j], -G.Siy[i+1, j]) : (G.Six[i, j], G.Siy[i, j])
"(see wall_side) The midpoint of the face on side sd of cell (i, j)."
@inline wall_mid(G, i, j, sd) = sd == 1 ? (0.5 * (G.X[i, j] + G.X[i+1, j]), 0.5 * (G.Y[i, j] + G.Y[i+1, j])) :
                                sd == 2 ? (0.5 * (G.X[i, j+1] + G.X[i+1, j+1]), 0.5 * (G.Y[i, j+1] + G.Y[i+1, j+1])) :
                                sd == 3 ? (0.5 * (G.X[i+1, j] + G.X[i+1, j+1]), 0.5 * (G.Y[i+1, j] + G.Y[i+1, j+1])) :
                                          (0.5 * (G.X[i, j] + G.X[i, j+1]), 0.5 * (G.Y[i, j] + G.Y[i, j+1]))
"(see wall_side) The cell next to cell (i, j) along the normal of its wall face on side sd (the second cell of the one-sided difference)."
@inline wall_next(i, j, sd) = sd == 1 ? (i, j + 1) : sd == 2 ? (i, j - 1) : sd == 3 ? (i - 1, j) : (i + 1, j)
"(see wall_side) Cell (i, j) exists, is not a dummy and has a wall face on side sd."
@inline wall_on(G, i, j, sd) = (1 <= i <= G.NI && 1 <= j <= G.NJ) &&
    (G.NH > 0 ? (!G.dum[i, j] && (sd == 1 ? G.jwall[i, j] : sd == 2 ? G.jwall[i, j+1] : sd == 3 ? G.iwall[i+1, j] : G.iwall[i, j])) : (sd == 1 && j == 1 && G.NIW < i <= G.NIW + G.NIF))
"""(WALL_V, WALL_T) The first-order wall gradient (u / d, v / d) of the wall cell (i, j) (its wall face on side sd, d its centre's distance
from that face's line) and the position along the tangent (tx, ty) from (xf, yf) of its foot on that line. u, v: the padded fields."""
@inline function wall_g1(G, u, v, i, j, sd, xf, yf, tx, ty)
    sx, sy = wall_S(G, i, j, sd); sm = hypot(sx, sy); nx = sx / sm; ny = sy / sm
    xm, ym = wall_mid(G, i, j, sd); d = (G.xc[i, j] - xm) * nx + (G.yc[i, j] - ym) * ny
    xo = G.xc[i, j] - d * nx; yo = G.yc[i, j] - d * ny
    u[i+1, j+1] / d, v[i+1, j+1] / d, (xo - xf) * tx + (yo - yf) * ty
end
function Geo(X, Y, NIW, NIF, kind)
    NI = size(X, 1) - 1; NJ = size(X, 2) - 1
    NH = ch_rows(kind, NI); NH > 0 && return geo_ch(X, Y, NIW, NIF, kind, NH)    # (see ch_rows: the C+H topology)
    Six = [Y[i, j+1] - Y[i, j] for i in 1:NI+1, j in 1:NJ]; Siy = [-(X[i, j+1] - X[i, j]) for i in 1:NI+1, j in 1:NJ]
    Sjx = [-(Y[i+1, j] - Y[i, j]) for i in 1:NI, j in 1:NJ+1]; Sjy = [X[i+1, j] - X[i, j] for i in 1:NI, j in 1:NJ+1]
    vol = [0.5 * ((X[i+1, j+1] - X[i, j]) * (Y[i, j+1] - Y[i+1, j]) - (Y[i+1, j+1] - Y[i, j]) * (X[i, j+1] - X[i+1, j])) for i in 1:NI, j in 1:NJ]
    minimum(vol) > 0 || error("non-positive cell volume")
    xc = [0.25 * (X[i, j] + X[i+1, j] + X[i+1, j+1] + X[i, j+1]) for i in 1:NI, j in 1:NJ]
    yc = [0.25 * (Y[i, j] + Y[i+1, j] + Y[i+1, j+1] + Y[i, j+1]) for i in 1:NI, j in 1:NJ]
    wd = zeros(NI, NJ)
    Threads.@threads for j in 1:NJ
        for i in 1:NI
            best = Inf
            for s in NIW+1:NIW+NIF
                ax, ay = X[s, 1], Y[s, 1]; bx, by = X[s+1, 1] - ax, Y[s+1, 1] - ay
                t = clamp(((xc[i, j] - ax) * bx + (yc[i, j] - ay) * by) / (bx * bx + by * by), 0.0, 1.0)
                best = min(best, hypot(xc[i, j] - ax - t * bx, yc[i, j] - ay - t * by))
            end
            wd[i, j] = best
        end
    end
    Geo(NI, NJ, NIW, NIF, X, Y, Six, Siy, Sjx, Sjy, vol, xc, yc, wd, kind, 0, falses(0, 0), falses(0, 0), falses(0, 0), Tuple{Int,Int,Float64,Float64}[])
end
"""The geometry of a C+H mesh in the port's index space (see ch_rows): face vectors and volumes as for the C mesh; the dummy cells take
the volume of the wall cell above them (their rows are trivial, so it only scales them); the wall distance to the foil AND the base; the
wall flags and the list of wall faces (foil faces first, i = NIW+1 .. NIW+NIF in order, then the lower base from the centre line to the
corner, then the upper base from the centre line to the corner)."""
function geo_ch(X, Y, NIW, NIF, kind, NH)
    NI = size(X, 1) - 1; NJ = size(X, 2) - 1; jw = NH + 1
    (1 <= NH < NJ && NI == 2NIW + NIF) || error("C+H geometry: NH $NH, NJ $NJ, NI $NI, NIW $NIW, NIF $NIF do not fit")
    Six = [Y[i, j+1] - Y[i, j] for i in 1:NI+1, j in 1:NJ]; Siy = [-(X[i, j+1] - X[i, j]) for i in 1:NI+1, j in 1:NJ]
    Sjx = [-(Y[i+1, j] - Y[i, j]) for i in 1:NI, j in 1:NJ+1]; Sjy = [X[i+1, j] - X[i, j] for i in 1:NI, j in 1:NJ+1]
    vol = [0.5 * ((X[i+1, j+1] - X[i, j]) * (Y[i, j+1] - Y[i+1, j]) - (Y[i+1, j+1] - Y[i, j]) * (X[i, j+1] - X[i+1, j])) for i in 1:NI, j in 1:NJ]
    dum = falses(NI, NJ); for j in 1:NH, i in NIW+1:NIW+NIF; dum[i, j] = true; vol[i, j] = vol[i, jw]; end
    minimum(vol) > 0 || error("C+H geometry: non-positive cell volume at cell $(Tuple(argmin(vol)))")
    xc = [0.25 * (X[i, j] + X[i+1, j] + X[i+1, j+1] + X[i, j+1]) for i in 1:NI, j in 1:NJ]
    yc = [0.25 * (Y[i, j] + Y[i+1, j] + Y[i+1, j+1] + Y[i, j+1]) for i in 1:NI, j in 1:NJ]
    # wall segments: the foil (row NH + 1) and the two halves of the base (node columns NIW + 1 and NIW + NIF + 1, rows 1 .. NH + 1)
    segs = vcat([(X[s, jw], Y[s, jw], X[s+1, jw], Y[s+1, jw]) for s in NIW+1:NIW+NIF],
                [(X[c, j], Y[c, j], X[c, j+1], Y[c, j+1]) for c in (NIW + 1, NIW + NIF + 1) for j in 1:NH])
    wd = zeros(NI, NJ)
    Threads.@threads for j in 1:NJ
        for i in 1:NI
            best = Inf
            for (ax, ay, ex, ey) in segs
                bx, by = ex - ax, ey - ay
                t = clamp(((xc[i, j] - ax) * bx + (yc[i, j] - ay) * by) / (bx * bx + by * by), 0.0, 1.0)
                best = min(best, hypot(xc[i, j] - ax - t * bx, yc[i, j] - ay - t * by))
            end
            wd[i, j] = best
        end
    end
    iwall = falses(NI + 1, NJ); jwall = falses(NI, NJ + 1); walls = Tuple{Int,Int,Float64,Float64}[]
    for i in NIW+1:NIW+NIF; jwall[i, jw] = true; push!(walls, (i, jw, Sjx[i, jw], Sjy[i, jw])); end            # the foil: S points +j, into the cell
    for j in 1:NH; iwall[NIW+1, j] = true; push!(walls, (NIW, j, -Six[NIW+1, j], -Siy[NIW+1, j])); end          # lower base: the cell is on the -i side
    for j in 1:NH; iwall[NIW+NIF+1, j] = true; push!(walls, (NIW + NIF + 1, j, Six[NIW+NIF+1, j], Siy[NIW+NIF+1, j])); end   # upper base: +i side
    Geo(NI, NJ, NIW, NIF, X, Y, Six, Siy, Sjx, Sjy, vol, xc, yc, wd, kind, NH, dum, iwall, jwall, walls)
end
"The production tunnel mesh (SPEC section 8): a sharp one-block C mesh, the tunnel rotated by the incidence."
function tunnel_mesh(foil; alpha_deg, n_foil=256, n_wake=64, n_normal=96, dn1=1e-4, growth=1.2, smooth=80, height=5.0, xi_in=-1.5, xi_out=6.83, le_ds=0.0, quality=:none,
        upper=0.0, surface=:legacy, cweight=0.25, te_ds=0.0, qrelax=nothing, qwake=nothing, gates=true, wake_aspect=0.0)
    is_definition(foil) && error("mesh=tunnel takes a list of points; a section definition ($foil) is meshed on its exact curve by mesh=marched")
    af = CMeshGen.read_airfoil_dat(foil)
    ch = CMeshGen.ChannelSpec(; height, xi_in, xi_out, xi_ref=0.5, ref=(0.5, 0.0), angle_deg=alpha_deg)
    # quality = :sharp: far-wake cell length capped, wake rows relaxed; qrelax = (start, ar, ratio, tau_hiar, skew) and
    # qwake = (ds_max, far_growth) override the preset's two sub-options, gates = false builds a mesh the gates refuse (a measurement)
    qopt = quality === :none ? (;) : (quality=CMeshGen.mesh_quality_v1(quality; (qrelax === nothing ? (;) : (relax=qrelax,))..., (qwake === nothing ? (;) : (wake=qwake,))..., gates),)
    m = CMeshGen.generate_cmesh(af; n_foil, n_wake, n_normal, dn1, growth_max=growth, R_ff=25.0, L_wake=25.0, smooth_iters=smooth, bl_freeze=6, le_ds, channel=ch, qopt...,
        # the surface options of the generator (24 Nov 2026; all inert at their defaults): the share of the foil cells on the
        # suction side, the curvature-following distribution on the smooth curve (with le_ds: the interval at the nose), the
        # surface interval at the trailing edge
        (upper > 0 ? (surface_upper_fraction=Float64(upper),) : (;))..., (te_ds > 0 ? (te_ds=Float64(te_ds),) : (;))...,
        (surface === :curvature ? (surface_evaluator=:natural_c2, surface_distribution=:curvature, surface_curvature_weight=Float64(cweight)) : (;))...)
    wake_aspect > 0 || return Geo(m.X, m.Y, m.NIW, m.NIF, collect(m.outer_face_kind))
    Xw = copy(m.X); Yw = copy(m.Y); wake_rule!(Xw, Yw, m.NIW, m.NIF, Float64(wake_aspect))   # (see wake_rule!)
    Geo(Xw, Yw, m.NIW, m.NIF, collect(m.outer_face_kind))
end
"""The section file of a `foil` key (27 Nov 2026: the names made honest). `leroux312`, the DEFAULT: the 12 %-thick NACA 66(mod)-312 of Leroux et al.
Every mesh of this folder made before 27 Nov 2026 carries it: until then the default was called "caltech", wrongly, and the comparisons with the
Caltech tunnel made on it are void (ledger, 27 Nov 08:50Z). `caltech`: the 9 %-thick NACA 66 (MOD) of the Caltech HSWT 1139/1142 model, its trailing
edge closed sharply. Anything else: a path to a section file (upper surface from the nose to the trailing edge, then the lower one, chord 1),
or (11 Dec 2026) to a section DEFINITION, *.json (the canonical record) or *.jls, meshed on its exact curve by mesh=marched (see is_definition)."""
foil_path(name; here=CAV_HERE) = name == "leroux312" ? normpath(joinpath(here, "data", "naca66mod312_a08.dat")) :
                                 name == "caltech" ? normpath(joinpath(here, "data", "naca66mod_t09_f020_a08_sharp.dat")) : String(name)
"""True when a foil file is a section DEFINITION (*.jls, the stage-21 two-level definition, or *.json, Airfoil Lab's record): the one
airfoil parametrisation (user, 11 Dec 2026: "Remesh on the pure spline. We need to have exactly the same geometry parameterization in all
the solvers"). The marched meshes (mesh=marched, with or without topo=ch) are then built ON the exact curve
(CMeshGen.marched_airfoil_mesh(::AirfoilBSpline)): every wall node is the curve's point at its station's parameter. A list of points is
meshed as before (byte-identical)."""
is_definition(foil) = (f = lowercase(String(foil)); endswith(f, ".jls") || endswith(f, ".json"))
"The section geometry of a foil file: the exact curve of a definition, or the list of points of any other file."
foil_geometry(foil) = is_definition(foil) ? CMeshGen.read_airfoil_spline(String(foil)) : CMeshGen.read_airfoil_dat(foil)
"""The marched mesh's WAKE RULE (src/cmesh/cmesh_marched.jl, lines 103-135) applied to a channel mesh's wake columns (27 Nov 2026): at wake node i
the first-row height becomes at least ds_i / A (ds_i the wake's streamwise spacing there): each layer height h_j becomes (ex^4 + h_j^4)^(1/4),
ex = max(0, ds_i / A - h_1), a uniform band of cells about ds_i / A high at the cut and the wall's law further out. The channel's wall cannot
move, so the rows beyond the band (h_j > 3 ex) are compressed in proportion to keep each column's length; nodes are placed along the column's
own polyline (its shape unchanged). Reason: the channel generator keeps the wall spacing on the wake columns to the outlet (aspect ratios 300
to 1e5 there), where the published-case battery failed (27 Nov), and its own relaxation (qrelax) raised the largest aspect ratio instead.
Refuses a result with a non-positive cell area."""
function wake_rule!(X, Y, NIW, NIF, A)
    NI = 2NIW + NIF; NJ = size(X, 2) - 1
    cols = vcat(collect(1:NIW), collect(NIW+NIF+2:NI+1))      # the wake's node columns, lower and upper (the trailing-edge node excluded)
    for i in cols
        ia = max(i - 1, 1); ib = min(i + 1, NI + 1)
        dsw = hypot(X[ib, 1] - X[ia, 1], Y[ib, 1] - Y[ia, 1]) / (ib - ia)
        sc = zeros(NJ + 1); for j in 2:NJ+1; sc[j] = sc[j-1] + hypot(X[i, j] - X[i, j-1], Y[i, j] - Y[i, j-1]); end
        h = diff(sc); L = sc[end]; ex = max(0.0, dsw / A - h[1]); ex == 0 && continue
        hn = [(ex^4 + hh^4)^0.25 for hh in h]
        jb = something(findlast(hh -> hh <= 3ex, h), 1)
        inner = sum(hn[1:jb]); outer = sum(hn[jb+1:end]); (jb < NJ && inner < L) || error("wake_rule!: the band fills column $i (ex $ex, length $L)")
        fo = (L - inner) / outer; for j in jb+1:NJ; hn[j] *= fo; end
        sn = vcat(0.0, cumsum(hn)); sn[end] = L
        xo = X[i, :]; yo = Y[i, :]
        for j in 2:NJ
            k = clamp(searchsortedlast(sc, sn[j]), 1, NJ); t = (sn[j] - sc[k]) / (sc[k+1] - sc[k])
            X[i, j] = xo[k] + t * (xo[k+1] - xo[k]); Y[i, j] = yo[k] + t * (yo[k+1] - yo[k])
        end
    end
    for j in 1:NJ, i in 1:NI
        a = 0.5 * ((X[i+1, j+1] - X[i, j]) * (Y[i, j+1] - Y[i+1, j]) - (Y[i+1, j+1] - Y[i, j]) * (X[i, j+1] - X[i+1, j]))
        a > 0 || error("wake_rule!: non-positive cell area at cell ($i, $j)")
    end
    X, Y
end
"""A FREE-AIR mesh from the transonic Newton solver (27 Nov 2026, the user's direction to bring its meshing to the cavitation port):
`CMeshGen.marched_airfoil_mesh` (src/cmesh/cmesh_marched.jl): layers marched from the C-line as offsets, one wall-normal law for every
column, normals smoothed along each layer, the wake leaving the trailing edge along the free stream, the outer boundary the C-line offset
by `far` chords, and the WAKE RULE: the first-row height at wake station k at least spacing_k / A (`wake_aspect`), built as (ex^4 + h^4)^(1/4)
so that far rows shift outwards instead of being re-spaced. Reason (development notes, 20 Nov; STATUS 14 Nov): with the wall spacing kept
to the outlet the far-wake cells reach aspect ratios of 1e5 and carry cell-to-cell entropy and shear modes that AUSM+-up and the pseudo-time
march amplify; A = 200 cut the transonic solver's steps by a third to a half, A = 100 let plain AUSM+-up converge on NACA 0012. Every
outer face is a far field (kind 0x01: the port's impedance condition), the two i-ends are the pressure outlets. A sharp trailing edge only
(a blunt one makes the mesher return a second block, which the port does not have)."""
function marched_mesh(foil; alpha_deg, n_foil=256, n_wake=96, n_normal=128, dn1=2e-6, far=30.0, te_ds=5e-4, wake_aspect=100.0, law::NamedTuple=NamedTuple())
    af = foil_geometry(foil)                                  # a definition: the exact curve (11 Dec 2026); else the points
    # law (11 Dec 2026, opt-in): the mesher's spacing-law keywords le_ds_factor, g1, cap, g3 (see mesh_from_keys), passed only when given
    r = CMeshGen.marched_airfoil_mesh(af; n_foil, n_wake, n_normal, dn1, alpha_deg=Float64(alpha_deg), far, te_ds, wake_aspect=(wake_aspect > 0 ? Float64(wake_aspect) : nothing), law...)
    m = r.mesh
    m.strip === nothing || error("mesh=marched: the section has a blunt trailing edge (the mesher built a second block; topo=ch puts it in the port's index space)")
    Geo(m.X, m.Y, m.NIW, m.NIF, fill(0x01, m.NI))
end
"""The marched C+H mesh of a BLUNT section (opt-in, run_case.jl keys mesh=marched topo=ch [strip_growth=1.2] [strip_cap=0.125]; 10 Dec 2026,
cross-transfer item T6; see ch_rows for the index space): `CMeshGen.marched_airfoil_mesh` builds the C block with its two straight legs
from the base corners and the strip (H block) between them, conforming (the strip's rows 1 and NS + 1 are the legs' own nodes), its edge
cells at the wall spacing dn1 on both legs, growing by strip_growth to at most strip_cap x the base height, and the wake rule on the legs
and across the strip. The surface interval at the corners is at most 1/16 of the base height (the mesher's te_base_fraction). The strip's
NS = 2 NH rows (a multiple of 4) go into rows 1..NH of the wake columns, its centre line becoming the wake cut; rows 1..NH of the foil
columns are dummy cells whose nodes sit on the wall node above. Free air (every outer face kind 0x01), outlets at both i-ends (the
strip's outlet faces included)."""
function ch_marched_mesh(foil; alpha_deg, n_foil=256, n_wake=96, n_normal=128, dn1=2e-6, far=30.0, te_ds=5e-4, wake_aspect=100.0, strip_growth=1.2, strip_cap=0.125,
        law::NamedTuple=NamedTuple())
    af = foil_geometry(foil)                                  # a definition: the exact curve (11 Dec 2026); else the points
    r = CMeshGen.marched_airfoil_mesh(af; n_foil, n_wake, n_normal, dn1, alpha_deg=Float64(alpha_deg), far, te_ds, wake_aspect=(wake_aspect > 0 ? Float64(wake_aspect) : nothing),
        strip_growth=Float64(strip_growth), strip_cap=Float64(strip_cap), law...)
    m = r.mesh; s = m.strip
    s === nothing && error("topo=ch: the section has a sharp trailing edge (no base): use the one-block C mesh (no topo key)")
    NS = s.NJ; iseven(NS) || error("topo=ch: the strip has an odd number of rows ($NS)"); NH = NS ÷ 2
    NI, NJ, NIW, NIF = m.NI, m.NJ, m.NIW, m.NIF; s.NI == NIW || error("topo=ch: the strip has $(s.NI) columns, the wake $NIW")
    X = zeros(NI + 1, NH + NJ + 1); Y = zeros(NI + 1, NH + NJ + 1)
    X[:, NH+1:end] .= m.X; Y[:, NH+1:end] .= m.Y
    for i in 1:NIW+1, J in 1:NH                                   # lower half: strip column NIW + 2 - i (column 1 the base), row NH + 2 - J (row 1 the lower leg)
        X[i, J] = s.X[NIW+2-i, NH+2-J]; Y[i, J] = s.Y[NIW+2-i, NH+2-J]
    end
    for i in NIW+NIF+1:NI+1, J in 1:NH                            # upper half: strip column i - NIW - NIF, row NH + J (row NS + 1 the upper leg)
        X[i, J] = s.X[i-NIW-NIF, NH+J]; Y[i, J] = s.Y[i-NIW-NIF, NH+J]
    end
    for i in NIW+2:NIW+NIF, J in 1:NH; X[i, J] = m.X[i, 1]; Y[i, J] = m.Y[i, 1]; end   # the dummy cells' nodes: on the wall node above
    # the conformity of the strip with the legs (the mesher's promise, checked): its leg rows are the C block's first row
    for i in 1:NIW+1; (s.X[NIW+2-i, 1] == m.X[i, 1] && s.Y[NIW+2-i, 1] == m.Y[i, 1]) || error("topo=ch: the strip's lower leg is not the C block's at node column $i"); end
    for i in NIW+NIF+1:NI+1; (s.X[i-NIW-NIF, NS+1] == m.X[i, 1] && s.Y[i-NIW-NIF, NS+1] == m.Y[i, 1]) || error("topo=ch: the strip's upper leg is not the C block's at node column $i"); end
    Geo(X, Y, NIW, NIF, ch_kind(fill(0x01, NI), NH))
end
"The tunnel mesh from the key => string arguments of run_case.jl (its mesh keys; the section of `foil_path`: by default the 12 % one, see there)."
function mesh_from_keys(kv; here=CAV_HERE)
    num(k, d) = parse(Float64, get(kv, k, string(d))); tup(k) = haskey(kv, k) ? Tuple(parse.(Float64, split(kv[k], ','))) : nothing
    foil = foil_path(get(kv, "foil", "leroux312"); here)
    # the marched mesher's spacing law (11 Dec 2026, opt-in; for systematic mesh families): le_ds_factor (leading-edge spacing = factor /
    # largest curvature there, default 0.06), g1 (wall-normal growth from dn1, 1.14), cap (the spacing where g1 stops, 0.004), g3 (growth
    # beyond the middle, 1.18). Only the keys given are passed; none given = the mesher's own defaults, the call unchanged.
    law = (; (Symbol(k) => num(k, 0.0) for k in ("le_ds_factor", "g1", "cap", "g3") if haskey(kv, k))...)
    isempty(law) || get(kv, "mesh", "tunnel") == "marched" || error("le_ds_factor, g1, cap and g3 are keys of mesh=marched only")
    if haskey(kv, "topo")                                         # (see ch_marched_mesh: topo=ch, the C+H mesh of a blunt section; 10 Dec 2026)
        kv["topo"] in ("c", "ch") || error("topo must be c or ch; got $(kv["topo"])")
        if kv["topo"] == "ch"
            get(kv, "mesh", "tunnel") == "marched" || error("topo=ch: the C+H mesh is the free-air marched mesh's (mesh=marched)")
            return ch_marched_mesh(foil; alpha_deg=num("alpha", 4.0), n_foil=Int(num("nfoil", 256)), n_wake=Int(num("nwake", 96)), n_normal=Int(num("nnormal", 128)),
                dn1=num("dn1", 2e-6), far=num("far", 30.0), te_ds=num("te_ds", 5e-4), wake_aspect=num("wake_aspect", 100.0), strip_growth=num("strip_growth", 1.2), strip_cap=num("strip_cap", 0.125), law)
        end
    end
    if get(kv, "mesh", "tunnel") == "marched"                    # (see marched_mesh: the transonic solver's free-air mesh with its wake rule)
        return marched_mesh(foil; alpha_deg=num("alpha", 4.0), n_foil=Int(num("nfoil", 256)), n_wake=Int(num("nwake", 96)), n_normal=Int(num("nnormal", 128)),
            dn1=num("dn1", 2e-6), far=num("far", 30.0), te_ds=num("te_ds", 5e-4), wake_aspect=num("wake_aspect", 100.0), law)
    end
    tunnel_mesh(foil; alpha_deg=num("alpha", 4.0), n_foil=Int(num("nfoil", 256)), n_wake=Int(num("nwake", 64)), n_normal=Int(num("nnormal", 96)), dn1=num("dn1", 1e-4),
        height=num("height", 5.0), xi_in=num("xin", -1.5), xi_out=num("xout", 6.83), quality=Symbol(get(kv, "quality", "none")),
        le_ds=num("le_ds", 0.0), upper=num("upper", 0.0), surface=Symbol(get(kv, "surface", "legacy")), cweight=num("cweight", 0.25), growth=num("ngrowth", 1.2), smooth=Int(num("smooth", 80)),
        te_ds=num("te_ds", 0.0), qrelax=tup("qrelax"), qwake=tup("qwake"), gates=num("gates", 1) > 0, wake_aspect=num("wake_aspect", 0.0))
end

# ---- workspace --------------------------------------------------------------------------------------------------------------------
struct Work{T}
    r::Matrix{T}; u::Matrix{T}; v::Matrix{T}; a::Matrix{T}; k::Matrix{T}; w::Matrix{T}       # padded by one ghost layer: index (i+1, j+1)
    p::Matrix{T}; c2::Matrix{T}; y::Matrix{T}; nut::Matrix{T}; dk::Matrix{T}; dw::Matrix{T}
    ux::Matrix{T}; uy::Matrix{T}; vx::Matrix{T}; vy::Matrix{T}                               # Green-Gauss gradients (cells)
    lr::Array{T,3}; la::Array{T,3}; lu::Array{T,3}; lv::Array{T,3}                           # limited reconstruction gradients (2, NI, NJ)
    sk::Matrix{T}; sw::Matrix{T}; sq::Matrix{T}                                              # sources per unit volume
    Fi::Array{T,3}; Fj::Array{T,3}
    lk::Array{T,3}; lw::Array{T,3}; gk::Array{T,3}; gw::Array{T,3}                           # (T_CONV) reconstruction and (T_DIFF) Green-Gauss gradients of k and omega
    fw::Matrix{T}                                                                            # (WALL_P, WALL_V, WALL_T) per wall face: the momentum flux (rows 1, 2) and the pressure (row 3) the residual uses (see wall_fluxes)
end
function Work{T}(G::Geo) where {T}
    NI, NJ = G.NI, G.NJ; pad() = zeros(T, NI + 2, NJ + 2); cel() = zeros(T, NI, NJ); g2() = zeros(T, 2, NI, NJ)
    Work{T}(pad(), pad(), pad(), pad(), pad(), pad(), pad(), pad(), pad(), pad(), pad(), pad(), cel(), cel(), cel(), cel(), g2(), g2(), g2(), g2(),
        cel(), cel(), cel(), zeros(T, NQ, NI + 1, NJ), zeros(T, NQ, NI, NJ + 1), g2(), g2(), g2(), g2(), zeros(T, 3, max(length(G.walls), G.NIF)))
end
struct Cav
    G::Geo
    P::Par
    wf::Work{Float64}
    wd::Vector{Work{Dn}}
    plan::Base.RefValue{Any}
end
Cav(G::Geo, P::Par) = Cav(G, P, Work{Float64}(G), [Work{Dn}(G) for _ in 1:Threads.nthreads()], Ref{Any}(nothing))
ncell(C::Cav) = C.G.NI * C.G.NJ

"Boundary state on a pressure outlet for the cell state (outward unit normal n): SPEC section 6."
@inline function outlet_state(P::Par, r, u, v, a, p, c2, nx, ny)
    un = u * nx + v * ny; ub = un + (p - P.pref) / (r * sqrt(c2))
    if ub >= 0
        ut = -u * ny + v * nx; ab = a
    else
        ut = oftype(un, -P.uinf * ny + P.vinf * nx); ab = NUCLEI[] > 0 ? oftype(a, NUCLEI[]) : zero(a)
    end
    rb = rho_of(P, oftype(p, P.pref), ab)
    rb, ub * nx - ut * ny, ub * ny + ut * nx, ab, oftype(p, P.pref), ub
end
"""Opt-in (run_case.jl key vortex=<relaxation>; 27 Nov 2026, from the transonic solver: src/compressible/cmesh_solver_ka.jl lines 632-709 and
cmesh_steady_newton_ka.jl 131-133): the far field (the impedance condition on outer faces of kind 0x01) carries a point vortex at the quarter
chord with the Prandtl-Glauert correction (Thomas and Salas): u = U cos a + G b sin t / (2 pi r (1 - M^2 sin^2(t - a))), v = U sin a - G b cos t / (...),
b = sqrt(1 - M^2), and the far-field pressure by Bernoulli; the strength G is relaxed toward U c C_L / 2 by this fraction after every accepted step
(0.3 in the transonic solver). Reason: on the free-air marched mesh (far field 30 c) the uniform far field loses lift (0.6 % at M 0.76 in the
transonic record). Default 0: the uniform far field."""
const VORTEX = Ref(0.0)
const VORTEX_OWN = Base.ScopedValues.ScopedValue(Ref(0.0))
struct VortexStrength end; Base.getindex(::VortexStrength) = VORTEX_OWN[][]; Base.setindex!(::VortexStrength, g) = (VORTEX_OWN[][] = g)
const VORTEX_G = VortexStrength()                              # the strength of the flow at work
"Runs f with a vortex strength of its own: flows that settle side by side (design.jl) each follow their own lift."
own_vortex(f) = Base.ScopedValues.with(f, VORTEX_OWN => Ref(VORTEX_G[]))
"The far field's velocity and pressure at (x, y) with the point vortex of strength VORTEX_G[] (see VORTEX); the free stream's without it."
@inline function far_state(P::Par, x, y)
    VORTEX[] > 0 || return (P.uinf, P.vinf, P.pref)
    al = deg2rad(P.alpha_deg); dx = x - 0.25; dy = y; r = sqrt(dx * dx + dy * dy) + 1e-12; th = atan(dy, dx)
    M2 = P.mach * P.mach; b = sqrt(1 - M2); fac = VORTEX_G[] * b / (2pi * r * (1 - M2 * sin(th - al)^2))
    uf = P.uinf + fac * sin(th); vf = P.vinf - fac * cos(th)
    (uf, vf, P.pref + 0.5 * (P.U * P.U - uf * uf - vf * vf))
end
"Boundary state on the inlet (impedance form)."
@inline function inlet_state(P::Par, r, u, v, a, p, nx, ny, ufar=P.uinf, vfar=P.vinf, pfar=P.pref)
    Z = sqrt(P.a2m); un = u * nx + v * ny; uni = ufar * nx + vfar * ny
    ub = 0.5 * (un + uni + (p - pfar) / Z); pb = pfar + 0.5 * ((p - pfar) + Z * (un - uni))
    if ub < 0
        ut = oftype(un, -ufar * ny + vfar * nx); ab = NUCLEI[] > 0 ? oftype(a, NUCLEI[]) : zero(a)
    else
        ut = -u * ny + v * nx; ab = a
    end
    rb = rho_of(P, pb, ab)
    rb, ub * nx - ut * ny, ub * ny + ut * nx, ab, pb, ub
end
@inline lsq_solve(a11, a12, a22, det, b) = ((a22 * b[1] - a12 * b[2]) / det, (a11 * b[2] - a12 * b[1]) / det)
@inline function venkat(dp, dm, e2)
    abs(dm) < 1e-300 && return one(dp)
    (dp * dp + e2 + 2 * dm * dp) / (dp * dp + 2 * dm * dm + dp * dm + e2)
end

"The production form of k and omega (the production code's TOPO_SPECIES_SST_PRODUCTION): 0 strain squared (default), 2 strain times vorticity (Kato and Launder). Opt-in, run_case.jl key production=kato."
const SST_PRODUCTION = Ref(0)
"Diagnostic, opt-in (run_case.jl key laminar_x): the production of k is switched off in cells whose centre has x below this value (a laminar nose). Default: off."
const SST_LAMINAR_X = Ref(-Inf)
"""Opt-in (run_case.jl keys trip_upper=<x/c> trip_lower=<x/c> [trip_ramp=<width, 0.02>]; 6 Dec 2026, cross-transfer plan item L1): the
transonic solver's laminar zone and smooth trip (public src/cmesh/cmesh_metrics.jl, build_metrics with trip_side = :wall_order; the
march's SA and SST kernels multiply their production by that field). The production of nt (Spalart-Allmaras) or of k (SST) is
multiplied by a factor that is 0 ahead of the surface's trip station, rises linearly to 1 over trip_ramp chords behind it and is 1
elsewhere (the wake's columns included); every cell of a column takes its wall face's value. The station is the wall face's
projection on the chord line (nose = the wall node farthest from the trailing edge's midpoint, so rotated and cambered sections keep
their surfaces apart), the surfaces divided at the nose node; which side of the wall order is the upper one is read from the mesh
(the side to the left of the nose-to-trailing-edge direction). Use with turb=sa and the free stream's sa_ntinf 3 (the transonic's
lesson of 4 Dec: at a free-stream ratio of 0.1 the ft2 term keeps a tripped layer laminar for ever). The field is built on first use
for each mesh and trip setting (trip_field). Default off: fully turbulent, bitwise as before (the factor is not applied at all)."""
const TRIP_ON = Ref(false); const TRIP_UPPER = Ref(0.0); const TRIP_LOWER = Ref(0.0); const TRIP_RAMP = Ref(0.02)
const TRIP_CACHE = IdDict{Any,Any}(); const TRIP_LOCK = ReentrantLock()
"The trip factor of each column i (1:NI) of a mesh (see TRIP_ON): (factors, nose node, true where the wall order runs lower surface first)."
function trip_build(X, Y, NIW, NIF, tu, tl, ramp)
    NI = size(X, 1) - 1; fw = NIW + 1; lw = NIW + NIF + 1
    tex = 0.5 * (X[fw, 1] + X[lw, 1]); tey = 0.5 * (Y[fw, 1] + Y[lw, 1])
    le = argmax(i -> (X[i, 1] - tex)^2 + (Y[i, 1] - tey)^2, fw:lw)
    fw < le < lw || error("trips: no nose node inside the foil's range")
    lex, ley = X[le, 1], Y[le, 1]; cx, cy = tex - lex, tey - ley; c2 = cx * cx + cy * cy
    side(r) = sum(cx * (Y[i, 1] - ley) - cy * (X[i, 1] - lex) for i in r) / length(r)   # positive: to the left of the chord line, the upper surface
    s1, s2 = side(fw:le-1), side(le+1:lw)
    s1 * s2 < 0 || error("trips: the two sides of the nose node are not on opposite sides of the chord line")
    lowerfirst = s1 < 0
    g = ones(NI)
    for i in fw:lw-1
        xw = 0.5 * (X[i, 1] + X[i+1, 1]); yw = 0.5 * (Y[i, 1] + Y[i+1, 1])
        xt = ((i < le) == lowerfirst) ? tl : tu
        g[i] = clamp((((xw - lex) * cx + (yw - ley) * cy) / c2 - xt) / ramp, 0.0, 1.0)
    end
    g, le, lowerfirst
end
"The trip factors of the mesh G under the present trip setting, built once for each (see TRIP_ON)."
function trip_field(G)
    key = (TRIP_UPPER[], TRIP_LOWER[], TRIP_RAMP[])
    lock(TRIP_LOCK) do
        c = get(TRIP_CACHE, G.X, nothing)
        (c !== nothing && c[1] == key) && return c[2]::Vector{Float64}
        length(TRIP_CACHE) > 64 && empty!(TRIP_CACHE)
        g = (G.NH > 0 ? trip_build(G.X[:, wall_row(G):end], G.Y[:, wall_row(G):end], G.NIW, G.NIF, key...) : trip_build(G.X, G.Y, G.NIW, G.NIF, key...))[1]   # (C+H: the wall row, see ch_rows)
        TRIP_CACHE[G.X] = (key, g); g
    end
end
"""Opt-in (run_case.jl key sst_guard=1, 24 Nov 2026): a guard against the low-omega branch of the model. The cross-diffusion
source of the omega equation is 2 (1 - F1) sigma_w2 grad k . grad omega / omega: where the two gradients oppose it is a sink that
GROWS as omega falls, so a cell whose omega has been driven low by an iterate (the update may cut omega by three a step) is
pulled lower and stays: omega 8e-4 against a free stream of 5.9 in the outlet's wake cells (m3a1_wet), 7.7e-8 U-units inside
the pressure side's boundary layer at a Reynolds number of 1e7 (w1b4_wet, cell (265, 25)), each with a residual that will not
fall. With the guard (i) the free stream's k and omega are sustained by the sources beta* k_inf omega_inf and beta omega_inf^2
(Spalart and Rumsey's ambient terms: the free stream does not decay, and omega below omega_inf is pushed back), and (ii) the
cross-diffusion's 1 / omega becomes 1 / sqrt(omega^2 + omega_inf^2), which is the same to (omega_inf / omega)^2 / 2 where
omega is above the free stream's (a boundary layer: 1e-4 or less) and bounded where it is not. Default: off."""
const SST_GUARD = Ref(0.0)
"""Opt-in (run_case.jl key sst_band=<delta>, 0 < delta < 1; 8 Dec 2026; cross-transfer plan item T5, the transonic solver's
`LUDWIG_SST_LIMITER_BAND`, cmesh_flux_core.jl `_sst_limiter_max`): the max of SST's eddy-viscosity limiter, nu_t = a1 k / max(a1 omega, S F2),
with a continuous first derivative. With a = a1 omega, b = S F2 and r = b / a, inside the band |r - 1| < delta the max is
a (1 + (r - 1 + delta)^2 / (4 delta)), which meets both branches in value and slope; outside the band it is max(a, b) exactly. It is
at most a delta / 4 above the max (at r = 1): the eddy viscosity is lowered by at most delta / 4 of itself, inside the band only.
Reason (ledger, 8 Dec 2026, the refused steps after the 12-degree collapse): in the near wake of a separated flow a region of cells sits
within a few per cent of the switch (S F2 against a1 omega: 2.69 against 2.69 to 2.79 in cells (63, 4) to (63, 6) of ta12h's last
state); across it the slope of k's production with the strain doubles (a1 k S / F2 on the strain side, k S^2 / omega on the other), so
a time step's Newton correction that carries cells across leaves the step's residual above its start (diag/sst_switch.jl). The same max
enters omega's production limit. Gate (ledger, 8 Dec 2026): Clark-Y wetted at 12 deg from the converged cyL12_2 with band 0.01 and the
EXACT matrix (wdiag=1): 12 steps to 5.6e-10, C_L -0.003 %, C_D +0.003 %. Restarted with the LAGGED matrix uncapped above its hand-over level
(kwlag=2 kwexact=1e-6 from a residual of 2.8e-4) the same case does not converge: restart a converged state with the exact matrix when the
band is switched on. Time-accurate march after a cavity collapse (ta12m, ta12n): band 0.01 gains 1.3 times, 0.05 gains 2.9 times; tdamp=3
with the sharp max gains 4.4 times and is the remedy there. Default 0: max(a, b), bit for bit as before."""
const SST_BAND = Ref(0.0)
@inline function sst_lmax(a, b)
    SST_BAND[] == 0 && return max(a, b)
    a, b = promote(a, b)
    val(a) > 0 || return max(a, b)
    dl = SST_BAND[]; r = b / a
    val(r) <= 1 - dl ? a : val(r) >= 1 + dl ? b : a * (1 + (r - 1 + dl)^2 / (4 * dl))
end
"""Opt-in (run_case.jl key kwlag=<level>, with kwexact; newton!'s kwlag and kwexact; 28 Nov 2026): the turbulence rows of the MARCH's
matrix in the form of the transonic Newton solver's and the pressure-based solver's k-omega steps (public
src/compressible/cmesh_steady_newton_sst_ka.jl and solvers/pbcav_s1030/src/pbcav/assemble_komega.jl): production lagged,
destruction implicit, the cross-diffusion implicit where it is a sink, so that a cell's k and omega equations keep a positive own
coefficient whatever the state. Level 1: of the k and omega sources only the destructions' own derivatives are kept (rho beta*
omega V on k, 2 rho beta omega V on omega, rho |CD| / omega V where the cross-diffusion is a sink); the production, the blending
functions and the density are held at the iterate's values. Level 2: the eddy viscosity and the turbulent diffusivities are held
too (the flow and the turbulence then meet in the matrix only through the mass flux and the time term: the segregated solvers'
coupling). Level 3 (28 Nov, after levels 1 and 2 stagnated at 2.2e-4 on the NACA): level 2, but a cell's k or omega row keeps its
exact source wherever the production's own derivative cannot outgrow the destruction's (see sst_cell); lagged only where it can.
Level 4 (28 Nov): level 2's turbulence rows (sources lagged as in level 2, the turbulent diffusivities held) with the eddy viscosity of
the momentum equations exact (level 2 drifted on a cavitating step whose exact march converges; see sst_cell). Level 5 (28 Nov):
the exact Jacobian everywhere except the k and omega rows of a cell whose omega has COLLAPSED (below a tenth of every neighbour's),
which take level 4's rows: the failure seen on the NACA, at 8 and 12 deg, without disturbing marches that have no collapse.
Only the matrix of a march step changes, never the residual: the converged state is the same, and the exact Jacobian
(the adjoint's, the stability analysis', the hash check's, and the march's once its residual is below kwexact) is untouched.
Set only around the march's Jacobian (jacobian(C, q; lag)); 0 everywhere else. Reason (27 Nov 2026): omega collapses cell by cell
behind the NACA 0012's suction peak under the exact Newton step (n12t5c: 1.0e-21 in cell (240, 20)), whose source derivatives
include the production's destabilising one (dP_k / dk = P_k / k); the update limit, the fixed-scale limiter and Kato-Launder's
production did not stop it, and kwdiag (a crude extra diagonal on top of the exact derivatives) slowed the march."""
const KW_LAG = Ref(0)
"""A quantity held at its value in the march's lagged turbulence matrix (KW_LAG above 0); the identity otherwise and for plain numbers.
Its derivative is scaled by 1e-30, not set to zero, so that the matrix keeps the exact Jacobian's sparsity pattern: dropped entries
made the pattern of level 2 unsymmetric enough for UMFPACK's automatic choice to take its unsymmetric strategy (28 Nov 2026: a
NACA step 4 to 5 times slower than level 1's: 120 to 166 s against 30 s)."""
@inline frz(x::Real) = x
@inline frz(x::Dn) = KW_LAG[] > 0 ? Dn(x.v, 1e-30 * x.d) : x
@inline frz(x::Dv) = KW_LAG[] > 0 ? vfirst(vmul(x.x, vall(1e-30)), val(x)) : x
"""Opt-in (run_case.jl key comp_bound=<eps>): the composition's limited slope is multiplied by a(1 - a) / (a(1 - a) + eps), so that
no composition leaves a cell that sits at a bound (pure liquid, pure vapour) through a reconstructed face. Without it the
limiter's smoothing lets a slope through at a local minimum, vapour flows out of an empty cell, and the steady equations
ask for a negative composition there (ledger, B-2a). Production's Barth-Jespersen limiter has the property at an extremum.
Default 0: off."""
const COMP_BOUND = Ref(0.0)
"""Opt-in (run_case.jl key mix_first=<a0>): the reconstruction slopes of density, velocity and composition are multiplied by
1 - s(t), s the smooth step t^2 (3 - 2t), t = (the sum of the composition over the cell and its four neighbours) / a0: second
order where there is no vapour in the cell or beside it (t = 0: wetted flow is untouched), first order where that sum
reaches a0. Reason (ledger, 24 Nov 2026): the cells of a cavity's closure sit between densities 0.04 and 0.17, where the
limiter is always active and its choices (the least factor over the four faces, the neighbours' extremes) change from
iterate to iterate; smoothing the source's and the upwind switches did not converge the closure. Default 0: off."""
const MIX_FIRST = Ref(0.0)
"""Opt-in (run_case.jl key muratio=<m>): the molecular viscosity of the mixture. Default 0: the production rule, one kinematic
viscosity for liquid and vapour (dynamic viscosity = mixture density x nu), which makes the vapour's dynamic viscosity fall with
the density ratio (43,197 times below the liquid's at the real ratio, where water vapour's is about 90 times below). With
m > 0 the dynamic viscosity is nu x (the liquid's mass per volume) + (rho_l nu / m) beta, beta the void fraction: the liquid part as
before, the vapour part with its own viscosity; the kinematic viscosity seen by the wall law and the turbulence model's sublayer
terms is that over the mixture density."""
const MU_RATIO = Ref(0.0)
"""Opt-in (run_case.jl key rfloor=<f>, 25 Nov 2026): the floor of a face's two densities, as a fraction of the saturated vapour's. Default 0.5
(the value so far: a guard for second-order face values). A cell BELOW the floor is a defect of the guard: its fluxes are
built with the floor's density and the floor's pressure (half the vapour pressure for pure vapour) whatever its own density,
so nothing in the fluxes restores it, the Jacobian has a nearly neutral direction there, and Newton's step is useless around
it. Found on the real-water chain (ledger): with the vapour pressure at its real level (eps_pv=0.02) one to three wall cells
of pure vapour at the cavity's head sit at 0.93 to 0.998 of the floor in every leg (rww_1 ... rwm_06; none with eps_pv=0.1),
and the residual of rwm_07 departs from its linearisation by three times the vapour residual at a thousandth of the
Newton step, at one face of such a cell (kink_dir.jl). With a floor far below any density met (0.01) the fluxes see the
cell's own state."""
const RHO_FLOOR = Ref(0.5)
"""Opt-in accuracy keys (11 Dec 2026, item W112; the defects found by the WCV1 manufactured-solution study, validation/mms_port_20261211,
RESULTS.md sections 3-5; implementation and checks: validation/w112_port_20261211). Each is 0 (off) by default, and with all of them off the
residual and the Jacobian are bit for bit those of the port before them (sha256 0ce81d214bec12b8). They change the discretisation, never the
equations: a converged state moves by the size of the defect removed. A saved state's options carry them.
  tconv (run_case.jl key tconv=1|2; T_CONV): k and omega (Spalart-Allmaras: nt) convected with face values reconstructed from least-squares
    gradients (the reconstruction's own stencil and weights, lsq_unit included) instead of the upwind CELL value (a first-order face value:
    the turbulence rows' truncation is of order one). Level 1, for flows: the gradient limited by the port's Venkatakrishnan function against
    the extremes of the cell and its four neighbours, with the smoothing (K h)^3 (q_c^2 + q_inf^2): a RELATIVE scale, because k and omega span
    many orders of magnitude (omega 1e6 times its free-stream value at a wall) and a fixed scale makes the limiter a hard switch wherever they
    exceed it; mix_first's factor multiplies the slope as it does the others. A negative increment d of a positive cell value c gives the
    face value c^2 / (c - d) instead of c + d: positive for any d, C1 at d = 0, a change of d^2 / c (second order), so the face values of
    k, omega and nt stay positive whatever the limiter lets through. Level 2, a DIAGNOSTIC for the manufactured-solution tests only: the
    unlimited linear face value (the study's patch). With bface the outflow faces of the outlets and the far field take the same face value.
  tdiff (key tdiff=1; T_DIFF): the diffusion of k, omega and nt with the full face gradient, the mean of the two cells' Green-Gauss gradients
    plus the compact correction along the line of centres (the momentum equations' form), instead of the two-point form
    (q_R - q_L) (S.d) / |d|^2, which drops the gradient's component across the line of centres: an O(1) error of the flux on non-orthogonal
    faces (inconsistent; on the study's curved box the k, omega and nt errors did not converge).
  cutfix (key cutfix=1; CUT_FIX): the wake cut's faces (the C mesh's cut; the C+H strip's centre line) computed as ordinary interior faces:
    both sides reconstructed, AUSM+-up, the full viscous flux, k and omega as at every interior face (tconv and tdiff apply), instead of
    first-order AUSM of the two cell states with a thin-layer viscous flux (an O(h) face error; the thin layer drops the stress's cross terms,
    an O(1) error where the cut cells are skewed).
  bface (key bface=1; B_FACE): the pressure outlets' and the far field's boundary states built from the boundary cell's state reconstructed at
    the face midpoint (its limited least-squares gradient; the face density floored and the composition clipped as at interior faces)
    instead of from the cell's own state (an O(h) error of the boundary state); outlet_state and inlet_state unchanged, and the k and omega of
    an outflow face from the face state's normal speed (tconv: their face values). The ghosts the Green-Gauss gradients read are unchanged.
  wallp (key wallp=1; WALL_P): the no-slip wall faces (the C mesh's foil, every wall face of the C+H mesh) and the slip outer faces take the
    pressure of the cell's state reconstructed at the face midpoint (as bface) instead of the cell's pressure (an O(h) error of the normal
    momentum flux, by dp/dn d1).
  wallv (key wallv=1; WALL_V): the wall's normal viscous stress (4/3) mu d(u_n)/dn by the second-order one-sided difference of the first two
    cells along the face normal, with the viscosity AT the wall (density and composition reconstructed at the face), instead of
    (4/3) mu u_n(cell 1) / d1 with d1 = V / (2 |S|) and the cell's density (each an O(h) error of the normal momentum flux).
  wallt (key wallt=1; WALL_T): the wall's tangential traction likewise (one-sided second-order difference, viscosity at the wall) instead of
    mu u_t(cell 1) / d1.
    For wallv and wallt the two cell centres are placed by their normal distances d1, d2 and tangential offsets t1, t2 from the face
    midpoint, and the offsets are corrected: u_k - C d_k t_k enters the difference, C the derivative along the wall of the first-order wall
    gradient u / d of this face and its wall neighbours (central; one-sided at a wall's ends). Exact for a quadratic field that vanishes on a
    flat wall; on a curved wall an O(kappa t^2) term remains, nil on orthogonal wall rows. Without the correction the error of the
    difference is (t1 d2 - t2 d1) / (d2 - d1) times the cross derivative: nil where the two centres and the face midpoint are collinear,
    as on the study's curved box near its wall (measured, W112: the wall-face error is the same with and without it), first order where
    the wall-normal grid lines bend. The k and omega wall fluxes are unchanged.
    Under wallp, wallv or wallt every consumer of the wall's force or pressure takes them from the residual's own wall fluxes (step 2,
    11 Dec 2026: wall_keys, wall_fluxes, wall_flux_jacobian): `loads`, cav_adjoint.jl's wall_cp, functionals and functional_gradients
    (the state derivatives over the wall flux's whole stencil), cav_trans.jl's trans_wall, cav_adjoint_en.jl's en_dtdq, the optimisers'
    per-cell pressure rows (cpcell), and the report tools (converted, or refusing the keys).
  vlsq (key vlsq=1; V_LSQ): a DIAGNOSTIC: the viscous face gradient from the reconstruction's (limited) least-squares gradients instead of the
    Green-Gauss ones (the study's addendum E: no order changed, the error moved by a few per cent at most; with order 2 only)."""
const T_CONV = Ref(0); const T_DIFF = Ref(0); const CUT_FIX = Ref(0); const B_FACE = Ref(0)
const WALL_P = Ref(0); const WALL_V = Ref(0); const WALL_T = Ref(0); const V_LSQ = Ref(0)
"The face value of a positive transported scalar (T_CONV level 1) from its cell value c and the reconstructed increment d: c + d, or c^2 / (c - d) when d < 0 < c."
@inline tpos(c, d) = d >= 0 ? c + d : (c > 0 ? c * c / (c - d) : c)
"The settings a march may move in physical time (run_case.jl key ramp=<name>:<target>:<step>; newton!'s pramp)."
const RAMPABLE = Dict("mix_first" => MIX_FIRST, "src_smooth" => SRC_SMOOTH, "upw_smooth" => UPW_SMOOTH, "upw_scalar" => UPW_SCALAR, "cond_cap" => COND_CAP, "comp_bound" => COMP_BOUND, "rfloor" => RHO_FLOOR, "upw_harm" => UPW_HARM, "mo_smooth" => MO_SMOOTH, "upw_sharm" => UPW_SHARM, "lim_smooth" => LIM_SMOOTH, "nuclei" => NUCLEI, "shear_floor" => SHEAR_FLOOR, "venkat_chord" => VENKAT_CHORD)   # (VORTEX is not rampable: it is a relaxation)
"Kinematic molecular viscosity of the mixture at a state (nu itself under the production rule)."
@inline molnu(P::Par, r, a, p) = MU_RATIO[] > 0 ? P.nu * ((1 - massfrac(P, a)) + (P.rl / r) * void(P, p, a) / MU_RATIO[]) : oftype(r, P.nu)
"SST-2003 at a cell (SPEC section 5): eddy viscosity, sigma_k nu_t, sigma_omega nu_t, sources of k and omega per unit mass."
@inline function sst_cell(P::Par, rho, k, w, ux, uy, vx, vy, kx, ky, wx, wy, d, fr, lam::Bool=false, nuloc=P.nu, lagc::Bool=true, gp::Float64=1.0)   # (lagc: see KW_LAG's level 5; gp: the trip factor on k's production, see TRIP_ON)
    kk = max(k, oftype(k, 1e-14)); nu = nuloc
    S2 = 2 * (ux * ux + vy * vy) + (uy + vx) * (uy + vx); S = sqrt(S2 + 1e-30)
    gkw = kx * wx + ky * wy; CD = max(2 * 0.856 / w * gkw, 1e-10 / rho)
    sk = sqrt(kk); t1 = max(sk / (0.09 * w * d), 500 * nu / (d * d * w))
    arg1 = min(min(t1, 4 * 0.856 * kk / (CD * d * d)), oftype(t1, 4.0)); F1 = tanh(arg1^4)
    arg2 = min(max(2 * sk / (0.09 * w * d), 500 * nu / (d * d * w)), oftype(t1, 4.0)); F2 = tanh(arg2 * arg2)
    nut0 = 0.31 * kk / sst_lmax(0.31 * w, S * F2); nut = nut0 * fr
    sigk = F1 * 0.85 + (1 - F1) * 1.0; sigw = F1 * 0.5 + (1 - F1) * 0.856; beta = F1 * 0.075 + (1 - F1) * 0.0828; gam = F1 * (5 / 9) + (1 - F1) * 0.44
    Sp2 = SST_PRODUCTION[] == 2 ? S * sqrt((uy - vx) * (uy - vx) + 1e-30) : S2
    Pk = lam ? zero(kk) : min(nut0 * Sp2, 10 * 0.09 * kk * w)
    gp == 1.0 || (Pk = gp * Pk)
    Pw = gam * min(Sp2, (10 * 0.09 / 0.31) * w * sst_lmax(0.31 * w, S * F2))
    if k isa Dual && KW_LAG[] > 0 && lagc
        # the march's lagged turbulence matrix (see KW_LAG): the same values as below, other derivatives
        gd = SST_GUARD[] > 0
        cd = gd ? 2 * (1 - F1) * 0.856 / sqrt(w * w + P.winf * P.winf) * (SST_GUARD[] >= 2 ? 0.5 * (gkw + sqrt(gkw * gkw + 1e-20)) : gkw) : 2 * (1 - F1) * 0.856 / w * gkw
        cdl = val(cd) >= 0 ? frz(cd) : frz(cd / w) * w                  # a source held; a sink implicit in omega
        skl = frz(Pk) - 0.09 * frz(w) * k + (gd ? 0.09 * P.kinf * P.winf : 0.0)
        swl = frz(Pw) - frz(beta) * w * w + (gd ? frz(beta) * P.winf * P.winf : zero(w)) + cdl
        # level 4 (28 Nov 2026): level 2's turbulence rows (production lagged, destruction implicit, the turbulent diffusivities of k and
        # omega held: an M-matrix turbulence block) with the eddy viscosity of the MOMENTUM equations exact. Reason: on a cavitating step
        # with no collapse (10 deg, sigma 2.22 -> 2.20) level 2 drifted to an almost cavity-free iterate (cyf10_2200a: vapour 4.9e-5,
        # C_L 0.99 after 181 steps) while the exact Jacobian converged smoothly (cye10_2200a); the closure is a shear layer where SST's
        # limiter makes the eddy viscosity a function of the velocity gradients, whose derivatives level 2 drops.
        (KW_LAG[] == 4 || KW_LAG[] == 5) && return nut, frz(sigk * nut), frz(sigw * nut), skl, swl   # (level 5: level 4's rows, in a collapsed cell only)
        if KW_LAG[] == 3
            # level 3, cell by cell: a row keeps its EXACT source where the production's own derivative cannot outgrow the destruction's,
            # and is lagged only where it can. k: P_k / k <= beta* omega (dP_k / dk = P_k / k on the unlimited branch; the limited branch
            # 10 beta* k omega fails the test); omega: P_omega on its unlimited branch gamma S^2, which does not grow with omega (the
            # limited branch grows with omega). Reason (28 Nov 2026): levels 1 and 2 stagnate at 2.2e-4 on the NACA (n12L5_1_a,
            # n12L5_2_a): in an equilibrium boundary layer P_k / k = beta* omega, so a matrix without the production's derivative is
            # stiffer than the equations by the destruction itself and a step removes only a sliver of that error.
            val(Pk) <= 0.09 * val(w) * val(k) && (skl = Pk - 0.09 * w * k + (gd ? 0.09 * P.kinf * P.winf : 0.0))
            val(Sp2) <= ((10 * 0.09 / 0.31) * val(w) * sst_lmax(0.31 * val(w), val(S) * val(F2))) && (swl = Pw - beta * w * w + (gd ? beta * P.winf * P.winf : zero(w)) + cd)
        end
        KW_LAG[] >= 2 && return frz(nut), frz(sigk * nut), frz(sigw * nut), skl, swl
        return nut, sigk * nut, sigw * nut, skl, swl
    end
    if SST_GUARD[] > 0
        # the guard against the low-omega branch: the free stream's k and omega are sustained (sources beta* k_inf omega_inf and
        # beta omega_inf^2: a uniform free stream no longer decays), and the cross-diffusion's 1 / omega is 1 / sqrt(omega^2 + omega_inf^2)
        wq = sqrt(w * w + P.winf * P.winf)
        # level 2 (sst_guard=2): only the positive part of grad k . grad omega is kept (rounded at zero), as in Wilcox's 2006 model and
        # Kok's: level 1 bounds the sink's 1 / omega, but across a collapsed cell grad omega itself is huge and the bounded sink
        # still holds the cell down (w1d1_wet: omega 5e-3 of the free stream's in cells (245 ... 250, 32) with the guard at level 1)
        gq = SST_GUARD[] >= 2 ? 0.5 * (gkw + sqrt(gkw * gkw + 1e-20)) : gkw
        return nut, sigk * nut, sigw * nut, Pk - 0.09 * w * k + 0.09 * P.kinf * P.winf, Pw - beta * w * w + beta * P.winf * P.winf + 2 * (1 - F1) * 0.856 / wq * gq
    end
    nut, sigk * nut, sigw * nut, Pk - 0.09 * w * k, Pw - beta * w * w + 2 * (1 - F1) * 0.856 / w * gkw
end

"""The Spalart-Allmaras terms of a cell (see SA_ON), in sst_cell's return form: the momentum equations' eddy viscosity nt fv1 fr, nt's
diffusivity in the residual's form (the face coefficient is rho (nu + d), so d = (nu + nt)/sigma - nu), omega's (zero: its row is
trivial), nt's source per unit density and omega's (zero). kx, ky: the gradient of nt."""
@inline function sa_cell(P::Par, rho, nt, ux, uy, vx, vy, kx, ky, d, fr, lam::Bool=false, nuloc=P.nu, gp::Float64=1.0)   # (gp: the trip factor on the production, see TRIP_ON)
    nu = nuloc; n0 = max(nt, zero(nt)); kd2 = SA_KAPPA * SA_KAPPA * d * d
    Om = abs(uy - vx)
    chi = n0 / nu; c3 = chi * chi * chi; fv1 = c3 / (c3 + SA_CV1^3); fv2 = 1 - chi / (1 + chi * fv1); ft2 = SA_CT3 * exp(-SA_CT4 * chi * chi)
    Sb = n0 * fv2 / kd2
    St = Sb >= -SA_CV2 * Om ? Om + Sb : Om + Om * (SA_CV2 * SA_CV2 * Om + SA_CV3 * Sb) / ((SA_CV3 - 2 * SA_CV2) * Om - Sb)
    r = St > 0 ? min(n0 / (St * kd2), oftype(St, 10.0)) : oftype(St, 10.0)
    g = r + SA_CW2 * (r^6 - r); fw = g * ((1 + SA_CW3^6) / (g^6 + SA_CW3^6))^(1 / 6)
    Pn = lam ? zero(n0) : SA_CB1 * (1 - ft2) * St * n0
    gp == 1.0 || (Pn = gp * Pn)
    Dn_ = (SA_CW1 * fw - SA_CB1 / (SA_KAPPA * SA_KAPPA) * ft2) * n0 * n0 / (d * d)
    n0 * fv1 * fr, (nu + n0) / SA_SIGMA - nu, zero(n0), Pn - Dn_ + SA_CB2 / SA_SIGMA * (kx * kx + ky * ky), zero(n0)
end

"The residual R (NQ, NI, NJ) of the unknowns q (NQ, NI, NJ)."
function residual!(R::AbstractArray{T,3}, q::AbstractArray{T,3}, W::Work{T}, G::Geo, P::Par) where {T}
    NI, NJ, NIW, NIF = G.NI, G.NJ, G.NIW, G.NIF; nu = P.nu
    chm = G.NH > 0                                                 # the C+H topology (see ch_rows): dummy cells, wall faces inside the index space
    r, u, v, a, k, w, p, c2, y, nut, dk, dw = W.r, W.u, W.v, W.a, W.k, W.w, W.p, W.c2, W.y, W.nut, W.dk, W.dw
    @inbounds for j in 1:NJ, i in 1:NI
        r[i+1, j+1] = q[1, i, j]; u[i+1, j+1] = q[2, i, j]; v[i+1, j+1] = q[3, i, j]; a[i+1, j+1] = q[4, i, j]; k[i+1, j+1] = q[5, i, j]; w[i+1, j+1] = q[6, i, j]
        p[i+1, j+1], c2[i+1, j+1] = eos(P, q[1, i, j], q[4, i, j]); y[i+1, j+1] = massfrac(P, q[4, i, j])
    end
    foil(i) = NIW < i <= NIW + NIF
    # ---- ghost states -----------------------------------------------------------------------------------------------------------
    @inbounds for i in 1:NI
        I = i + 1
        if foil(i) && chm                                              # C+H: below a dummy cell (no face of the mesh); a copy, never read
            r[I, 1] = r[I, 2]; u[I, 1] = u[I, 2]; v[I, 1] = v[I, 2]; a[I, 1] = a[I, 2]; k[I, 1] = k[I, 2]; w[I, 1] = w[I, 2]
        elseif foil(i)
            d1 = 0.5 * G.vol[i, 1] / hypot(G.Sjx[i, 1], G.Sjy[i, 1]); ww = MU_RATIO[] > 0 ? 60 * molnu(P, r[I, 2], a[I, 2], p[I, 2]) / (0.075 * d1 * d1) : 60 * nu / (0.075 * d1 * d1)
            r[I, 1] = r[I, 2]; u[I, 1] = -u[I, 2]; v[I, 1] = -v[I, 2]; a[I, 1] = a[I, 2]; k[I, 1] = -k[I, 2]; w[I, 1] = 2 * ww - w[I, 2]
        else
            ip = NI + 2 - i                                            # padded index of the partner across the cut
            r[I, 1] = r[ip, 2]; u[I, 1] = u[ip, 2]; v[I, 1] = v[ip, 2]; a[I, 1] = a[ip, 2]; k[I, 1] = k[ip, 2]; w[I, 1] = w[ip, 2]
        end
        p[I, 1], c2[I, 1] = eos(P, r[I, 1], a[I, 1]); y[I, 1] = massfrac(P, a[I, 1])
        sx, sy = G.Sjx[i, NJ+1], G.Sjy[i, NJ+1]; sm = hypot(sx, sy); nx, ny = sx / sm, sy / sm; J = NJ + 1
        if G.kind[i] == 0x01
            ufar, vfar, pfar = far_state(P, 0.5 * (G.X[i, NJ+1] + G.X[i+1, NJ+1]), 0.5 * (G.Y[i, NJ+1] + G.Y[i+1, NJ+1]))   # (see VORTEX)
            rb, ub, vb, ab, pb, un = inlet_state(P, r[I, J], u[I, J], v[I, J], a[I, J], p[I, J], nx, ny, ufar, vfar, pfar)
            r[I, J+1] = rb; u[I, J+1] = ub; v[I, J+1] = vb; a[I, J+1] = ab
            k[I, J+1] = un < 0 ? oftype(un, P.kinf) : k[I, J]; w[I, J+1] = un < 0 ? oftype(un, P.winf) : w[I, J]
        else
            un = u[I, J] * nx + v[I, J] * ny
            r[I, J+1] = r[I, J]; u[I, J+1] = u[I, J] - 2 * un * nx; v[I, J+1] = v[I, J] - 2 * un * ny; a[I, J+1] = a[I, J]; k[I, J+1] = k[I, J]; w[I, J+1] = w[I, J]
        end
        p[I, J+1], c2[I, J+1] = eos(P, r[I, J+1], a[I, J+1]); y[I, J+1] = massfrac(P, a[I, J+1])
    end
    @inbounds for j in 1:NJ, (ic, ig, f, sgn) in ((1, 0, 1, -1.0), (NI, NI + 1, NI + 1, 1.0))
        sx, sy = sgn * G.Six[f, j], sgn * G.Siy[f, j]; sm = hypot(sx, sy); nx, ny = sx / sm, sy / sm; I = ic + 1; Jg = ig + 1; J = j + 1
        rb, ub, vb, ab, pb, un = outlet_state(P, r[I, J], u[I, J], v[I, J], a[I, J], p[I, J], c2[I, J], nx, ny)
        r[Jg, J] = rb; u[Jg, J] = ub; v[Jg, J] = vb; a[Jg, J] = ab
        k[Jg, J] = un < 0 ? oftype(un, P.kinf) : k[I, J]; w[Jg, J] = un < 0 ? oftype(un, P.winf) : w[I, J]
        p[Jg, J], c2[Jg, J] = eos(P, rb, ab); y[Jg, J] = massfrac(P, ab)
    end
    # ---- Green-Gauss gradients, the SST coefficients and the sources ------------------------------------------------------------
    gt = TRIP_ON[] ? trip_field(G) : nothing                       # (the trip factor of each column, see TRIP_ON)
    @inbounds for j in 1:NJ, i in 1:NI
        I = i + 1; J = j + 1; iv = 1 / G.vol[i, j]
        if chm && G.dum[i, j]                                          # C+H: a dummy cell (see ch_rows): no gradient, source or eddy viscosity
            W.ux[i, j] = zero(T); W.uy[i, j] = zero(T); W.vx[i, j] = zero(T); W.vy[i, j] = zero(T)
            nut[I, J] = zero(T); dk[I, J] = zero(T); dw[I, J] = zero(T); W.sk[i, j] = zero(T); W.sw[i, j] = zero(T); W.sq[i, j] = zero(T)
            continue
        end
        ex, ey = G.Six[i+1, j], G.Siy[i+1, j]; wx_, wy_ = G.Six[i, j], G.Siy[i, j]; nx, ny = G.Sjx[i, j+1], G.Sjy[i, j+1]; sx, sy = G.Sjx[i, j], G.Sjy[i, j]
        gg(f) = (0.5 * iv * ((f[I, J] + f[I+1, J]) * ex - (f[I, J] + f[I-1, J]) * wx_ + (f[I, J] + f[I, J+1]) * nx - (f[I, J] + f[I, J-1]) * sx),
            0.5 * iv * ((f[I, J] + f[I+1, J]) * ey - (f[I, J] + f[I-1, J]) * wy_ + (f[I, J] + f[I, J+1]) * ny - (f[I, J] + f[I, J-1]) * sy))
        if chm && (G.iwall[i+1, j] || G.iwall[i, j] || G.jwall[i, j+1] || G.jwall[i, j])
            # C+H: a cell beside a wall face inside the index space (the base, the foil): across that face the wall's ghost, as the C mesh's
            # foil ghosts: u, v and k reflected, omega 2 omega_w - omega with omega_w = 60 nu / (0.075 d1^2), d1 = V / (2 |S|) of that face
            bE = G.iwall[i+1, j]; bW = G.iwall[i, j]; bN = G.jwall[i, j+1]; bS = G.jwall[i, j]
            ggw(fc, fE, fW, fN, fS) = (0.5 * iv * ((fc + fE) * ex - (fc + fW) * wx_ + (fc + fN) * nx - (fc + fS) * sx),
                0.5 * iv * ((fc + fE) * ey - (fc + fW) * wy_ + (fc + fN) * ny - (fc + fS) * sy))
            nw_ = MU_RATIO[] > 0 ? molnu(P, r[I, J], a[I, J], p[I, J]) : oftype(r[I, J], nu)
            wg(sxx, syy) = (d1 = 0.5 * G.vol[i, j] / hypot(sxx, syy); 2 * (60 * nw_ / (0.075 * d1 * d1)) - w[I, J])
            uc = u[I, J]; vc = v[I, J]; kc = k[I, J]
            ux, uy = ggw(uc, bE ? -uc : u[I+1, J], bW ? -uc : u[I-1, J], bN ? -uc : u[I, J+1], bS ? -uc : u[I, J-1])
            vx, vy = ggw(vc, bE ? -vc : v[I+1, J], bW ? -vc : v[I-1, J], bN ? -vc : v[I, J+1], bS ? -vc : v[I, J-1])
            kx, ky = ggw(kc, bE ? -kc : k[I+1, J], bW ? -kc : k[I-1, J], bN ? -kc : k[I, J+1], bS ? -kc : k[I, J-1])
            ox, oy = ggw(w[I, J], bE ? wg(ex, ey) : w[I+1, J], bW ? wg(wx_, wy_) : w[I-1, J], bN ? wg(nx, ny) : w[I, J+1], bS ? wg(sx, sy) : w[I, J-1])
        else
            ux, uy = gg(u); vx, vy = gg(v); kx, ky = gg(k); ox, oy = gg(w)
        end
        W.ux[i, j] = ux; W.uy[i, j] = uy; W.vx[i, j] = vx; W.vy[i, j] = vy
        T_DIFF[] > 0 && (W.gk[1, i, j] = kx; W.gk[2, i, j] = ky; W.gw[1, i, j] = ox; W.gw[2, i, j] = oy)   # (see T_DIFF)
        fr = reboud(P, r[I, J], a[I, J], p[I, J])
        # (KW_LAG's level 5: only a cell whose omega has collapsed, below a tenth of every neighbour's, takes the lagged rows)
        lagc = KW_LAG[] != 5 || val(w[I, J]) < 0.1 * min(val(w[I+1, J]), val(w[I-1, J]), val(w[I, J+1]), val(w[I, J-1]))
        gpi = gt === nothing ? 1.0 : gt[i]
        nt, dkk, dww, sk, sw = SA_ON[] ? sa_cell(P, r[I, J], k[I, J], ux, uy, vx, vy, kx, ky, max(G.wd[i, j], 1e-8), fr, G.xc[i, j] < SST_LAMINAR_X[], MU_RATIO[] > 0 ? molnu(P, r[I, J], a[I, J], p[I, J]) : P.nu, gpi) :
            MU_RATIO[] > 0 ? sst_cell(P, r[I, J], k[I, J], w[I, J], ux, uy, vx, vy, kx, ky, ox, oy, max(G.wd[i, j], 1e-8), fr, G.xc[i, j] < SST_LAMINAR_X[], molnu(P, r[I, J], a[I, J], p[I, J]), lagc, gpi) :
            sst_cell(P, r[I, J], k[I, J], w[I, J], ux, uy, vx, vy, kx, ky, ox, oy, max(G.wd[i, j], 1e-8), fr, G.xc[i, j] < SST_LAMINAR_X[], P.nu, lagc, gpi)
        rs = lagc ? frz(r[I, J]) : r[I, J]
        nut[I, J] = nt; dk[I, J] = dkk; dw[I, J] = dww; W.sk[i, j] = rs * sk; W.sw[i, j] = rs * sw   # (frz: see KW_LAG)
        W.sq[i, j] = merkle(P, r[I, J], a[I, J], p[I, J])
    end
    @inbounds for i in 1:NI                                           # eddy-viscosity ghosts across the cut (the partner's)
        foil(i) && continue
        ip = NI + 2 - i; nut[i+1, 1] = nut[ip, 2]; dk[i+1, 1] = dk[ip, 2]; dw[i+1, 1] = dw[ip, 2]
    end
    # ---- limited reconstruction gradients of rho, a, u, v ---------------------------------------------------------------------
    if P.order >= 2
        @inbounds for j in 1:NJ, i in 1:NI
            I = i + 1; J = j + 1; xc, yc = G.xc[i, j], G.yc[i, j]
            if chm && G.dum[i, j]                                      # C+H: a dummy cell (see ch_rows): no slope
                for m in 1:2; W.lr[m, i, j] = zero(T); W.la[m, i, j] = zero(T); W.lu[m, i, j] = zero(T); W.lv[m, i, j] = zero(T); end
                T_CONV[] > 0 && for m in 1:2; W.lk[m, i, j] = zero(T); W.lw[m, i, j] = zero(T); end
                continue
            end
            a11 = 0.0; a12 = 0.0; a22 = 0.0
            br = (zero(T), zero(T)); ba = br; bu = br; bv = br
            rmin = rmax = r[I, J]; amin = amax = a[I, J]; umin = umax = u[I, J]; vmin = vmax = v[I, J]
            bk = br; bw = br; kmin = kmax = k[I, J]; wmin = wmax = w[I, J]  # (T_CONV: k and omega)
            for (di, dj) in ((1, 0), (-1, 0), (0, 1), (0, -1))
                ii = i + di; jj = j + dj
                (1 <= ii <= NI && 1 <= jj <= NJ) || continue
                chm && ch_block(G, i, j, di, dj) && continue            # (C+H: no neighbour across a wall face, as at the C mesh's wall)
                dx = G.xc[ii, jj] - xc; dy = G.yc[ii, jj] - yc; wgt = LSQ_UNIT[] > 0 ? one(dx) : 1 / (dx * dx + dy * dy)   # (see LSQ_UNIT)
                a11 += wgt * dx * dx; a12 += wgt * dx * dy; a22 += wgt * dy * dy
                I2 = ii + 1; J2 = jj + 1
                e = r[I2, J2] - r[I, J]; br = (br[1] + wgt * dx * e, br[2] + wgt * dy * e); rmin = min(rmin, r[I2, J2]); rmax = max(rmax, r[I2, J2])
                e = a[I2, J2] - a[I, J]; ba = (ba[1] + wgt * dx * e, ba[2] + wgt * dy * e); amin = min(amin, a[I2, J2]); amax = max(amax, a[I2, J2])
                e = u[I2, J2] - u[I, J]; bu = (bu[1] + wgt * dx * e, bu[2] + wgt * dy * e); umin = min(umin, u[I2, J2]); umax = max(umax, u[I2, J2])
                e = v[I2, J2] - v[I, J]; bv = (bv[1] + wgt * dx * e, bv[2] + wgt * dy * e); vmin = min(vmin, v[I2, J2]); vmax = max(vmax, v[I2, J2])
                if T_CONV[] > 0                                        # (see T_CONV)
                    e = k[I2, J2] - k[I, J]; bk = (bk[1] + wgt * dx * e, bk[2] + wgt * dy * e); kmin = min(kmin, k[I2, J2]); kmax = max(kmax, k[I2, J2])
                    e = w[I2, J2] - w[I, J]; bw = (bw[1] + wgt * dx * e, bw[2] + wgt * dy * e); wmin = min(wmin, w[I2, J2]); wmax = max(wmax, w[I2, J2])
                end
            end
            det = a11 * a22 - a12 * a12
            gr = lsq_solve(a11, a12, a22, det, br); ga = lsq_solve(a11, a12, a22, det, ba); gu = lsq_solve(a11, a12, a22, det, bu); gv = lsq_solve(a11, a12, a22, det, bv)
            h3 = (P.venkat * sqrt(G.vol[i, j]))^3                      # (K h)^3: the limiter's smoothing scale, times a reference squared
            tr = one(T); ta = one(T); tu = one(T); tv = one(T)
            # (T_CONV: the gradients of k and omega; level 1 limits them below, with the smoothing relative to the cell's own value)
            gk_ = T_CONV[] > 0 ? lsq_solve(a11, a12, a22, det, bk) : bk; gw_ = T_CONV[] > 0 ? lsq_solve(a11, a12, a22, det, bw) : bw
            tk = one(T); tw = one(T); ek = h3 * (k[I, J] * k[I, J] + P.kinf * P.kinf); ew = h3 * (w[I, J] * w[I, J] + P.winf * P.winf)
            for f in 1:4                                               # the four face midpoints
                xf, yf = f == 1 ? (0.5 * (G.X[i+1, j] + G.X[i+1, j+1]), 0.5 * (G.Y[i+1, j] + G.Y[i+1, j+1])) :
                         f == 2 ? (0.5 * (G.X[i, j] + G.X[i, j+1]), 0.5 * (G.Y[i, j] + G.Y[i, j+1])) :
                         f == 3 ? (0.5 * (G.X[i, j+1] + G.X[i+1, j+1]), 0.5 * (G.Y[i, j+1] + G.Y[i+1, j+1])) :
                                  (0.5 * (G.X[i, j] + G.X[i+1, j]), 0.5 * (G.Y[i, j] + G.Y[i+1, j]))
                dx = xf - xc; dy = yf - yc
                lim(g, c, lo, hi, ref) = (dm = g[1] * dx + g[2] * dy; venkat(dm > 0 ? hi - c : lo - c, dm, h3 * ref * ref))
                tr = min(tr, lim(gr, r[I, J], rmin, rmax, 1.0)); ta = min(ta, lim(ga, a[I, J], amin, amax, 1.0))
                if T_CONV[] == 1                                       # (see T_CONV: level 1, the limited form)
                    dmk = gk_[1] * dx + gk_[2] * dy; tk = min(tk, venkat(dmk > 0 ? kmax - k[I, J] : kmin - k[I, J], dmk, ek))
                    dmw = gw_[1] * dx + gw_[2] * dy; tw = min(tw, venkat(dmw > 0 ? wmax - w[I, J] : wmin - w[I, J], dmw, ew))
                end
                if VENKAT_CHORD[] > 0                              # (see VENKAT_CHORD: the velocities' smoothing scale fixed)
                    limc(g, c, lo, hi) = (dm = g[1] * dx + g[2] * dy; venkat(dm > 0 ? hi - c : lo - c, dm, VENKAT_CHORD[]^3 * P.U * P.U))
                    tu = min(tu, limc(gu, u[I, J], umin, umax)); tv = min(tv, limc(gv, v[I, J], vmin, vmax))
                else
                    tu = min(tu, lim(gu, u[I, J], umin, umax, P.U)); tv = min(tv, lim(gv, v[I, J], vmin, vmax, P.U))
                end
            end
            tp = min(tr, ta)                                           # density and composition share one limiter (production)
            if LIM_SMOOTH[] > 0                                        # the limiter without its switches (see LIM_SMOOTH)
                ws_ = LIM_SMOOTH[]; dl_ = sqrt(h3)
                sext(fld, c, lo, hi, wd_) = begin                      # smooth lowest and highest difference to the neighbours (0, the cell's own, among them)
                    sp = exp(-(hi - c) / wd_); sm = exp((lo - c) / wd_)
                    for (di, dj) in ((1, 0), (-1, 0), (0, 1), (0, -1))
                        ii = i + di; jj = j + dj
                        (1 <= ii <= NI && 1 <= jj <= NJ) || continue
                        chm && ch_block(G, i, j, di, dj) && continue    # (C+H, as above)
                        e = fld[ii+1, jj+1] - c; sp += exp((e - (hi - c)) / wd_); sm += exp(((lo - c) - e) / wd_)
                    end
                    ((lo - c) - wd_ * Base.log(sm), (hi - c) + wd_ * Base.log(sp))
                end
                ulo, uhi = sext(u, u[I, J], umin, umax, dl_ * P.U); vlo, vhi = sext(v, v[I, J], vmin, vmax, dl_ * P.U)
                capl(x) = x <= 0.96 ? x : (x >= 1.04 ? one(x) : x - (x - 0.96) * (x - 0.96) / 0.16)
                inv8(x) = (x2 = x * x; x4 = x2 * x2; 1 / (x4 * x4)); rt8(x) = 1 / sqrt(sqrt(sqrt(x)))
                su8 = zero(T); sv8 = zero(T)
                for fc in 1:4                                          # the four face midpoints, as above
                    xf, yf = fc == 1 ? (0.5 * (G.X[i+1, j] + G.X[i+1, j+1]), 0.5 * (G.Y[i+1, j] + G.Y[i+1, j+1])) :
                             fc == 2 ? (0.5 * (G.X[i, j] + G.X[i, j+1]), 0.5 * (G.Y[i, j] + G.Y[i, j+1])) :
                             fc == 3 ? (0.5 * (G.X[i, j+1] + G.X[i+1, j+1]), 0.5 * (G.Y[i, j+1] + G.Y[i+1, j+1])) :
                                       (0.5 * (G.X[i, j] + G.X[i+1, j]), 0.5 * (G.Y[i, j] + G.Y[i+1, j]))
                    dxs = xf - xc; dys = yf - yc
                    lms(g, lo_, hi_, ref) = (dm = g[1] * dxs + g[2] * dys; capl(venkat(dm > 0 ? hi_ : lo_, dm, h3 * ref * ref)))
                    su8 += inv8(lms(gu, ulo, uhi, P.U)); sv8 += inv8(lms(gv, vlo, vhi, P.U))
                end
                # (density and composition keep the limiter in use: with them in the smooth form the ramp of rls_1011 stopped at weight 0.10, every step
                # refused at the cavity's front; the likely reason, an inference: extremes smoothed over 8e-5 let a face's composition go below zero
                # next to cells of composition 1e-6 to 1e-4, where real water's sound speed hangs on it)
                tu = (1 - ws_) * tu + ws_ * rt8(0.25 * su8); tv = (1 - ws_) * tv + ws_ * rt8(0.25 * sv8)
            end
            if MIX_FIRST[] > 0                                         # first order in and next to the mixture (see MIX_FIRST)
                tm = chm ? (a[I, J] + (G.iwall[i+1, j] ? a[I, J] : a[I+1, J]) + (G.iwall[i, j] ? a[I, J] : a[I-1, J]) + (G.jwall[i, j+1] ? a[I, J] : a[I, J+1]) + (G.jwall[i, j] ? a[I, J] : a[I, J-1])) / MIX_FIRST[] :   # (C+H: a wall's ghost has the cell's composition)
                     (a[I, J] + a[I+1, J] + a[I-1, J] + a[I, J+1] + a[I, J-1]) / MIX_FIRST[]
                gm = tm >= 1 ? zero(tm) : (tm <= 0 ? one(tm) : 1 - tm * tm * (3 - 2 * tm)); tp *= gm; tu *= gm; tv *= gm
                T_CONV[] > 0 && (tk *= gm; tw *= gm)                  # (T_CONV: first order there too)
            end
            W.lr[1, i, j] = tp * gr[1]; W.lr[2, i, j] = tp * gr[2]; fb = COMP_BOUND[] > 0 ? (ab_ = a[I, J] * (1 - a[I, J]); ab_ / (ab_ + COMP_BOUND[])) : one(T)
            W.la[1, i, j] = tp * fb * ga[1]; W.la[2, i, j] = tp * fb * ga[2]
            W.lu[1, i, j] = tu * gu[1]; W.lu[2, i, j] = tu * gu[2]; W.lv[1, i, j] = tv * gv[1]; W.lv[2, i, j] = tv * gv[2]
            if T_CONV[] > 0                                            # (see T_CONV; level 2: tk = tw = 1, unlimited)
                W.lk[1, i, j] = tk * gk_[1]; W.lk[2, i, j] = tk * gk_[2]; W.lw[1, i, j] = tw * gw_[1]; W.lw[2, i, j] = tw * gw_[2]
            end
        end
    else
        fill!(W.lr, zero(T)); fill!(W.la, zero(T)); fill!(W.lu, zero(T)); fill!(W.lv, zero(T))
        T_CONV[] > 0 && (fill!(W.lk, zero(T)); fill!(W.lw, zero(T)))
    end
    # ---- interior faces -----------------------------------------------------------------------------------------------------------
    # (iL, jL) and (iR, jR): the cells on the two sides; S = (sx, sy) points from L to R; (xf, yf) the face midpoint
    @inline function interior(iL, jL, iR, jR, sx, sy, xf, yf)
        IL = iL + 1; JL = jL + 1; IR = iR + 1; JR = jR + 1; sm = hypot(sx, sy); nx, ny = sx / sm, sy / sm
        dxL = xf - G.xc[iL, jL]; dyL = yf - G.yc[iL, jL]; dxR = xf - G.xc[iR, jR]; dyR = yf - G.yc[iR, jR]
        rL = r[IL, JL] + W.lr[1, iL, jL] * dxL + W.lr[2, iL, jL] * dyL; rR = r[IR, JR] + W.lr[1, iR, jR] * dxR + W.lr[2, iR, jR] * dyR
        aL = a[IL, JL] + W.la[1, iL, jL] * dxL + W.la[2, iL, jL] * dyL; aR = a[IR, JR] + W.la[1, iR, jR] * dxR + W.la[2, iR, jR] * dyR
        uL = u[IL, JL] + W.lu[1, iL, jL] * dxL + W.lu[2, iL, jL] * dyL; uR = u[IR, JR] + W.lu[1, iR, jR] * dxR + W.lu[2, iR, jR] * dyR
        vL = v[IL, JL] + W.lv[1, iL, jL] * dxL + W.lv[2, iL, jL] * dyL; vR = v[IR, JR] + W.lv[1, iR, jR] * dxR + W.lv[2, iR, jR] * dyR
        aL = min(max(aL, zero(aL)), one(aL)); aR = min(max(aR, zero(aR)), one(aR))
        rL = max(rL, oftype(rL, RHO_FLOOR[] * P.rv)); rR = max(rR, oftype(rR, RHO_FLOOR[] * P.rv))   # (see RHO_FLOOR)
        pL, cL = eos(P, rL, aL); pR, cR = eos(P, rR, aR)
        md, fx, fy, wl = ausm(P, rL, uL, vL, pL, cL, rR, uR, vR, pR, cR, nx, ny)
        if T_CONV[] == 1                                               # (see T_CONV) the face values of k and omega: limited, kept positive
            kL = tpos(k[IL, JL], W.lk[1, iL, jL] * dxL + W.lk[2, iL, jL] * dyL); kR = tpos(k[IR, JR], W.lk[1, iR, jR] * dxR + W.lk[2, iR, jR] * dyR)
            wL = tpos(w[IL, JL], W.lw[1, iL, jL] * dxL + W.lw[2, iL, jL] * dyL); wR = tpos(w[IR, JR], W.lw[1, iR, jR] * dxR + W.lw[2, iR, jR] * dyR)
        elseif T_CONV[] == 2                                           # (level 2, the diagnostic: unlimited linear, the study's form)
            kL = k[IL, JL] + W.lk[1, iL, jL] * dxL + W.lk[2, iL, jL] * dyL; kR = k[IR, JR] + W.lk[1, iR, jR] * dxR + W.lk[2, iR, jR] * dyR
            wL = w[IL, JL] + W.lw[1, iL, jL] * dxL + W.lw[2, iL, jL] * dyL; wR = w[IR, JR] + W.lw[1, iR, jR] * dxR + W.lw[2, iR, jR] * dyR
        else                                                           # (the default: the cell values)
            kL = k[IL, JL]; kR = k[IR, JR]; wL = w[IL, JL]; wR = w[IR, JR]
        end
        if UPW_SMOOTH[] > 0 && UPW_SCALAR[] >= 1
            fq = md * (wl * massfrac(P, aL) + (1 - wl) * massfrac(P, aR))
            fk = md * (wl * kL + (1 - wl) * kR); fw = md * (wl * wL + (1 - wl) * wR)
        elseif UPW_SMOOTH[] > 0 && UPW_SCALAR[] > 0
            # the positive smooth form: f = m+ s_L + m- s_R with m+ = (m + |m|*) / 2 >= 0 and m- = (m - |m|*) / 2 <= 0, where |m|* is
            # |m| outside the band |m| < es and (m^2 + es^2) / (2 es) inside (continuous slope; never below |m|)
            ebd = UPW_SDENS[] == 1 ? 2 * rL * rR / (rL + rR) : wl * rL + (1 - wl) * rR                       # the density of the band's width
            (UPW_SHARM[] > 0 && UPW_SDENS[] != 1) && (ebd = ebd^(1 - UPW_SHARM[]) * (2 * rL * rR / (rL + rR))^UPW_SHARM[])   # (see UPW_SHARM)
            es = UPW_SCALAR[] * P.U * ebd; am = abs(md) >= es ? abs(md) : (md * md + es * es) / (2 * es)
            mp = 0.5 * (md + am); mn = 0.5 * (md - am)
            fq = mp * massfrac(P, aL) + mn * massfrac(P, aR); fk = mp * kL + mn * kR; fw = mp * wL + mn * wR
        else
            fq = md * (md >= 0 ? massfrac(P, aL) : massfrac(P, aR))
            fk = md * (md >= 0 ? kL : kR); fw = md * (md >= 0 ? wL : wR)
        end
        # viscous: mean Green-Gauss gradients with the compact correction along the line of centres
        ddx = G.xc[iR, jR] - G.xc[iL, jL]; ddy = G.yc[iR, jR] - G.yc[iL, jL]; d2 = ddx * ddx + ddy * ddy
        rb = 0.5 * (r[IL, JL] + r[IR, JR]); mm = MU_RATIO[] > 0 ? 0.5 * (r[IL, JL] * molnu(P, r[IL, JL], a[IL, JL], p[IL, JL]) + r[IR, JR] * molnu(P, r[IR, JR], a[IR, JR], p[IR, JR])) : rb * nu   # molecular dynamic viscosity at the face
        mu = MU_RATIO[] > 0 ? mm + rb * 0.5 * (nut[IL, JL] + nut[IR, JR]) : rb * (nu + 0.5 * (nut[IL, JL] + nut[IR, JR]))
        if V_LSQ[] > 0                                                 # (see V_LSQ, the diagnostic) the reconstruction's least-squares gradients
            gux = 0.5 * (W.lu[1, iL, jL] + W.lu[1, iR, jR]); guy = 0.5 * (W.lu[2, iL, jL] + W.lu[2, iR, jR]); gvx = 0.5 * (W.lv[1, iL, jL] + W.lv[1, iR, jR]); gvy = 0.5 * (W.lv[2, iL, jL] + W.lv[2, iR, jR])
        else
            gux = 0.5 * (W.ux[iL, jL] + W.ux[iR, jR]); guy = 0.5 * (W.uy[iL, jL] + W.uy[iR, jR]); gvx = 0.5 * (W.vx[iL, jL] + W.vx[iR, jR]); gvy = 0.5 * (W.vy[iL, jL] + W.vy[iR, jR])
        end
        cu = ((u[IR, JR] - u[IL, JL]) - (gux * ddx + guy * ddy)) / d2; cv = ((v[IR, JR] - v[IL, JL]) - (gvx * ddx + gvy * ddy)) / d2
        gux += cu * ddx; guy += cu * ddy; gvx += cv * ddx; gvy += cv * ddy
        dv = gux + gvy; txx = mu * (2 * gux - (2 / 3) * dv); tyy = mu * (2 * gvy - (2 / 3) * dv); txy = mu * (guy + gvx)
        lam = (sx * ddx + sy * ddy) / d2
        if T_DIFF[] > 0                                                # (see T_DIFF) the full face gradient, the momentum equations' form
            ck0 = MU_RATIO[] > 0 ? mm + rb * 0.5 * (dk[IL, JL] + dk[IR, JR]) : rb * (nu + 0.5 * (dk[IL, JL] + dk[IR, JR]))
            cw0 = MU_RATIO[] > 0 ? mm + rb * 0.5 * (dw[IL, JL] + dw[IR, JR]) : rb * (nu + 0.5 * (dw[IL, JL] + dw[IR, JR]))
            gkx = 0.5 * (W.gk[1, iL, jL] + W.gk[1, iR, jR]); gky = 0.5 * (W.gk[2, iL, jL] + W.gk[2, iR, jR]); ccx = ((k[IR, JR] - k[IL, JL]) - (gkx * ddx + gky * ddy)) / d2
            gwx = 0.5 * (W.gw[1, iL, jL] + W.gw[1, iR, jR]); gwy = 0.5 * (W.gw[2, iL, jL] + W.gw[2, iR, jR]); cwx = ((w[IR, JR] - w[IL, JL]) - (gwx * ddx + gwy * ddy)) / d2
            kdif = ck0 * ((gkx + ccx * ddx) * sx + (gky + ccx * ddy) * sy); wdif = cw0 * ((gwx + cwx * ddx) * sx + (gwy + cwx * ddy) * sy)
        else
            ck = MU_RATIO[] > 0 ? (mm + rb * 0.5 * (dk[IL, JL] + dk[IR, JR])) * lam : rb * (nu + 0.5 * (dk[IL, JL] + dk[IR, JR])) * lam
            cw = MU_RATIO[] > 0 ? (mm + rb * 0.5 * (dw[IL, JL] + dw[IR, JR])) * lam : rb * (nu + 0.5 * (dw[IL, JL] + dw[IR, JR])) * lam
            kdif = ck * (k[IR, JR] - k[IL, JL]); wdif = cw * (w[IR, JR] - w[IL, JL])
        end
        (md * sm, fx * sm - (txx * sx + txy * sy), fy * sm - (txy * sx + tyy * sy), fq * sm, fk * sm - kdif, fw * sm - wdif)
    end
    Fi, Fj = W.Fi, W.Fj
    @inbounds for j in 1:NJ, f in 2:NI
        if chm && (G.iwall[f, j] || G.dum[f-1, j] || G.dum[f, j])        # C+H: a wall face (its flux below, from `walls`) or a dummy's face: none here
            for m in 1:NQ; Fi[m, f, j] = zero(T); end
            continue
        end
        F = interior(f - 1, j, f, j, G.Six[f, j], G.Siy[f, j], 0.5 * (G.X[f, j] + G.X[f, j+1]), 0.5 * (G.Y[f, j] + G.Y[f, j+1]))
        for m in 1:NQ; Fi[m, f, j] = F[m]; end
    end
    @inbounds for f in 2:NJ, i in 1:NI
        if chm && (G.jwall[i, f] || G.dum[i, f-1] || G.dum[i, f])        # (C+H, as above)
            for m in 1:NQ; Fj[m, i, f] = zero(T); end
            continue
        end
        F = interior(i, f - 1, i, f, G.Sjx[i, f], G.Sjy[i, f], 0.5 * (G.X[i, f] + G.X[i+1, f]), 0.5 * (G.Y[i, f] + G.Y[i+1, f]))
        for m in 1:NQ; Fj[m, i, f] = F[m]; end
    end
    # ---- boundary faces -----------------------------------------------------------------------------------------------------------
    # a boundary state (rb, ub, vb, ab, pb) crossing a face of outward area vector (sx, sy): the exact flux of that state
    @inline function through(rb, ub, vb, ab, pb, kb, wb, sx, sy)
        md = rb * (ub * sx + vb * sy)
        (md, md * ub + pb * sx, md * vb + pb * sy, md * massfrac(P, ab), md * kb, md * wb)
    end
    # (B_FACE, WALL_P, WALL_V, WALL_T) the state of cell (i, j) reconstructed at the point (xf, yf) with its limited least-squares slopes, the
    # density floored and the composition clipped as at the interior faces; and (T_CONV) its k and omega there (the cell's own without T_CONV)
    @inline function facest(i, j, xf, yf)
        Ic = i + 1; Jc = j + 1; ex_ = xf - G.xc[i, j]; ey_ = yf - G.yc[i, j]
        rF = r[Ic, Jc] + W.lr[1, i, j] * ex_ + W.lr[2, i, j] * ey_; aF = a[Ic, Jc] + W.la[1, i, j] * ex_ + W.la[2, i, j] * ey_
        uF = u[Ic, Jc] + W.lu[1, i, j] * ex_ + W.lu[2, i, j] * ey_; vF = v[Ic, Jc] + W.lv[1, i, j] * ex_ + W.lv[2, i, j] * ey_
        aF = min(max(aF, zero(aF)), one(aF)); rF = max(rF, oftype(rF, RHO_FLOOR[] * P.rv))
        pF, cF = eos(P, rF, aF)
        rF, uF, vF, aF, pF, cF
    end
    @inline function facekw(i, j, xf, yf)
        Ic = i + 1; Jc = j + 1; ex_ = xf - G.xc[i, j]; ey_ = yf - G.yc[i, j]
        T_CONV[] == 1 && return (tpos(k[Ic, Jc], W.lk[1, i, j] * ex_ + W.lk[2, i, j] * ey_), tpos(w[Ic, Jc], W.lw[1, i, j] * ex_ + W.lw[2, i, j] * ey_))
        T_CONV[] == 2 && return (k[Ic, Jc] + W.lk[1, i, j] * ex_ + W.lk[2, i, j] * ey_, w[Ic, Jc] + W.lw[1, i, j] * ex_ + W.lw[2, i, j] * ey_)
        (k[Ic, Jc], w[Ic, Jc])
    end
    # (WALL_P, WALL_V, WALL_T) the momentum flux through the wall face of cell (i, j) on its side sd (see wall_side), S = (sx, sy) into the
    # cell, in the sign of the C mesh's foil flux: p S - |S| tau.n; and the pressure pw it uses (the force on the body is -(fxm, fym); see wall_fluxes)
    @inline function wall_mom(i, j, sx, sy, sd)
        I = i + 1; J = j + 1; sm = hypot(sx, sy); nx = sx / sm; ny = sy / sm; tx = -ny; ty = nx
        xf, yf = wall_mid(G, i, j, sd)
        nw = MU_RATIO[] > 0 ? molnu(P, r[I, J], a[I, J], p[I, J]) : oftype(r[I, J], nu)
        d1 = 0.5 * G.vol[i, j] / sm; g = r[I, J] * nw * sm / d1; un = u[I, J] * nx + v[I, J] * ny
        rF, _, _, aF, pF, _ = facest(i, j, xf, yf)
        pw = WALL_P[] > 0 ? pF : p[I, J]
        fxm = pw * sx; fym = pw * sy
        if WALL_V[] > 0 || WALL_T[] > 0
            mw = MU_RATIO[] > 0 ? rF * molnu(P, rF, aF, pF) : rF * nu        # the molecular dynamic viscosity AT the wall (the wall's state)
            i2, j2 = wall_next(i, j, sd); I2 = i2 + 1; J2 = j2 + 1
            e1x = G.xc[i, j] - xf; e1y = G.yc[i, j] - yf; e2x = G.xc[i2, j2] - xf; e2y = G.yc[i2, j2] - yf
            d1g = e1x * nx + e1y * ny; t1 = e1x * tx + e1y * ty; d2g = e2x * nx + e2y * ny; t2 = e2x * tx + e2y * ty
            # the tangential offsets: C, the derivative along the wall of the first-order wall gradient u/d (v/d) at the wall cells' feet
            # (this face's and its wall neighbours'; central, one-sided at a wall's end, none on a lone face)
            di_ = sd <= 2 ? 1 : 0; dj_ = 1 - di_
            hm = wall_on(G, i - di_, j - dj_, sd); hp = wall_on(G, i + di_, j + dj_, sd)
            a0u, a0v, s0 = wall_g1(G, u, v, i, j, sd, xf, yf, tx, ty)
            if hm && hp
                aum, avm, sl_ = wall_g1(G, u, v, i - di_, j - dj_, sd, xf, yf, tx, ty); aup, avp, sr_ = wall_g1(G, u, v, i + di_, j + dj_, sd, xf, yf, tx, ty)
                Cu = (aup - aum) / (sr_ - sl_); Cv = (avp - avm) / (sr_ - sl_)
            elseif hp
                aup, avp, sr_ = wall_g1(G, u, v, i + di_, j + dj_, sd, xf, yf, tx, ty); Cu = (aup - a0u) / (sr_ - s0); Cv = (avp - a0v) / (sr_ - s0)
            elseif hm
                aum, avm, sl_ = wall_g1(G, u, v, i - di_, j - dj_, sd, xf, yf, tx, ty); Cu = (a0u - aum) / (s0 - sl_); Cv = (a0v - avm) / (s0 - sl_)
            else
                Cu = zero(a0u); Cv = zero(a0v)
            end
            u1 = u[I, J] - Cu * d1g * t1; v1 = v[I, J] - Cv * d1g * t1; u2 = u[I2, J2] - Cu * d2g * t2; v2 = v[I2, J2] - Cv * d2g * t2
            den = d1g * d2g * (d2g - d1g); q1 = d2g * d2g / den; q2 = d1g * d1g / den  # one-sided, second order: (u1 d2^2 - u2 d1^2) / (d1 d2 (d2 - d1))
            dux = q1 * u1 - q2 * u2; dvn = q1 * v1 - q2 * v2; dnn = dux * nx + dvn * ny # d u/dn, d v/dn, d u_n/dn at the wall
            if WALL_V[] > 0
                fxm -= (4 / 3) * mw * sm * dnn * nx; fym -= (4 / 3) * mw * sm * dnn * ny
            else
                fxm -= (4 / 3) * g * un * nx; fym -= (4 / 3) * g * un * ny
            end
            if WALL_T[] > 0
                fxm -= mw * sm * (dux - dnn * nx); fym -= mw * sm * (dvn - dnn * ny)
            else
                fxm -= g * (u[I, J] - un * nx); fym -= g * (v[I, J] - un * ny)
            end
        else
            fxm -= g * (u[I, J] + un * nx / 3); fym -= g * (v[I, J] + un * ny / 3)
        end
        fxm, fym, pw
    end
    wkeys = WALL_P[] > 0 || WALL_V[] > 0 || WALL_T[] > 0
    @inbounds for j in 1:NJ, (ic, ig, f, sgn) in ((1, 0, 1, -1.0), (NI, NI + 1, NI + 1, 1.0))
        Jg = ig + 1; J = j + 1
        if B_FACE[] > 0                                                # (see B_FACE) the boundary state from the face's reconstructed state
            xf_ = 0.5 * (G.X[f, j] + G.X[f, j+1]); yf_ = 0.5 * (G.Y[f, j] + G.Y[f, j+1]); sx_ = sgn * G.Six[f, j]; sy_ = sgn * G.Siy[f, j]; sm_ = hypot(sx_, sy_)
            rF, uF, vF, aF, pF, cF = facest(ic, j, xf_, yf_); kF, wF = facekw(ic, j, xf_, yf_)
            rb_, ub_, vb_, ab_, pb_, un_ = outlet_state(P, rF, uF, vF, aF, pF, cF, sx_ / sm_, sy_ / sm_)
            F = through(rb_, ub_, vb_, ab_, pb_, un_ < 0 ? oftype(un_, P.kinf) : kF, un_ < 0 ? oftype(un_, P.winf) : wF, sx_, sy_)
        else
            F = through(r[Jg, J], u[Jg, J], v[Jg, J], a[Jg, J], p[Jg, J], k[Jg, J], w[Jg, J], sgn * G.Six[f, j], sgn * G.Siy[f, j])
        end
        for m in 1:NQ; Fi[m, f, j] = sgn * F[m]; end
    end
    @inbounds for i in 1:NI
        I = i + 1; sx, sy = G.Sjx[i, NJ+1], G.Sjy[i, NJ+1]; J = NJ + 1
        if G.kind[i] == 0x01
            if B_FACE[] > 0                                            # (see B_FACE)
                xf_ = 0.5 * (G.X[i, NJ+1] + G.X[i+1, NJ+1]); yf_ = 0.5 * (G.Y[i, NJ+1] + G.Y[i+1, NJ+1]); sm_ = hypot(sx, sy)
                rF, uF, vF, aF, pF, _ = facest(i, NJ, xf_, yf_); kF, wF = facekw(i, NJ, xf_, yf_); uf_, vf_, pf_ = far_state(P, xf_, yf_)
                rb_, ub_, vb_, ab_, pb_, un_ = inlet_state(P, rF, uF, vF, aF, pF, sx / sm_, sy / sm_, uf_, vf_, pf_)
                F = through(rb_, ub_, vb_, ab_, pb_, un_ < 0 ? oftype(un_, P.kinf) : kF, un_ < 0 ? oftype(un_, P.winf) : wF, sx, sy)
            else
                F = through(r[I, J+1], u[I, J+1], v[I, J+1], a[I, J+1], p[I, J+1], k[I, J+1], w[I, J+1], sx, sy)
            end
            for m in 1:NQ; Fj[m, i, NJ+1] = F[m]; end
        else
            ps_ = WALL_P[] > 0 ? facest(i, NJ, 0.5 * (G.X[i, NJ+1] + G.X[i+1, NJ+1]), 0.5 * (G.Y[i, NJ+1] + G.Y[i+1, NJ+1]))[5] : p[I, J]   # (see WALL_P: the slip face)
            Fj[1, i, NJ+1] = zero(T); Fj[2, i, NJ+1] = ps_ * sx; Fj[3, i, NJ+1] = ps_ * sy; Fj[4, i, NJ+1] = zero(T); Fj[5, i, NJ+1] = zero(T); Fj[6, i, NJ+1] = zero(T)
        end
        sx, sy = G.Sjx[i, 1], G.Sjy[i, 1]; sm = hypot(sx, sy); nx, ny = sx / sm, sy / sm
        if foil(i) && chm                                              # C+H: the bottom of a dummy cell; the foil's wall is a face of `walls`
            for m in 1:NQ; Fj[m, i, 1] = zero(T); end
        elseif foil(i)                                                 # no-slip wall: pressure and the Stokes traction; k_w = 0, omega_w
            d1 = 0.5 * G.vol[i, 1] / sm; nw = MU_RATIO[] > 0 ? molnu(P, r[I, 2], a[I, 2], p[I, 2]) : oftype(r[I, 2], nu)
            ww = 60 * nw / (0.075 * d1 * d1); g = r[I, 2] * nw * sm / d1; un = u[I, 2] * nx + v[I, 2] * ny
            if wkeys                                                   # (see WALL_P, WALL_V, WALL_T)
                fxm, fym, pwf = wall_mom(i, 1, sx, sy, 1); W.fw[1, i-NIW] = fxm; W.fw[2, i-NIW] = fym; W.fw[3, i-NIW] = pwf
                Fj[1, i, 1] = zero(T); Fj[2, i, 1] = fxm; Fj[3, i, 1] = fym
            else
                Fj[1, i, 1] = zero(T); Fj[2, i, 1] = p[I, 2] * sx - g * (u[I, 2] + un * nx / 3); Fj[3, i, 1] = p[I, 2] * sy - g * (v[I, 2] + un * ny / 3)
            end
            Fj[4, i, 1] = zero(T); Fj[5, i, 1] = SA_ON[] ? -(g / SA_SIGMA) * k[I, 2] : -g * k[I, 2]; Fj[6, i, 1] = -g * (w[I, 2] - ww)   # (SA: nt's wall flux rho nu/sigma (0 - nt)/d1)
        elseif i <= NIW                                                # the wake cut: L the partner, R this cell; first order, thin layer
            ip = NI + 1 - i; IP = ip + 1
            if CUT_FIX[] > 0                                           # (see CUT_FIX) an ordinary interior face, S from L to R
                F = interior(ip, 1, i, 1, sx, sy, 0.5 * (G.X[i, 1] + G.X[i+1, 1]), 0.5 * (G.Y[i, 1] + G.Y[i+1, 1]))
            else
                md, fx, fy = ausm(P, r[IP, 2], u[IP, 2], v[IP, 2], p[IP, 2], c2[IP, 2], r[I, 2], u[I, 2], v[I, 2], p[I, 2], c2[I, 2], nx, ny)
                dd = hypot(G.xc[i, 1] - G.xc[ip, 1], G.yc[i, 1] - G.yc[ip, 1]); rb = 0.5 * (r[IP, 2] + r[I, 2]); gm = sm / dd
                mmc = MU_RATIO[] > 0 ? 0.5 * (r[IP, 2] * molnu(P, r[IP, 2], a[IP, 2], p[IP, 2]) + r[I, 2] * molnu(P, r[I, 2], a[I, 2], p[I, 2])) - rb * nu : zero(rb)   # the change of the molecular part (zero under the production rule)
                mu = (rb * (nu + 0.5 * (nut[IP, 2] + nut[I, 2])) + mmc) * gm; ck = (rb * (nu + 0.5 * (dk[IP, 2] + dk[I, 2])) + mmc) * gm; cw = (rb * (nu + 0.5 * (dw[IP, 2] + dw[I, 2])) + mmc) * gm
                F = (md * sm, fx * sm - mu * (u[I, 2] - u[IP, 2]), fy * sm - mu * (v[I, 2] - v[IP, 2]), md * sm * (md >= 0 ? y[IP, 2] : y[I, 2]),
                    md * sm * (md >= 0 ? k[IP, 2] : k[I, 2]) - ck * (k[I, 2] - k[IP, 2]), md * sm * (md >= 0 ? w[IP, 2] : w[I, 2]) - cw * (w[I, 2] - w[IP, 2]))
            end
            for m in 1:NQ; Fj[m, i, 1] = F[m]; Fj[m, ip, 1] = -F[m]; end
        end
    end
    @inbounds for j in 1:NJ, i in 1:NI
        vol = G.vol[i, j]
        for m in 1:NQ; R[m, i, j] = Fi[m, i+1, j] - Fi[m, i, j] + Fj[m, i, j+1] - Fj[m, i, j]; end
        R[4, i, j] -= W.sq[i, j] * vol; R[5, i, j] -= W.sk[i, j] * vol; R[6, i, j] -= W.sw[i, j] * vol
        SA_ON[] && (R[6, i, j] = (q[6, i, j] - P.winf) * P.U * vol)  # Spalart-Allmaras: omega held at the free stream's value (a trivial row)
    end
    if chm
        # C+H (see ch_rows): the wall faces inside the index space, each with the C mesh's foil flux from its own cell (S into the cell): no
        # mass, pressure and the Stokes traction, k (or nt) = 0, omega_w; then the dummy cells' trivial rows
        @inbounds for (kw, (i, j, sx, sy)) in enumerate(G.walls)
            I = i + 1; J = j + 1; sm = hypot(sx, sy); nx, ny = sx / sm, sy / sm
            d1 = 0.5 * G.vol[i, j] / sm; nw = MU_RATIO[] > 0 ? molnu(P, r[I, J], a[I, J], p[I, J]) : oftype(r[I, J], nu)
            ww = 60 * nw / (0.075 * d1 * d1); g = r[I, J] * nw * sm / d1; un = u[I, J] * nx + v[I, J] * ny
            if wkeys                                                   # (see WALL_P, WALL_V, WALL_T)
                fxm, fym, pwf = wall_mom(i, j, sx, sy, wall_side(G, i, j, sx, sy)); W.fw[1, kw] = fxm; W.fw[2, kw] = fym; W.fw[3, kw] = pwf
                R[2, i, j] -= fxm; R[3, i, j] -= fym
            else
                R[2, i, j] -= p[I, J] * sx - g * (u[I, J] + un * nx / 3); R[3, i, j] -= p[I, J] * sy - g * (v[I, J] + un * ny / 3)
            end
            R[5, i, j] -= SA_ON[] ? -(g / SA_SIGMA) * k[I, J] : -g * k[I, J]
            SA_ON[] || (R[6, i, j] -= -g * (w[I, J] - ww))               # (Spalart-Allmaras: omega's row stays trivial)
        end
        @inbounds for j in 1:G.NH, i in NIW+1:NIW+NIF
            vol = G.vol[i, j]
            R[1, i, j] = (q[1, i, j] - 1) * P.U * vol; R[2, i, j] = (q[2, i, j] - P.uinf) * P.U * vol; R[3, i, j] = (q[3, i, j] - P.vinf) * P.U * vol
            R[4, i, j] = q[4, i, j] * P.U * vol; R[5, i, j] = (q[5, i, j] - P.kinf) * P.U * vol; R[6, i, j] = (q[6, i, j] - P.winf) * P.U * vol
        end
    end
    R
end
residual(C::Cav, q::Array{Float64,3}) = residual!(similar(q), q, C.wf, C.G, C.P)

"Uniform free-stream start."
function freestream(C::Cav)
    P = C.P; q = zeros(NQ, C.G.NI, C.G.NJ)
    q[1, :, :] .= 1.0; q[2, :, :] .= P.uinf; q[3, :, :] .= P.vinf; q[4, :, :] .= 0.0; q[5, :, :] .= P.kinf; q[6, :, :] .= P.winf
    q
end

# ---- Jacobian ---------------------------------------------------------------------------------------------------------------------
"Cells whose equations can depend on cell (i, j) within radius r: the direct box and, near the cut, its mirror."
function affected(NI, NJ, NIW, NIF, i, j, r)
    out = Int32[]
    for jj in max(1, j - r):min(NJ, j + r), ii in max(1, i - r):min(NI, i + r); push!(out, ii + NI * (jj - 1)); end
    if j <= r && (i <= NIW + r || i > NIW + NIF - r)
        im = NI + 1 - i
        for jj in 1:(r + 1 - j), ii in max(1, im - r):min(NI, im + r); push!(out, ii + NI * (jj - 1)); end
    end
    unique!(sort!(out))
end
function colour_plan(C::Cav; r::Int=2)
    C.plan[] === nothing || return C.plan[]
    G = C.G; NI, NJ, NIW, NIF = G.NI, G.NJ, G.NIW, G.NIF; B = 2r + 1; ncol = B * B + B * r
    cells = [Int32[] for _ in 1:ncol]; aff = Vector{Vector{Int32}}(undef, NI * NJ)
    for j in 1:NJ, i in 1:NI
        col = (i <= NIW + 3r && j <= r) ? B * B + (i % B) + B * (j - 1) + 1 : (i % B) + B * (j % B) + 1
        push!(cells[col], i + NI * (j - 1)); aff[i+NI*(j-1)] = affected(NI, NJ, NIW, NIF, i, j, r)
    end
    owner = zeros(Int32, NI * NJ)
    for c in 1:ncol
        fill!(owner, 0)
        for p in cells[c], qq in aff[p]
            owner[qq] == 0 || error("colouring conflict at cell $qq, colour $c")
            owner[qq] = p
        end
    end
    C.plan[] = (; cells, aff, ncol)
end
"""The exact Jacobian dR/dq (sparse, unknown index m + NQ (cell - 1)) by dual numbers and the colouring. With lag > 0 (the march's
opt-in kwlag only) the turbulence rows take the lagged form of KW_LAG instead: a matrix for the march's step, not the Jacobian."""
function jacobian(C::Cav, q::Array{Float64,3}; lag::Int=0)
    lag == 0 && return jacobian_dual(C, q)
    KW_LAG[] = lag
    try
        return jacobian_dual(C, q)
    finally
        KW_LAG[] = 0
    end
end
"""Work arrays of the matrix's passes, shared by all flows: a pass takes a set and gives it back, so there are never more sets than threads,
however many flows build their matrices at once."""
const DUAL_WORK = Dict{NTuple{3,Int},Vector{Any}}(); const DUAL_LOCK = ReentrantLock()
function dual_work(f, G::Geo)
    key = (G.NI, G.NJ, max(length(G.walls), G.NIF)); T = Dv
    w = @lock DUAL_LOCK (l = get!(DUAL_WORK, key) do; Any[]; end; isempty(l) ? nothing : pop!(l))
    w === nothing && (w = (W=Work{T}(G), q=zeros(T, NQ, G.NI, G.NJ), R=zeros(T, NQ, G.NI, G.NJ)))
    try
        f(w.W, w.q, w.R)
    finally
        @lock DUAL_LOCK push!(DUAL_WORK[key], w)
    end
end
"One pass: the columns of all cells of one colour, the six unknowns of a cell at once. `col[c+1]`: the entries of column c; `at[c]`: the pass and the place they are kept in."
function jacobian_pass!(Ic, Vc, col, at, id, C::Cav, plan, colour, W, qd::Array{T,3}, Rd::Array{T,3}) where {T}
    n = ncell(C); cells = plan.cells[colour]::Vector{Int32}; aff = plan.aff::Vector{Vector{Int32}}; qv = reshape(qd, NQ, n); Rv = reshape(Rd, NQ, n)
    sizehint!(Ic, 60 * NQ * length(cells)); sizehint!(Vc, 60 * NQ * length(cells))
    for pc in cells, m in 1:NQ; qv[m, pc] = T(val(qv[m, pc]), ntuple(mm -> mm == m ? 1.0 : 0.0, Val(NQ))); end
    residual!(Rd, qd, W, C.G, C.P)
    @inbounds for pc in cells
        for m in 1:NQ
            c = m + NQ * (pc - 1); o = length(Ic); at[c] = (id, o)
            for qc in aff[pc], mm in 1:NQ
                d = deriv(Rv[mm, qc], m)
                d == 0 || (push!(Ic, mm + NQ * (qc - 1)); push!(Vc, d))
            end
            col[c+1] = length(Ic) - o
        end
        for m in 1:NQ; qv[m, pc] = T(val(qv[m, pc])); end
    end
end
function jacobian_dual(C::Cav, q::Array{Float64,3})
    n = ncell(C); plan = colour_plan(C); colours = [c for c in 1:plan.ncol if !isempty(plan.cells[c])]
    col = zeros(Int, NQ * n + 1); at = Vector{NTuple{2,Int}}(undef, NQ * n); parts = [(Int[], Float64[]) for _ in colours]; next = Threads.Atomic{Int}(1)
    @sync for _ in 1:min(length(C.wd), length(colours))
        Threads.@spawn dual_work(C.G) do W, qd, Rd
            qd .= Dv.(q)
            while (id = Threads.atomic_add!(next, 1)) <= length(colours); jacobian_pass!(parts[id]..., col, at, id, C, plan, colours[id], W, qd, Rd); end
        end
    end
    col[1] = 1; cumsum!(col, col); rows = Vector{Int}(undef, col[end] - 1); vals = Vector{Float64}(undef, col[end] - 1)      # (the cells a cell acts on are in rising order: so are a column's rows)
    Threads.@threads for c in 1:NQ*n
        k, o = at[c]; Ic, Vc = parts[k]; len = col[c+1] - col[c]; copyto!(rows, col[c], Ic, o + 1, len); copyto!(vals, col[c], Vc, o + 1, len)
    end
    SparseMatrixCSC(NQ * n, NQ * n, col, rows, vals)
end
"Directional derivative dR/dq . dq by one dual evaluation (the reference of the Jacobian check)."
function directional(C::Cav, q::Array{Float64,3}, dq::Array{Float64,3})
    qd = Dn.(q, dq); Rd = zeros(Dn, size(q)); residual!(Rd, qd, C.wd[1], C.G, C.P); [x.d for x in Rd]
end
"The mass matrix of the time-accurate system: V dU/dq, block diagonal."
function mass_matrix(C::Cav, q::Array{Float64,3})
    G = C.G; P = C.P; n = ncell(C); I = Int[]; Jc = Int[]; V = Float64[]; qv = reshape(q, NQ, n)
    add(r, c, v) = (push!(I, r); push!(Jc, c); push!(V, v))
    for c in 1:n
        b = NQ * (c - 1); vol = G.vol[c]; rho, u, v, a, k, w = qv[1, c], qv[2, c], qv[3, c], qv[4, c], qv[5, c], qv[6, c]
        rsat = P.rl * (1 - a) + P.rv * a
        add(b + 1, b + 1, vol); add(b + 2, b + 1, vol * u); add(b + 2, b + 2, vol * rho); add(b + 3, b + 1, vol * v); add(b + 3, b + 3, vol * rho)
        add(b + 4, b + 1, vol * massfrac(P, a)); add(b + 4, b + 4, vol * rho * P.rv * P.rl / (rsat * rsat))
        add(b + 5, b + 1, vol * k); add(b + 5, b + 5, vol * rho)
        (SA_ON[] && SA_OMEGA[] > 0) ? add(b + 6, b + 6, vol) : (add(b + 6, b + 1, vol * w); add(b + 6, b + 6, vol * rho))   # (saomega: see SA_OMEGA)
    end
    sparse(I, Jc, V, NQ * n, NQ * n)
end
"The conserved quantities of the time-accurate system, the cell volume included, as a vector in the unknowns' order: V (rho, rho u,
rho v, rho Y, rho k, rho omega). The mass matrix is its derivative."
function conserved(C::Cav, q::Array{Float64,3})
    G = C.G; P = C.P; n = ncell(C); qv = reshape(q, NQ, n); U = zeros(NQ * n)
    for c in 1:n
        b = NQ * (c - 1); m = G.vol[c] * qv[1, c]
        U[b+1] = m; U[b+2] = m * qv[2, c]; U[b+3] = m * qv[3, c]; U[b+4] = m * massfrac(P, qv[4, c]); U[b+5] = m * qv[5, c]
        U[b+6] = (SA_ON[] && SA_OMEGA[] > 0) ? G.vol[c] * qv[6, c] : m * qv[6, c]   # (saomega: see SA_OMEGA)
    end
    U
end

# ---- diagnostics ------------------------------------------------------------------------------------------------------------------
"""(W1.12 step 2, 11 Dec 2026) A wall key is set (wallp, wallv or wallt): every consumer of the wall's force or pressure then takes them
from the residual's own wall fluxes (wall_fluxes, wall_flux_jacobian) instead of the first-row cell's state. With no wall key nothing
calls them and every consumer keeps its cell-state formula, bit for bit."""
wall_keys() = WALL_P[] > 0 || WALL_V[] > 0 || WALL_T[] > 0
"""(see wall_keys) The wall faces' force on the body and pressure EXACTLY as the residual uses them: one residual evaluation, in which
wall_mom (the one code of the wall flux) stores each wall face's momentum flux and pressure. Returns (fx, fy, pw, sm, sx, sy), vectors over the
wall faces in wall order (the C mesh's foil faces NIW + 1 .. NIW + NIF of row 1; C+H: G.walls, the foil's first in their usual order,
then the base's): the force on the body -(p S - |S| tau.n), the pressure p of that flux, the face length |S| and the area vector S into the
cell (sx, sy; the pressure's part of the force is -p S, the rest is the friction's). Generic in the state's number type (Float64: the solver's
work arrays; Dn: those of the first thread; any other type: fresh ones). Requires a wall key."""
function wall_fluxes(C::Cav, q::Array{T,3}) where {T}
    wall_keys() || error("wall_fluxes: no wall key (wallp, wallv, wallt) is set; the consumers' cell-state formulas apply")
    G = C.G; W = T === Float64 ? C.wf : (T === Dn ? C.wd[1] : Work{T}(G))
    residual!(similar(q), q, W, G, C.P)
    nw = G.NH > 0 ? length(G.walls) : G.NIF
    Sx = G.NH > 0 ? [w[3] for w in G.walls] : [G.Sjx[i, 1] for i in G.NIW+1:G.NIW+G.NIF]; Sy = G.NH > 0 ? [w[4] for w in G.walls] : [G.Sjy[i, 1] for i in G.NIW+1:G.NIW+G.NIF]
    (fx=[-W.fw[1, k] for k in 1:nw], fy=[-W.fw[2, k] for k in 1:nw], pw=[W.fw[3, k] for k in 1:nw], sm=[hypot(Sx[k], Sy[k]) for k in 1:nw], sx=Sx, sy=Sy)
end
"""(see wall_keys) The cell number of each wall face's cell, in wall_fluxes' order."""
wall_face_cells(G::Geo) = G.NH > 0 ? [i + G.NI * (j - 1) for (i, j, _, _) in G.walls] : collect(G.NIW+1:G.NIW+G.NIF)
"""(W1.12 step 2 review) The keys of apply_options! that may enter the wall faces' fluxes at a fixed state: every key it reads but the
trips, the far-field vortex, the linear solves' settings and saomega (the time-accurate system only) (keep in step with apply_options!)."""
const WALL_OPTS = ("comp_bound", "laminar_x", "production", "upw_smooth", "upw_scalar", "shear_floor", "lsq_unit", "tconv", "tdiff", "cutfix",
    "bface", "wallp", "wallv", "wallt", "vlsq", "venkat_chord", "lim_smooth", "upw_sharm", "mo_smooth", "upw_harm", "upw_sdens", "mix_first",
    "rfloor", "muratio", "cond_cap", "nuclei", "src_smooth", "nutinf", "sst_band", "sst_guard", "source", "ss_chord", "ss_n0", "ss_dnuc", "turb",
    "kwlag", "sa_ntinf")
const CHECKED = Ref{Any}(nothing)
"""(see wall_keys) For a report tool that reads several saved states in one call and applies each one's options: an error unless the
wall keys now set are the state's own (an earlier state's keys stay set when this one's options do not name them). Silent, and no
change, when they agree (states without wall keys: all 0). (W1.12 step 2 review) Once a wall key is set in the call, the states' options
of WALL_OPTS must also agree (the keyed wall pressure reads them at the state, and an earlier state's stay set): an error otherwise."""
function check_wall_keys(S)
    kv = hasproperty(S, :args) ? saved_options(S) : Dict{String,String}()
    for (k, r) in (("wallp", WALL_P), ("wallv", WALL_V), ("wallt", WALL_T))
        parse(Int, get(kv, k, "0")) == r[] || error("$k is $(r[]) here but $(get(kv, k, "0")) in this state's options (an earlier state of this call set it): read states with different wall keys in separate calls")
    end
    o = Dict{String,String}(k => v for (k, v) in kv if k in WALL_OPTS)
    c = CHECKED[] === nothing ? (first=o, same=true, keyed=false) : CHECKED[]
    c = (first=c.first, same=c.same && o == c.first, keyed=c.keyed || wall_keys()); CHECKED[] = c
    if c.keyed && !c.same
        d = sort(unique(vcat([k for k in keys(o) if get(c.first, k, "") != o[k]], [k for k in keys(c.first) if !haskey(o, k)])))
        error("with a wall key set, the states of one call must share their operator options (cav_lin.jl WALL_OPTS); " *
              (isempty(d) ? "an earlier state of this call had other ones" : "this state differs from the call's first in: $(join(d, ", "))") * ". Read them in separate calls")
    end
end
const FOLLOWED = Ref{Any}(nothing)
"""(see wall_keys) For a report tool that reads saved states without applying their options: a state produced under a wall key has
its options applied (all of them: the residual whose wall fluxes the consumers then read is the state's own), and their lines are
returned; a state without one changes nothing (the tool's result is as before, bit for bit). Once a keyed state's options are set,
a state with other options is refused in the same call (they would be read under the first one's)."""
function follow_wall_keys!(S)
    kv = hasproperty(S, :args) ? saved_options(S) : Dict{String,String}()
    FOLLOWED[] === nothing || FOLLOWED[] == kv || error("this call has applied the options of a state produced under a wall key ($(FOLLOWED[])); read states with other options in a separate call")
    any(k -> parse(Int, get(kv, k, "0")) > 0, ("wallp", "wallv", "wallt")) || return String[]
    FOLLOWED[] = kv; apply_options!(kv)
end
"""(see wall_fluxes) The derivatives of the wall faces' force on the body and pressure with respect to the state: (fx, fy, pw), sparse
matrices (wall faces x unknowns m + NQ (cell - 1)), by dual numbers and the Jacobian's colouring: one residual per colour and unknown,
exact to round-off, the whole stencil of the reconstructed wall state included (gradient neighbours, limiter inputs, the second cell
of the one-sided difference, the wall neighbours of the tangential correction). A wall face's flux is part of its cell's residual row;
within that row's box (radius 2, and the cut's mirror) the colouring puts every colour on one cell at most (colour_plan), so each dual
derivative belongs to the one seeded cell whose `aff` holds the wall face's cell. Costs about one Jacobian."""
function wall_flux_jacobian(C::Cav, q::Array{Float64,3})
    wall_keys() || error("wall_flux_jacobian: no wall key (wallp, wallv, wallt) is set")
    G = C.G; n = ncell(C); plan = colour_plan(C); cw = wall_face_cells(G); nw = length(cw)
    tasks = [(c, m) for c in 1:plan.ncol for m in 1:NQ if !isempty(plan.cells[c])]
    nt = length(C.wd); parts = [(Int[], Int[], Float64[], Float64[], Float64[]) for _ in 1:nt]
    Threads.@threads for t in 1:nt
        W = C.wd[t]; I, Jc, Vx, Vy, Vp = parts[t]; qd = Dn.(q); Rd = zeros(Dn, NQ, G.NI, G.NJ); qv = reshape(qd, NQ, n); own = zeros(Int32, n)
        for id in t:nt:length(tasks)
            c, m = tasks[id]; cells = plan.cells[c]
            for pc in cells
                qv[m, pc] = Dn(qv[m, pc].v, 1.0)
                for qc in plan.aff[pc]; own[qc] = pc; end
            end
            residual!(Rd, qd, W, G, C.P)
            for k in 1:nw
                pc = own[cw[k]]; pc == 0 && continue
                dx = -W.fw[1, k].d; dy = -W.fw[2, k].d; dp = W.fw[3, k].d
                (dx == 0 && dy == 0 && dp == 0) && continue
                push!(I, k); push!(Jc, m + NQ * (pc - 1)); push!(Vx, dx); push!(Vy, dy); push!(Vp, dp)
            end
            for pc in cells
                qv[m, pc] = Dn(qv[m, pc].v, 0.0)
                for qc in plan.aff[pc]; own[qc] = 0; end
            end
        end
    end
    Ia = reduce(vcat, getindex.(parts, 1)); Ja = reduce(vcat, getindex.(parts, 2))   # (not I, Jc: an assignment here would make the threads share theirs)
    (fx=sparse(Ia, Ja, reduce(vcat, getindex.(parts, 3)), nw, NQ * n), fy=sparse(Ia, Ja, reduce(vcat, getindex.(parts, 4)), nw, NQ * n),
     pw=sparse(Ia, Ja, reduce(vcat, getindex.(parts, 5)), nw, NQ * n))
end
"Lift and drag coefficients (pressure and friction on the foil), and the vapour volume (integral of the void fraction)."
function loads(C::Cav, q::Array{Float64,3})
    G = C.G; P = C.P; fx = 0.0; fy = 0.0; vap = 0.0
    if wall_keys()                                                 # (see WALL_P, WALL_V, WALL_T) the residual's own wall fluxes (wall_fluxes)
        wf_ = wall_fluxes(C, q)
        for kw in eachindex(wf_.fx); fx += wf_.fx[kw]; fy += wf_.fy[kw]; end
    elseif G.NH > 0                                               # C+H (see ch_rows): every wall face, the foil's and the base's
        for (i, j, sx, sy) in G.walls
            sm = hypot(sx, sy); nx, ny = sx / sm, sy / sm; d1 = 0.5 * G.vol[i, j] / sm
            p, _ = eos(P, q[1, i, j], q[4, i, j]); g = q[1, i, j] * molnu(P, q[1, i, j], q[4, i, j], p) * sm / d1; un = q[2, i, j] * nx + q[3, i, j] * ny
            fx -= p * sx - g * (q[2, i, j] + un * nx / 3); fy -= p * sy - g * (q[3, i, j] + un * ny / 3)
        end
    end
    for i in ((G.NH > 0 || WALL_P[] > 0 || WALL_V[] > 0 || WALL_T[] > 0) ? (1:0) : (G.NIW+1:G.NIW+G.NIF))
        sx, sy = G.Sjx[i, 1], G.Sjy[i, 1]; sm = hypot(sx, sy); nx, ny = sx / sm, sy / sm; d1 = 0.5 * G.vol[i, 1] / sm
        p, _ = eos(P, q[1, i, 1], q[4, i, 1]); g = q[1, i, 1] * molnu(P, q[1, i, 1], q[4, i, 1], p) * sm / d1; un = q[2, i, 1] * nx + q[3, i, 1] * ny
        fx -= p * sx - g * (q[2, i, 1] + un * nx / 3); fy -= p * sy - g * (q[3, i, 1] + un * ny / 3)      # force on the body
    end
    for j in 1:G.NJ, i in 1:G.NI
        q[4, i, j] > 0 || continue
        p, _ = eos(P, q[1, i, j], q[4, i, j]); vap += void(P, p, q[4, i, j]) * G.vol[i, j]
    end
    ca, sa = cosd(P.alpha_deg), sind(P.alpha_deg)
    (cl=(-fx * sa + fy * ca) / P.qinf, cd=(fx * ca + fy * sa) / P.qinf, vapour=vap)
end
"Root-mean-square residual of each equation per unit volume."
function norms(C::Cav, R)
    n = ncell(C); [sqrt(sum(abs2, view(R, m, :, :) ./ C.G.vol) / n) for m in 1:NQ]
end
"""Where the residual of a state sits (a diagnostic, 26 Nov 2026): every equation's norm over its reference, and for the largest one
its `ncells` largest cells with their share of that norm squared, the signed residual per volume and the cell's state. Returns
the text (several lines)."""
function residual_report(C::Cav, q, ref; rows=1:NQ, ncells=4)
    G = C.G; P = C.P; R = residual(C, q); v = norms(C, R) ./ ref; rr = collect(rows); m = rr[argmax(v[rr])]
    w = abs2.(view(R, m, :, :) ./ G.vol); tot = sum(w); ord = sortperm(vec(w); rev=true)[1:ncells]
    s = @sprintf("where the residual sits: equation %d at %.2e (all equations: %s)", m, v[m], join([@sprintf("%.1e", x) for x in v], " "))
    for o in ord
        i, j = Tuple(CartesianIndices(w)[o]); p = eos(P, q[1, i, j], q[4, i, j])[1]
        s *= @sprintf("\n         cell (%d, %d) x %.4f: %.0f %% of it, %+.3e per volume; p/p_v %.3f, composition %.7f, density %.3e, u %.3f U, v %.3f U, k %.2e, omega %.2e", i, j, G.xc[i, j], 100 * w[i, j] / tot, R[m, i, j] / G.vol[i, j], p / P.pv, q[4, i, j], q[1, i, j], q[2, i, j] / P.U, q[3, i, j] / P.U, q[5, i, j], q[6, i, j])
    end
    s
end

# ---- a Krylov solve preconditioned by an earlier step's factorisation ---------------------------------------------------------------
"""Flexible GMRES for A x = b with the preconditioner applied as F \\ v (F: a factorisation of a nearby matrix, e.g. an earlier
Newton step's). Returns (x, iterations, converged); the residual tested is the true one, |b - A x| <= tol |b|. No restart:
at most `maxit` iterations, after which the caller factorises anew."""
function gmres_lu(A, b::Vector{Float64}, F; tol=1e-10, maxit=40)
    n = length(b); bn = norm(b); bn == 0 && return zeros(n), 0, true
    V = Vector{Vector{Float64}}(); Z = Vector{Vector{Float64}}(); push!(V, b ./ bn)
    H = zeros(maxit + 1, maxit); cs = zeros(maxit); sn = zeros(maxit); g = zeros(maxit + 1); g[1] = bn; k = 0; res = bn
    for j in 1:maxit
        z = F \ V[j]; push!(Z, z); w = A * z
        for i in 1:j; H[i, j] = dot(V[i], w); w .-= H[i, j] .* V[i]; end
        hn = norm(w); H[j+1, j] = hn; push!(V, hn > 0 ? w ./ hn : w)
        for i in 1:j-1; t = cs[i] * H[i, j] + sn[i] * H[i+1, j]; H[i+1, j] = -sn[i] * H[i, j] + cs[i] * H[i+1, j]; H[i, j] = t; end
        d = hypot(H[j, j], H[j+1, j]); cs[j] = H[j, j] / d; sn[j] = H[j+1, j] / d; H[j, j] = d; H[j+1, j] = 0.0
        g[j+1] = -sn[j] * g[j]; g[j] = cs[j] * g[j]; k = j; res = abs(g[j+1])
        (res <= tol * bn || !isfinite(res)) && break
    end
    isfinite(res) || return zeros(n), k, false
    y = UpperTriangular(H[1:k, 1:k]) \ g[1:k]; x = zeros(n)
    for i in 1:k; x .+= y[i] .* Z[i]; end
    # the recurrence's residual is the true one only in exact arithmetic: a preconditioner that amplifies (found 25 Nov 2026 with a
    # multigrid cycle whose smoother diverges: "converged to 1e-10" with a solution wrong by 3e-4) breaks it, so the true residual
    # decides, with a factor ten of slack for rounding
    x, k, res <= tol * bn && norm(b .- A * x) <= 10 * tol * bn
end

# ---- a kept factorisation as the preconditioner of Newton-Krylov steps (10 Dec 2026, cross-transfer item T1, stage 1) ----------------
"""Opt-in (run_case.jl key lsolve=reuse|reusemf [lseta=<eta>] [lsits=<n>] [lsatol=<tol>]; 10 Dec 2026, cross-transfer plan item T1, stage 1):
a factorisation is KEPT and preconditions right-preconditioned GMRES on the CURRENT step matrix over the following steps, until a
renewal: the steady march's steps, the time-accurate march's first solves, corrections (tcorr) and Newton iterations (tnewton), the
active set of abound, and the adjoint (cav_adjoint.jl `adjoints`, which takes the march's last factorisation, transposed). The
transonic optimiser's reused LU halved its time with an identical path (linear-solver ledger, section 9); the port's own lulag (24 Nov,
GMRES to 1e-10 and a fixed age) gave nothing, because a tight tolerance needs 10 to 30 iterations of a kept factorisation.
  - The system is row-scaled by the residual's own measure (row m of cell c over vol_c r0_m), so that GMRES's relative tolerance is
    one on the measure the march tests; the forcing term is eta = min(lseta, residual), at least LS_ETAMIN = 1e-7 (lseta 1e-3): a
    step's linear error then adds at most 1e-3 of the residual to the next one in the capped pseudo-time legs (whose steps contract
    by 0.9 to 0.99), and the residual squared near convergence, so the quadratic finish is kept (below 1e-7 the added part is at
    most 1e-7 of a residual already below 1e-7). The floor because the true residual of these systems cannot be computed below
    about 5e-9 of the right-hand side (rounding of |A| |x|: the direct solve itself stops there; T1 test, 10 Dec 2026).
  - Renewal: a new factorisation when GMRES misses eta within lsits iterations (50) or within the time the last factorisation cost
    (time-capped), and at the step after one whose GMRES cost exceeded the average cost per step since the factorisation (the
    optimal renewal rule for costs that grow with age; all times measured, so it follows the machine's load). The direct solve of
    the step matrix is the fallback, and every first step factorises.
  - reusemf: on the steps solved by GMRES no Jacobian is built: the products are exact directional derivatives (one dual residual,
    `directional`, with kwlag's lagged rows when the step takes them) plus the block-diagonal pseudo-time part; the Jacobian is built
    only when the step factorises (or a rare path needs the matrix: tkap, tabound). wdiag's turned diagonals then come from the
    k and omega rows' own diagonal entries (jac_diag, one dual residual per colour and row). reuse: the step matrix is assembled
    every step, only the factorisation is kept.
  - The factorisation is kept between calls of newton! (LS_KEEP: the optimiser's flow solves, run_case.jl's transition passes, the
    adjoint after a march), refused when its size does not fit the system (wetted / cavitating).
  - tkap's and tabound's own matrices (A + kappa |diag A|; the held-row matrix) keep their direct LU. Tried and withdrawn the same
    evening (T1 record, stage 1b, G6b): GMRES with the kept factors on A + kappa |diag A| missed 48 times in 15 real-water steps
    (1221 s spent in the misses before the LU anyway); the kappa term changes the matrix too much for the step's factors.
The converged state is the same (the residual and its test are untouched); the path differs at the level of eta. Default :direct:
newton! and adjoints unchanged, bitwise."""
const LSOLVE = Ref(:direct); const LS_ETA = Ref(1e-3); const LS_ITS = Ref(50); const LS_ATOL = Ref(1e-12); const LS_ETAMIN = 1e-7
mutable struct LSKeep
    F::Any                  # the kept factorisation, or nothing
    nr::Int                 # the size of the system it was made for
    tfac::Float64           # what it cost: the factorisation (with the Jacobian when only the factorisation needed it)
    cost::Float64           # the linear cost of the steps since it was made, its own included
    nuse::Int               # those steps
    renew::Bool             # factorise at the next solve (the renewal rule)
    nfac::Int; ngm::Int; nits::Int; nfail::Int; tf::Float64; tg::Float64; tw::Float64   # counts and times for the log: factorisations, GMRES solves, their iterations, failures, seconds in each, seconds in failed GMRES
end
LSKeep() = LSKeep(nothing, 0, 0.0, 0.0, 0, false, 0, 0, 0, 0, 0.0, 0.0, 0.0)
const LS_KEEP = Ref{Any}(nothing)
"The kept factorisation's record (made on first use)."
ls_keeper() = (LS_KEEP[] isa LSKeep || (LS_KEEP[] = LSKeep()); LS_KEEP[]::LSKeep)
ls_fits(K::LSKeep, nr::Int) = K.F !== nothing && K.nr == nr
"Factorise the step matrix and keep it (the old factors are released first); `textra`: time spent only for this (the Jacobian of a matrix-free step)."
function ls_factor!(K::LSKeep, Ar::SparseMatrixCSC{Float64,Int}, control, textra::Float64)
    K.F = nothing
    t = @elapsed F = direct_lu(Ar; control)
    K.F = F; K.nr = size(Ar, 1); K.tfac = t + textra; K.cost = K.tfac; K.nuse = 1; K.renew = false; K.nfac += 1; K.tf += t
    F
end
"Product with an assembled matrix."
struct LSMat{T}; A::T; end
(o::LSMat)(z::Vector{Float64}) = o.A * z
"""Matrix-free product with the step matrix J + D on the solved rows `keep` (empty: all rows): J z by one dual residual at q (the lagged
turbulence rows of kwlag when lag > 0), D the block-diagonal pseudo-time part (with kwdiag's and wdiag's diagonal additions)."""
struct LSMF
    C::Cav; q::Array{Float64,3}; lag::Int; keep::Vector{Int}; D::SparseMatrixCSC{Float64,Int}
end
function (o::LSMF)(z::Vector{Float64})
    full = isempty(o.keep) ? z : (w = zeros(length(o.q)); w[o.keep] = z; w)
    KW_LAG[] = o.lag
    jv = try
        directional(o.C, o.q, reshape(full, size(o.q)))
    finally
        KW_LAG[] = 0
    end
    v = vec(jv); (isempty(o.keep) ? v : v[o.keep]) .+ o.D * z
end
"abound's active set: the rows `rows` of the operator replaced by the identity."
struct LSHeld{T}; op::T; rows::Vector{Int}; end
(o::LSHeld)(z::Vector{Float64}) = (y = o.op(z); y[o.rows] .= z[o.rows]; y)
"""Right-preconditioned flexible GMRES (no restart) for op(x) = b, the residual measured with the row weights d: |d (b - op x)| <= tol |d b|.
Preconditioner: F \\ v, or transpose(F) \\ v (tr = true: the adjoint with a factorisation of the forward matrix). Stops after maxit
iterations or tmax seconds. Returns (x, iterations, converged); convergence is decided on the true residual."""
function ls_gmres(op, b::Vector{Float64}, F, d::Vector{Float64}; tol=1e-3, maxit=50, tmax=Inf, tr=false, aabs=nothing)
    t0 = time(); n = length(b); bs = d .* b; bn = norm(bs); bn == 0 && return zeros(n), 0, true
    V = Vector{Vector{Float64}}(); Z = Vector{Vector{Float64}}(); push!(V, bs ./ bn)
    H = zeros(maxit + 1, maxit); cs = zeros(maxit); sn = zeros(maxit); g = zeros(maxit + 1); g[1] = bn; k = 0; res = bn
    for j in 1:maxit
        u = V[j] ./ d; z = tr ? transpose(F) \ u : F \ u; push!(Z, z); w = d .* op(z)
        for i in 1:j; H[i, j] = dot(V[i], w); w .-= H[i, j] .* V[i]; end
        hn = norm(w); H[j+1, j] = hn; push!(V, hn > 0 ? w ./ hn : w)
        for i in 1:j-1; t = cs[i] * H[i, j] + sn[i] * H[i+1, j]; H[i+1, j] = -sn[i] * H[i, j] + cs[i] * H[i+1, j]; H[i, j] = t; end
        dd = hypot(H[j, j], H[j+1, j]); cs[j] = H[j, j] / dd; sn[j] = H[j+1, j] / dd; H[j, j] = dd; H[j+1, j] = 0.0
        g[j+1] = -sn[j] * g[j]; g[j] = cs[j] * g[j]; k = j; res = abs(g[j+1])
        (res <= tol * bn || !isfinite(res) || hn == 0 || time() - t0 > tmax) && break
    end
    isfinite(res) || return zeros(n), k, false
    y = UpperTriangular(H[1:k, 1:k]) \ g[1:k]; x = zeros(n)
    for i in 1:k; x .+= y[i] .* Z[i]; end
    # aabs (the adjoint: |A| assembled): the true residual is accepted down to its rounding floor, 1000 eps |d| |A| |x| (T1 test: at 1e-12 the
    # direct solve itself has a residual of 5e-9, while GMRES agrees with it to 7e-15)
    fl = aabs === nothing ? 0.0 : 1000 * eps() * norm(d .* (aabs * abs.(x)))
    x, k, res <= tol * bn && norm(d .* (b .- op(x))) <= max(2 * tol * bn, fl)
end
"""One linear solve of the march with the kept factorisation: GMRES to `eta` when the kept factors fit and no renewal is due; on a miss
(or with none) `nothing` (the caller factorises). Updates the renewal rule. Returns (x or nothing, text for the log)."""
function ls_try(K::LSKeep, op, b::Vector{Float64}, d::Vector{Float64}, eta::Float64, maxit::Int)
    ls_fits(K, length(b)) || return nothing, ""
    K.renew && return nothing, "; ls renewed"
    t = @elapsed ((x, its, ok) = ls_gmres(op, b, K.F, d; tol=eta, maxit, tmax=K.tfac))
    if ok
        avg = K.cost / K.nuse; K.cost += t; K.nuse += 1; K.renew = t > avg; K.ngm += 1; K.nits += its; K.tg += t
        return x, @sprintf("; ls gmres %d (%.1e)", its, eta)
    end
    K.nfail += 1; K.tw += t
    nothing, @sprintf("; ls gmres missed %.1e in %d (%.1f s)", eta, its, t)
end
"After a factorising step's own solve: its cost is the factorisation's (already counted)."
ls_note_factor(K::LSKeep) = @sprintf("; ls factorised (%.1f s)", K.tfac)
"""tcorr's further solves with the step's operator: GMRES with the kept factors to eta, their plain solve if it misses (a correction is kept
only when it lowers the step's own residual); `zr`: right-hand side rows set to zero first (abound's held rows)."""
ls_csolve(K::LSKeep, op, d::Vector{Float64}, eta::Float64, maxit::Int, zr::Vector{Int}=Int[]) = b -> begin
    b2 = isempty(zr) ? b : (c_ = copy(b); c_[zr] .= 0.0; c_)
    x, _, ok = ls_gmres(op, b2, K.F, d; tol=eta, maxit, tmax=K.tfac); ok ? x : K.F \ b2
end
"abound's step matrix: the vapour rows of the held cells replaced by the identity (newton!'s own construction)."
function ls_held_matrix(A::SparseMatrixCSC{Float64,Int}, isheld, n::Int)
    A2 = copy(A); rvA = rowvals(A2); nzA = nonzeros(A2)
    @inbounds for kk in eachindex(rvA)
        rwA = rvA[kk]; (rwA % NQ == 4 && isheld[(rwA - 1) ÷ NQ + 1]) && (nzA[kk] = 0.0)
    end
    for c in 1:n; isheld[c] && (A2[NQ * (c - 1) + 4, NQ * (c - 1) + 4] = 1.0); end
    A2
end
"Row weights of the residual's measure (norms over reference): row m of cell c weighs 1 / (vol_c r0_m)."
ls_weights(C::Cav, r0) = vec([1 / (C.G.vol[c] * (r0[m] > 0 ? r0[m] : 1.0)) for m in 1:NQ, c in 1:ncell(C)])
"""The own diagonal entries J[i, i] of the rows of the components `ms` (i = m + NQ (c - 1)) of the Jacobian (the lagged matrix with
lag > 0), by one dual residual per colour and component: a full vector with zeros elsewhere. For wdiag on matrix-free steps."""
function jac_diag(C::Cav, q::Array{Float64,3}; ms=(5, 6), lag::Int=0)
    G = C.G; n = ncell(C); plan = colour_plan(C); tasks = [(c, m) for c in 1:plan.ncol for m in ms if !isempty(plan.cells[c])]
    nt = length(C.wd); dg = zeros(NQ * n)
    KW_LAG[] = lag
    try
        Threads.@threads for t in 1:nt
            W = C.wd[t]; qd = Dn.(q); Rd = zeros(Dn, NQ, G.NI, G.NJ); qv = reshape(qd, NQ, n); Rv = reshape(Rd, NQ, n)
            for id in t:nt:length(tasks)
                c, m = tasks[id]; cells = plan.cells[c]
                for pc in cells; qv[m, pc] = Dn(qv[m, pc].v, 1.0); end
                residual!(Rd, qd, W, G, C.P)
                for pc in cells; dg[m + NQ * (pc - 1)] = Rv[m, pc].d; qv[m, pc] = Dn(qv[m, pc].v, 0.0); end
            end
        end
    finally
        KW_LAG[] = 0
    end
    dg
end

# ---- Newton with pseudo-transient continuation ----------------------------------------------------------------------------------
"""Solve R(q) = 0: (M / dtau + J) dq = -R with a local pseudo-time step dtau = cfl x (cell size / wave speed), the exact
Jacobian every step, a direct sparse solve; a trust region on the step, a per-cell limit on the change of k and omega, a in [0, 1].
The CFL number grows by `growth` up to `cflramp`, then follows the residual. Returns q and the history.
(lsolve = :reuse / :reusemf, opt-in since 10 Dec 2026: the steps' linear systems by GMRES preconditioned by a kept factorisation; see LSOLVE.)"""
function newton!(C::Cav, q::Array{Float64,3}; steps=100, cfl=5.0, growth=1.5, cflmax=1e6, tol=1e-10, ref=nothing, verbose=true, log=nothing, blowup=20.0, ceiling=Inf, vrelax=VORTEX[], cflmin=1e-3, cflramp=20.0, tlim=3.0, tupdate=:clamp, linesearch=false, trust=:rel, merit=:max, lustrategy=0, wet=false, timestep=:local, luordering=0, lureuse=false, onstep=nothing, lulag=0, lutol=1e-10, luits=40, tscale=1.0, tscheme=:euler, tcorr=0, series=nothing, tclock=nothing, tutol=Inf, floorstop=0, tnewton=0, wdiag=false, pupdate=false, plim=1.0, abound=false, lsraise=false, lsfree=0, stalltol=0.0, lsfail=0, tprec=0.0, cflfeed=false, sigtarget=NaN, sigstep=0.0, maxacc=0, pkeep=0.0, tdiag=false, tdamp=0, twdiag=false, tfree=false, tshort=false, pramp=nothing, tcell=0.0, tlocal=false, tabound=false, tfloor=1.0, tdump=nothing, prate=false, turel=0.0, tkap=0.0, kwdiag=0.0, kwtol=1e-4, kwlag=0, kwexact=1e-6, lsolve=LSOLVE[], lseta=LS_ETA[], lsits=LS_ITS[])
    G = C.G; P = C.P; n = ncell(C); VORTEX[] > 0 && (VORTEX_G[] = 0.5 * P.U * loads(C, q).cl)   # (see VORTEX)
    R = residual(C, q); r0 = ref === nothing ? norms(C, R) : ref; hist = Float64[]
    lam = [(hypot(G.Six[i, j], G.Siy[i, j]) + hypot(G.Six[i+1, j], G.Siy[i+1, j]) + hypot(G.Sjx[i, j], G.Sjy[i, j]) + hypot(G.Sjx[i, j+1], G.Sjy[i, j+1])) / 2 for i in 1:G.NI, j in 1:G.NJ]
    # wet (opt-in, 24 Nov 2026): the composition is held (a wetted flow: a = 0 everywhere, no vapour equation in the solve); five
    # unknowns a cell, and the vapour row leaves the measures of convergence. For wetted states and the wetted design work.
    rows = wet ? [1, 2, 3, 5, 6] : collect(1:NQ); keep = wet ? [k for k in 1:NQ*n if (k - 1) % NQ + 1 != 4] : Int[]
    rell(R3, qq) = begin                                           # tlocal's measure of a residual (see tlocal): the k and omega rows over each cell's own k and omega
        vl = norms(C, R3) ./ r0
        for ml in 5:6
            fl_ = ml == 5 ? P.kinf : P.winf; vl[ml] = sqrt(sum(abs2, view(R3, ml, :, :) ./ G.vol .* (fl_ ./ max.(view(qq, ml, :, :), fl_))) / n) / r0[ml]
        end
        maximum(vl[rows])
    end
    rel(R) = (v = norms(C, R) ./ r0; maximum(v[rows])); rel2(R) = (v = norms(C, R) ./ r0; sqrt(sum(abs2, v[rows]))); qv = reshape(q, NQ, n)
    rn = rel(R); t0 = time(); rmax = rn; BLAS.set_num_threads(4)
    lucontrol = SparseArrays.UMFPACK.get_umfpack_control(Float64, Int); lucontrol[6] = lustrategy
    # luordering (opt-in): UMFPACK's fill-reducing ordering, 0 its default (AMD here), 3 METIS (nested dissection: about half the work
    # of AMD on these matrices, lu_ordering.jl, at three times the symbolic time, which lureuse then pays once)
    luordering > 0 && (lucontrol[SparseArrays.UMFPACK.JL_UMFPACK_ORDERING] = luordering)
    lukeep = Ref{Any}(nothing); lukeep2 = Ref{Any}(nothing); luF = nothing; lupat = nothing; lucol = Int[]; lurow = Int[]; nsym = 0; lagF = nothing; lagage = 0; tphys = 0.0
    # lsolve (opt-in, 10 Dec 2026; see LSOLVE): the kept factorisation's record, matrix-free products or not, the solved system's size and its row weights
    lsolve in (:direct, :reuse, :reusemf) || error("lsolve must be direct, reuse or reusemf; got $lsolve")
    LK = lsolve === :direct ? nothing : ls_keeper(); lsmf = lsolve === :reusemf; nrs = wet ? length(keep) : NQ * n
    lsd = lsolve === :direct ? Float64[] : (wet ? ls_weights(C, r0)[keep] : ls_weights(C, r0)); lsc0 = LK === nothing ? (0, 0, 0, 0, 0.0, 0.0, 0.0) : (LK.nfac, LK.ngm, LK.nits, LK.nfail, LK.tf, LK.tg, LK.tw)
    Uprev = nothing; dtprev = 0.0                                # tscheme = :bdf2: the conserved state one step back and that step's length
    tclock === nothing || (tphys = tclock[])                       # tclock (opt-in: a Ref): the time at the start, and kept up to date for the caller's checkpoints
    freeleft = 0                                                   # lsfree: steps left without the line search (see the search's failure branch)
    nsusp = 0; stalled = false                                     # stalltol: the search's suspensions so far; the march ends on the second one below that residual
    lsfrac = 1.0                                                   # cflfeed: the fraction of the step the search kept (1 without a search)
    nlspoor = 0; lscrawl = false                                   # lsfail: the search's poor outcomes in a row (a failure, or a step shortened below a tenth); a suspension owed after a crawling step
    sigadv = true                                                  # sigstep: the cavitation number may move at the next step (after an accepted one)
    cfl0 = cfl; sig_acc = P.sigma; ru1 = 0.0; nn1 = 0              # prate: the nominal time step, the cavitation number of the last accepted state, the accepted step's own residual and Newton iterations
    nfloor = 0; nacc = 0                                           # floorstop: refusals in a row at the smallest step, and the accepted steps so far
    for it in 1:steps
        stalled && break
        # sigstep (opt-in, 26 Nov 2026; timestep = :global only): the cavitation number moves towards `sigtarget` by at most `sigstep` per
        # accepted time step, the state marching with it in physical time (the time step is held while it moves and grows by the
        # usual rule afterwards). Reason: in real water a step in the cavitation number cannot be started from a remapped state by
        # any march tried (the liquid beside the cavity is out of balance by more than the vapour pressure: rwu_0990, rwv_0990,
        # rwy_0970, and the local march's free steps upset the cavity's head: rww_0970a), while a state near its answer converges in
        # about twenty time steps (rwt_1009, rww_0990). Lowered a little per time step, as a tunnel lowers its pressure, the
        # cavity grows through states that are each near their answer.
        # prate (opt-in, 26 Nov 2026; with sigstep or pramp): the increment per time step is PROPORTIONAL to the time step (sigstep and the ramp's
        # step are those of the nominal time step, the cfl given), so that the parameter moves at a fixed rate in physical time; a refused
        # step is retried from the last accepted value with the cut time step and the increment cut with it; and while the parameter moves
        # the time step follows the effort of the last step (see the rule below; never above the nominal). Reason (rx3_0910, real water,
        # stopped at sigma 0.9255 after eight refusals at 0.02 chords; chain_dtscan.sh): the SAME step is taken at once at 0.005 and 0.001
        # chords and by no step of 0.02 to 0.5; and with a fixed increment per step every cut of the time step RAISED the rate at which the
        # cavitation number moved (0.01 per chord time at 0.05, 0.025 at 0.02) and left the perturbation of the step as large as before.
        if prate && sigstep > 0 && timestep == :global && isfinite(sigtarget) && sig_acc != sigtarget
            sinc = sigstep * min(1.0, cfl / cfl0); snew = sig_acc + clamp(sigtarget - sig_acc, -sinc, sinc); abs(snew - sigtarget) < 1e-12 && (snew = sigtarget)
            snew != P.sigma && (P.sigma = snew; derive!(P); R = residual(C, q); rn = rel(R))
            sigadv = false
        end
        if prate && pramp !== nothing && timestep == :global && pramp.pending()
            if pramp.try!(q, min(1.0, cfl / cfl0))                    # (true when the setting changed: back to the accepted value, then this step's fraction)
                hasproperty(pramp, :ref) && (r0 = pramp.ref()); R = residual(C, q); rn = rel(R)
            end
            sigadv = false
        end
        if sigadv && sigstep > 0 && timestep == :global && isfinite(sigtarget) && P.sigma != sigtarget
            P.sigma += clamp(sigtarget - P.sigma, -sigstep, sigstep); abs(P.sigma - sigtarget) < 1e-12 && (P.sigma = sigtarget)
            derive!(P); R = residual(C, q); rn = rel(R); sigadv = false
        end
        # pramp (opt-in, 26 Nov 2026; timestep = :global): a model setting moved a little per accepted time step, as sigstep moves the
        # cavitation number: pramp = (moving = () -> Bool, advance! = () -> nothing, note = () -> String); the time step is held and
        # the march does not end while it moves. For a setting that changes the discretisation smoothly (e.g. the first-order
        # zone, MIX_FIRST): every state on the way is near its own answer.
        if sigadv && pramp !== nothing && timestep == :global && pramp.moving()
            pramp.advance!(q); hasproperty(pramp, :ref) && (r0 = pramp.ref())     # (a ramp of the fluid remaps the state and has new reference norms)
            R = residual(C, q); rn = rel(R); sigadv = false
        end
        # floorstop = n (opt-in, 25 Nov 2026): the march stops after n refusals in a row at the smallest step, instead of spending the
        # remaining steps on the same refusal (u5_0842: fifty identical refusals at the floor, a factorisation each)
        if floorstop > 0
            nfloor = (it > 1 && length(hist) == nacc && cfl <= cflmin) ? nfloor + 1 : 0; nacc = length(hist)
            if nfloor >= floorstop
                line = @sprintf("%3d  stopped: %d refusals in a row at the smallest step", it, nfloor)
                verbose && (println(line); flush(stdout)); log === nothing || (println(log, line); flush(log))
                break
            end
        end
        cflused = cfl                                              # timestep = :global: this step's length in chord times (the log's time)
        klag = (kwlag > 0 && rn > kwexact) ? kwlag : 0                 # (kwlag: the lagged turbulence matrix while the residual is above kwexact; see KW_LAG)
        # (lsolve = :reusemf: no Jacobian on a step that the kept factorisation will try by GMRES; it is built below if the step factorises)
        lsJ = !(lsmf && ls_fits(LK, nrs) && !LK.renew)
        tJ = @elapsed (J = lsJ ? jacobian(C, q; lag=klag) : nothing); Mm = mass_matrix(C, q)
        dtinv = zeros(NQ * n)
        for c in 1:n
            # tprec = f (opt-in, 26 Nov 2026): the sound speed in a cell's pseudo-time step is cut at f free-stream speeds. Reason: the
            # step is cfl h / (|u| + c). In the stand-in liquid c is 5 U and in the mixture a fraction of U, so liquid and
            # mixture march at steps within a factor of a few of each other; in real water c is 50 U in the liquid, the liquid's
            # step is ten times shorter against the mixture's than it was, and at the CFL numbers at which the mixture is held
            # the liquid cannot give way to a cavity that grows (rwe_0990: pressure changes of several dynamic pressures in the
            # liquid cells beside the closure, every step refused). With f = 5 the two march as in the stand-in. Only the path
            # changes: a converged state has no pseudo-time term.
            _, c2 = eos(P, qv[1, c], qv[4, c]); sp = hypot(qv[2, c], qv[3, c]) + (tprec > 0 ? min(sqrt(c2), tprec * P.U) : sqrt(c2))
            dtinv[NQ*(c-1)+1:NQ*c] .= sp * lam[c] / (cfl * G.vol[c])
        end
        # timestep = :global (opt-in, 24 Nov 2026): one time step for every cell, `cfl` then being its length in chords over the
        # free-stream speed: the linearised implicit Euler march of the time-accurate system (the local step is not time-accurate)
        timestep == :global && fill!(dtinv, P.U / cfl)
        # lustrategy (24 Nov 2026): UMFPACK's strategy, 0 automatic (the default), 3 symmetric, 1 unsymmetric. A wetted state's matrix has
        # only 60 % of its entries paired across the diagonal (the vapour rows are empty off the composition) and the automatic choice
        # then takes the unsymmetric strategy, whose factorisation costs many times more (lu_strategy.jl)
        # tscheme = :bdf2 (opt-in, 25 Nov 2026; timestep = :global only): the second-order backward difference in time with a variable
        # step: V [ca (U^{n+1} - U^n) - cb (U^n - U^{n-1})] / dt + R(q^{n+1}) = 0 with ca = (1 + 2r) / (1 + r), cb = r^2 / (1 + r), r the
        # ratio of this step to the last one; linearised about q^n: (ca M / dt + J) dq = -R + cb V (U^n - U^{n-1}) / dt. A run's first
        # step (no earlier state) is implicit Euler (ca = 1, cb = 0), as is every step of the default scheme.
        tacc = timestep == :global && (tscheme == :bdf2 || tcorr > 0); Ucur = tacc ? conserved(C, q) : Float64[]
        bdf = tacc && tscheme == :bdf2 && Uprev !== nothing; rr = bdf ? cfl / dtprev : 0.0
        ca = bdf ? (1 + 2 * rr) / (1 + rr) : 1.0; cb = bdf ? rr * rr / (1 + rr) : 0.0
        A = J === nothing ? nothing : bdf ? J + ca * Diagonal(dtinv) * Mm : J + Diagonal(dtinv) * Mm; lin = ""
        # kwdiag = c (opt-in, 27 Nov 2026, from the transonic solver's k-omega step, src/compressible/cmesh_steady_newton_sst_ka.jl: destruction and
        # negative sources on the diagonal, production lagged, so that k and omega stay positive): while the steady residual is above kwtol the
        # k and omega rows of the step's matrix get c omega (V rho) more on their diagonal: a local time step of the turbulence equations no longer
        # than 1 / (c omega). With c >= 0.9 it covers the production's destabilising derivative under the cap (dP_k / dk = P_k / k <= 10 beta* omega).
        # Only the matrix changes, never the residual: the converged state is the same. Reason (the battery of 27 Nov): k up to 2.7 U^2 and omega
        # collapsing in far-wake cells; the exact Jacobian of the coupled system keeps the sources' destabilising derivatives (study of the
        # transonic solver, 27 Nov).
        kwvec = (kwdiag > 0 && rn > kwtol) ? begin
            kv_ = zeros(NQ * n); qv_ = reshape(q, NQ, n); md_ = diag(Mm)
            for c_ in 1:n, m_ in 5:6; kv_[NQ * (c_ - 1) + m_] = kwdiag * qv_[6, c_] * md_[NQ * (c_ - 1) + m_]; end
            kv_
        end : nothing
        (kwvec === nothing || A === nothing) || (A = A + Diagonal(kwvec))
        # wdiag (opt-in, 25 Nov 2026): where the own diagonal entry of a cell's k or omega equation is negative in this step's matrix its
        # sign is turned (for the step only: the residual, and the Jacobian the adjoint and the stability analysis use, are untouched).
        # Reason: the omega equation of a cell is a curve in the cell's own omega that falls before it rises (the limited production,
        # gamma min(S^2, 2.9 omega max(0.31 omega, S F2)), grows with omega on its limited branch). On the falling side the exact
        # Newton step moves omega AWAY from the root (down, while the residual asks for more), the logarithmic update cuts it by its
        # limit step after step, and the residual never falls (m3c5_093: four closure cells with a negative entry, omega 3e-33 to 0.25
        # against a free stream of 5.9; rw_2: two; none in the converged m3c5_097: wdiag_check.jl). With the sign turned the step
        # goes towards the root; a converged state has no such entry, so the last steps are the exact Newton steps.
        wnote = ""; lswfix = nothing
        if wdiag && A !== nothing
            nfix = 0
            for c in 1:n, m in 5:6
                rw = NQ * (c - 1) + m; dw = A[rw, rw]
                dw < 0 && (A[rw, rw] = -dw; nfix += 1)
            end
            nfix > 0 && (wnote = @sprintf("; %d turbulence diagonals turned", nfix))
        elseif wdiag                                               # (lsolve = :reusemf without the matrix: the same turning, from the rows' own diagonal entries)
            nfix = 0; jd_ = jac_diag(C, q; lag=klag); md_ = diag(Mm); lswfix = zeros(NQ * n)
            for c in 1:n, m in 5:6
                rw = NQ * (c - 1) + m; dw = jd_[rw] + (bdf ? ca : 1.0) * dtinv[rw] * md_[rw] + (kwvec === nothing ? 0.0 : kwvec[rw])
                dw < 0 && (lswfix[rw] = -2 * dw; nfix += 1)
            end
            nfix > 0 && (wnote = @sprintf("; %d turbulence diagonals turned", nfix))
        end
        rhs = bdf ? -vec(R) .+ (cb * P.U / cfl) .* (Ucur .- Uprev) : -vec(R); csolve = nothing   # csolve: a further solve with this step's matrix (tcorr)
        # lsolve (matrix-free steps): the step matrix's block-diagonal part, pseudo-time with kwdiag's and wdiag's additions (J + lsD is the step matrix)
        lsD = A === nothing ? begin
            Dx_ = (bdf ? ca : 1.0) * Diagonal(dtinv) * Mm; kwvec === nothing || (Dx_ = Dx_ + Diagonal(kwvec)); lswfix === nothing || (Dx_ = Dx_ + Diagonal(lswfix)); Dx_
        end : nothing
        dq = if lsolve !== :direct
            # lsolve (opt-in, 10 Dec 2026; see LSOLVE): GMRES on this step's matrix (assembled, or matrix-free on reusemf's steps without a
            # Jacobian), preconditioned by the kept factorisation, to the forcing term eta = min(lseta, residual); the step factorises its
            # own matrix (and keeps the factors) when none fit, a renewal is due or GMRES misses
            br = wet ? rhs[keep] : rhs; lseta_k = clamp(rn, LS_ETAMIN, lseta)
            lsop = A === nothing ? LSMF(C, q, klag, keep, wet ? lsD[keep, keep] : lsD) : LSMat(wet ? A[keep, keep] : A)
            xs_, lin = ls_try(LK, lsop, br, lsd, lseta_k, lsits)
            if xs_ === nothing
                if A === nothing                                   # a matrix-free step that has to factorise: its matrix
                    tJ = @elapsed (J = jacobian(C, q; lag=klag)); A = J + lsD
                end
                Ar = wet ? A[keep, keep] : A
                xs_ = ls_factor!(LK, Ar, lucontrol, lsmf ? tJ : 0.0) \ br; lin *= ls_note_factor(LK); lsop = LSMat(Ar)
            end
            wet || (csolve = ls_csolve(LK, lsop, lsd, lseta_k, lsits))
            wet ? (x = zeros(NQ * n); x[keep] = xs_; reshape(x, NQ, G.NI, G.NJ)) : reshape(xs_, NQ, G.NI, G.NJ)
        elseif lulag > 0
            # lulag (opt-in, 24 Nov 2026): the factorisation is kept for up to `lulag` further steps and preconditions a Krylov solve
            # (flexible GMRES, the true residual to `lutol` of the right-hand side) of each of them; a new factorisation when the
            # old one is `lulag` steps old or when GMRES does not get there in `luits` iterations. The step is the Newton step to
            # `lutol`; the cost of a step falls from a factorisation to a few tens of triangular solves.
            Ar = wet ? A[keep, keep] : A; br = wet ? rhs[keep] : rhs; xs_ = nothing
            if lagF !== nothing && lagage < lulag
                xg, nit, okg = gmres_lu(Ar, br, lagF; tol=lutol, maxit=luits)
                okg ? (xs_ = xg; lagage += 1; lin = @sprintf("; gmres %d", nit)) : (lin = @sprintf("; gmres failed after %d, factorised", nit))
            end
            if xs_ === nothing
                lagF = lu(Ar; control=lucontrol); lagage = 0; xs_ = lagF \ br; lin == "" && (lin = "; factorised")
            end
            wet || (csolve = b -> ((xg, _, okg) = gmres_lu(Ar, b, lagF; tol=lutol, maxit=luits); okg ? xg : lagF \ b))
            wet ? (x = zeros(NQ * n); x[keep] = xs_; reshape(x, NQ, G.NI, G.NJ)) : reshape(xs_, NQ, G.NI, G.NJ)
        elseif lureuse
            # lureuse (opt-in, 24 Nov 2026): the symbolic factorisation (the ordering) is kept from step to step. The matrix is padded with
            # stored zeros to the union of every pattern met so far; when that union has not grown, only the numeric factorisation runs.
            Ar = wet ? A[keep, keep] : A; ri, ci, vi = findnz(Ar)
            lupat === nothing || (Ar = sparse(vcat(ri, lupat[1]), vcat(ci, lupat[2]), vcat(vi, zeros(length(lupat[1]))), size(Ar)...))
            if luF !== nothing && Ar.colptr == lucol && Ar.rowval == lurow
                lu!(luF, Ar)
            else
                luF = lu(Ar; control=lucontrol); lucol = copy(Ar.colptr); lurow = copy(Ar.rowval); r2, c2, _ = findnz(Ar); lupat = (r2, c2); nsym += 1
            end
            xs_ = luF \ (wet ? rhs[keep] : rhs)
            wet ? (x = zeros(NQ * n); x[keep] = xs_; reshape(x, NQ, G.NI, G.NJ)) : reshape(xs_, NQ, G.NI, G.NJ)
        elseif wet
            x = zeros(NQ * n); x[keep] = direct_lu(A[keep, keep]; control=lucontrol, keep=lukeep) \ rhs[keep]; reshape(x, NQ, G.NI, G.NJ)
        else
            Fd = direct_lu(A; control=lucontrol, keep=lukeep); csolve = b -> Fd \ b; reshape(Fd \ rhs, NQ, G.NI, G.NJ)
        end
        # abound (opt-in, 25 Nov 2026): an active set for the composition's bounds. The residual takes the composition of a face's two
        # sides cut to [0, 1], so it is flat for a composition above 1 (or below 0), while the Jacobian at a cell that sits exactly
        # on a bound is the inner side's slope (kink_a check, rwm_05: the outer side's is zero). A step that asks such a cell for a
        # composition beyond its bound is cut there by the update, and the rest of the step, solved with the inner slope, no
        # longer fits the residual: rwm_05 (liquid Mach 0.084, ratio 400) sat for 150 steps at 1.4e-2 with one wall cell at the
        # cavity's head at exactly 1, asking for 1.00012 at every step (newton_probe.jl: the residual did not fall along the step
        # even for 1e-4 of it; with that cell's composition held it fell linearly, to 0.03 at the full step). With abound every
        # cell whose full step would leave [0, 1] (by more than 1e-12) is put exactly ON the bound by the step: its vapour row is
        # replaced by "composition change = bound - composition" (no change for a cell already there) and the step is solved
        # again, up to three rounds for cells that join: the rest of the step then fits where the composition really lands.
        # (First form, the same day: only cells already on a bound were held. rwm_05b: the cell left the bound at the first,
        # small pseudo-time step, was cut back onto it from inside by a later one, and the residual wandered as before.) The
        # residual, its norm and the convergence criterion are untouched: such a cell's vapour equation still has to be met.
        anote = ""
        if abound && !wet
            isheld = falses(n); nheld = 0; atarget = zeros(n)
            for around in 1:3
                dvA = reshape(dq, NQ, n); nadd = 0
                for c in 1:n
                    isheld[c] && continue
                    qv[4, c] + dvA[4, c] > 1 + 1e-12 && (isheld[c] = true; atarget[c] = 1 - qv[4, c]; nadd += 1)
                    qv[4, c] + dvA[4, c] < -1e-12 && (isheld[c] = true; atarget[c] = -qv[4, c]; nadd += 1)
                end
                nadd == 0 && break
                if lsolve !== :direct
                    # (lsolve: GMRES on the step's operator with the held rows replaced by the identity, the kept factors as the preconditioner;
                    # the held matrix is factorised, and kept, when it misses)
                    nheld += nadd; rhsL = copy(rhs); hrowsL = [NQ * (c - 1) + 4 for c in 1:n if isheld[c]]
                    for c in 1:n; isheld[c] && (rhsL[NQ * (c - 1) + 4] = atarget[c]); end
                    hopL = LSHeld(lsop, hrowsL); xL, lnL = ls_try(LK, hopL, rhsL, lsd, lseta_k, lsits)
                    if xL === nothing
                        A === nothing && (tJ = @elapsed (J = jacobian(C, q; lag=klag)); A = J + lsD)
                        A2L = ls_held_matrix(A, isheld, n); xL = ls_factor!(LK, A2L, lucontrol, lsmf ? tJ : 0.0) \ rhsL; lnL *= ls_note_factor(LK); hopL = LSMat(A2L)
                    end
                    dq = reshape(xL, NQ, G.NI, G.NJ); lin *= lnL; csolve = ls_csolve(LK, hopL, lsd, lseta_k, lsits, hrowsL)
                    continue
                end
                nheld += nadd; A2 = copy(A); rvA = rowvals(A2); nzA = nonzeros(A2)
                @inbounds for kk in eachindex(rvA)
                    local rwA = rvA[kk]; (rwA % NQ == 4 && isheld[(rwA - 1) ÷ NQ + 1]) && (nzA[kk] = 0.0)
                end
                rhs2 = copy(rhs)
                for c in 1:n
                    isheld[c] && (A2[NQ * (c - 1) + 4, NQ * (c - 1) + 4] = 1.0; rhs2[NQ * (c - 1) + 4] = atarget[c])
                end
                local FA = direct_lu(A2; control=lucontrol); dq = reshape(FA \ rhs2, NQ, G.NI, G.NJ)
                local hrows = [NQ * (c - 1) + 4 for c in 1:n if isheld[c]]
                csolve = b -> (b2 = copy(b); b2[hrows] .= 0.0; FA \ b2)
            end
            nheld > 0 && (anote = @sprintf("; composition put on its bound in %d cells", nheld))
        end
        # (trust = :mix, opt-in, 24 Nov 2026: the density may fall by half and rise by 20 % of max(rho, 0.2 rho_l); the relative 20 %
        # of the default allows a vapour cell of density 0.03 a change of 0.006, which cuts or refuses every step that moves a closure)
    # trust region: one factor for the whole step, so that nowhere the density changes by more than 20 %, the velocity by
        # more than the free-stream speed or the composition by more than 0.3; a step that would be cut below a quarter is
        # refused (the CFL number is cut instead). k and omega are floored cell by cell at a fifth of their value; the
        # composition is kept in [0, 1].
        s = 1.0; dv = reshape(dq, NQ, n); cwhy = 0; ccell = 0          # the binding limit (1 density, 2 velocity, 3 composition) and its cell: for the log only
        # pupdate (opt-in, 25 Nov 2026): the step is applied in pressure and composition instead of density and composition: each
        # cell's pressure moves by its linearised change dp = p_rho drho + p_a da, the composition by da, and the density is the
        # equation of state's at the new pair (Newton's method in the variables p and a: the same linear system, another path).
        # Reason: the equation of state has a corner where the mixture becomes liquid, and the stiffer the liquid the sharper it
        # is; a density step taken on the soft side of the corner and applied through the stiff side puts a closure cell at a
        # density above the liquid's (rw_2: 1.016, a pressure of three dynamic pressures in one cell), and the legs towards real
        # water never settle (rw_2, rw_2b, rww_2). With pupdate the density limit of the trust region is replaced by a limit on
        # the pressure's change, plim dynamic pressures a step (default 1). Not for wetted solves (no composition there).
        pder = (pupdate && !wet) ? [(eos(P, Dn(qv[1, c], 1.0), Dn(qv[4, c], 0.0))[1].d, eos(P, Dn(qv[1, c], 0.0), Dn(qv[4, c], 1.0))[1].d) for c in 1:n] : nothing
        lname = (pder === nothing ? "density" : "pressure", "velocity", "composition")
        for c in 1:n
            s1 = (trust == :mix ? (dv[1, c] < 0 ? 0.5 * qv[1, c] : 0.2 * max(qv[1, c], 0.2 * P.rl)) : 0.2 * qv[1, c]) / max(abs(dv[1, c]), 1e-300)
            s2 = P.U / max(hypot(dv[2, c], dv[3, c]), 1e-300); s3 = 0.3 / max(abs(dv[4, c]), 1e-300)
            if tscale != 1.0                                       # tscale (opt-in): the three limits widened (a falling density never by more than 0.9 of itself)
                s1 = (trust == :mix ? (dv[1, c] < 0 ? min(0.5 * tscale, 0.9) * qv[1, c] : 0.2 * tscale * max(qv[1, c], 0.2 * P.rl)) : (dv[1, c] < 0 ? min(0.2 * tscale, 0.9) : 0.2 * tscale) * qv[1, c]) / max(abs(dv[1, c]), 1e-300)
                s2 *= tscale; s3 *= tscale
            end
            pder === nothing || (s1 = plim * tscale * P.qinf / max(abs(pder[c][1] * dv[1, c] + pder[c][2] * dv[4, c]), 1e-300))
            sc = min(s1, s2, s3); sc < s && (s = sc; cwhy = sc == s1 ? 1 : (sc == s2 ? 2 : 3); ccell = c)
        end
        why = cwhy == 0 ? "" : @sprintf("; limit: %s at cell (%d, %d)", lname[cwhy], (ccell - 1) % G.NI + 1, (ccell - 1) ÷ G.NI + 1)
        # trust = :cell (opt-in, 24 Nov 2026): the limits are applied cell by cell (each cell's own update is shortened to its
        # limits) instead of one factor for the whole step: the few cells of a cavity's closure no longer cut the step of the
        # whole field. The step is then not a multiple of the Newton step; the line search (if on) scales it as a whole.
        if trust == :cell && s < 1
            nlim = 0
            for c in 1:n
                sc = min(1.0, 0.2 * qv[1, c] / max(abs(dv[1, c]), 1e-300), P.U / max(hypot(dv[2, c], dv[3, c]), 1e-300), 0.3 / max(abs(dv[4, c]), 1e-300))
                sc < 1 && (nlim += 1; for m in 1:NQ; dv[m, c] *= sc; end)
            end
            why = @sprintf("; %d cells limited, the strongest to %.3f (%s at cell (%d, %d))", nlim, s, ("density", "velocity", "composition")[cwhy], (ccell - 1) % G.NI + 1, (ccell - 1) ÷ G.NI + 1)
            s = 1.0; celltrust = true
        else
            celltrust = false
        end
        if s < 0.25
            cfl = max(cfl / 3, cflmin); line = @sprintf("%3d  refused (step factor %.3f%s), cfl -> %.3g", it, s, why, cfl)
            verbose && (println(line); flush(stdout)); log === nothing || (println(log, line); flush(log))
            continue
        end
        # k and omega: cell by cell, no more than a factor `tlim` up or down in one step (probe of 22 Nov: the full step asked
        # for 500 times k in far-wake cells at the free-stream level, and the next residual was 1e9 times larger).
        # tupdate = :clamp (the first form): the linear update cut at that factor. It ratchets: where the step asks for a
        # large decrease step after step, omega fell by exact factors of three to 1/250 of its neighbours' (section 3).
        # tupdate = :log (23 Nov): the multiplicative update q exp(sf dq / q), the update of Newton's method in ln k and
        # ln omega (the same linear system), positive for any step; its exponent is kept within +-ln(tlim).
        # linesearch: the step factor is halved, up to four times, until the residual falls; if it never does the step
        # is refused and the CFL number cut. For restarts from a developed flow, not for the impulsive start.
        stepfrom(q0, d, sf) = begin                              # the state q0 moved by sf d, with the limits above
            y = q0 .+ sf .* d
            @views y[4, :, :] .= clamp.(y[4, :, :], 0.0, 1.0)
            if pupdate && !wet                                       # the density from the moved pressure and the new composition (see pupdate above)
                @inbounds for j in axes(y, 3), i in axes(y, 2)
                    # (names of their own: a closure's assignment to r0 would overwrite newton!'s reference norms of that name)
                    local pu_r = q0[1, i, j]; local pu_a = q0[4, i, j]; local pu_p = eos(P, pu_r, pu_a)[1]
                    local pu_d = eos(P, Dn(pu_r, 1.0), Dn(pu_a, 0.0))[1].d * d[1, i, j] + eos(P, Dn(pu_r, 0.0), Dn(pu_a, 1.0))[1].d * d[4, i, j]
                    # pkeep = f (opt-in, 26 Nov 2026; with pupdate): a cell's pressure does not fall in one step below f times its own, or f
                    # times the vapour pressure if it was above that; without it a cell whose linearised pressure goes below zero is put
                    # AT the guard's floor, 0.6 psm = 0.03 p_v. Reason: every broken real-water march has one to thirteen cells of
                    # liquid (composition 0.004 to 0.4) at exactly that floor with their density fallen to 0.17 to 0.7 of the liquid's,
                    # and no converged real-water state has a cell below 0.22 p_v (scratch lowp.jl, ledger 26 Nov): with the vapour
                    # pressure at 1 % of the dynamic pressure an ordinary step asks liquid beside the cavity for less than no
                    # pressure, and the floor then empties the cell.
                    local pu_floor = pkeep > 0 ? max(pkeep * min(pu_p, P.pv), 0.6 * P.psm) : 0.6 * P.psm
                    y[1, i, j] = rho_of(P, max(pu_p + sf * pu_d, pu_floor), y[4, i, j])
                end
            end
            if tupdate == :log
                for m in 5:6; @views y[m, :, :] .= q0[m, :, :] .* exp.(clamp.(sf .* d[m, :, :] ./ q0[m, :, :], -Base.log(tlim), Base.log(tlim))); end
            else
                @views y[5, :, :] .= clamp.(y[5, :, :], q0[5, :, :] ./ tlim, q0[5, :, :] .* tlim); @views y[6, :, :] .= clamp.(y[6, :, :], q0[6, :, :] ./ tlim, q0[6, :, :] .* tlim)
            end
            y
        end
        update(sf) = stepfrom(q, dq, sf)
        qn = update(s); Rn = residual(C, qn); rnn = rel(Rn); grew = false; lsfrac = 1.0
        if linesearch && freeleft == 0 && merit == :l2
            # merit = :l2 (opt-in, 24 Nov 2026): the measure of the search is the root sum of squares of the six relative norms, a
            # function the Newton direction descends (the largest of the six, the default's, need not fall along it: the
            # search of c_t104_ls found no decrease down to a factor 0.06); sufficient decrease, up to eight halvings
            m0 = rel2(R); mn = rel2(Rn); sf = s; halv = 0
            while !(isfinite(mn) && mn < (1 - 1e-4 * sf) * m0) && halv < 8
                sf /= 2; halv += 1; qn = update(sf); Rn = residual(C, qn); rnn = rel(Rn); mn = rel2(Rn)
            end
            if !(isfinite(mn) && mn < (1 - 1e-4 * sf) * m0)
                # lsraise (opt-in, 25 Nov 2026): a search that finds no decrease RAISES the CFL number (times 30, up to cflmax) instead of
                # cutting it; at cflmax it is cut as before. Reason (rwm_05c, stuck at 4.9e-8): with the pseudo-time term the step
                # carries an error of k downstream instead of removing it, the summed measure rises along it at every length (at a
                # CFL number of 6,000 as at 0.001), while the Newton step proper does descend (2.2e-8 at the full step): cutting
                # the CFL number moves away from the one direction that works. Local time steps only.
                # cflfeed (opt-in, 26 Nov 2026): the CFL number follows the search, as a trust region's radius follows its steps: a step the
                # search had to shorten below a half lowers it (times twice the fraction kept, not below a tenth), a shortened step no
                # longer raises it, a failed search divides it by ten instead of raising it (lsraise is then off), and the search is
                # suspended (lsfree) only through lsfail. Reason (rwf_1009, real water, hovering at 1e-4 to 2e-4 for fifty steps): the
                # cavity's end can shift within a cell at almost no cost in the residual, so the Newton step proper is long along that
                # shift and the residual curves away after 1 to 3 % of it (newton_probe.jl on rwg_1009); at CFL numbers of 100 to 600
                # the full step lowers the residual every time (the free steps), at 1e4 to 1e5 the search keeps 0.01 to 0.1 of it,
                # and the rules so far raise the CFL number in exactly that case.
                lsup = lsraise && !cflfeed && timestep != :global && isfinite(mn) && cfl < cflmax
                # lsfree = n (opt-in, 25 Nov 2026): when the search fails with nothing left to raise (at cflmax, or without lsraise), it is
                # SUSPENDED for the next n accepted steps, which are taken by the plain rule (refused only on a blow-up) from a CFL
                # number a thousand times lower (not below 100). Reason (rwp_11, liquid Mach 0.03, ratio 2200, stuck at 4.3e-4): the
                # cavity's closure has to advance by one column; along the Newton step the residual is 7 to 12 times higher at a
                # tenth of it and 50 to 1,100 times at the full step (newton_probe.jl), the same barrier between two places of a
                # one-cell front that the narrow zone's rear face has (b_90750): a rule that demands a falling residual cannot
                # cross it, the plain rule can. The search resumes afterwards and clears what the free steps stirred up.
                # lsfail = m (opt-in, 26 Nov 2026; needs lsfree): the search is also suspended after m poor outcomes IN A ROW, a poor outcome
                # being a failure or an accepted step shortened below a tenth, whatever the CFL number. Reason (rwc_0990: real water,
                # a step in the cavitation number, the cavity has to GROW by a column or two): the search accepts steps of 0.06 to 0.008
                # of the Newton step that lower the measure in the fourth digit (1.16e-2 for nine steps), and when it fails the CFL
                # raise and the trust region's refusals take turns (1e6, 3e5, 1e5, 1e6 ...), so "nothing left to raise" never comes
                # and the suspension that lets a one-cell front cross to its next place never starts.
                nlspoor += 1
                if (cflfeed ? (lsfail > 0 && nlspoor >= lsfail) : (!lsup || (lsfail > 0 && nlspoor >= lsfail))) && lsfree > 0 && timestep != :global && isfinite(mn)
                    nlspoor = 0
                    # stalltol = t (opt-in, 25 Nov 2026): the march ends when the search has to be suspended for the second time with the
                    # residual below t: a leg of a continuation that hovers at 2e-5 to 4e-5 with steady loads (rwp_11f: the one-cell
                    # closure front between two columns) would otherwise spend its remaining steps there. The state is NOT converged
                    # to `tol` and the log says so.
                    nsusp += 1
                    if stalltol > 0 && nsusp >= 2 && rn < stalltol
                        line = @sprintf("%3d  stopped: the search fails for the %d. time with the residual at %.2e, below the loose tolerance %.1e (not converged to %.1e)", it, nsusp, rn, stalltol, tol)
                        verbose && (println(line); flush(stdout)); log === nothing || (println(log, line); flush(log))
                        stalled = true; continue
                    end
                    cfl = max(cfl / 1000, 100.0); freeleft = lsfree
                    line = @sprintf("%3d  refused (no decrease of the summed measure down to step factor %.4f: %.3e -> %.3e): the search is suspended for %d steps, cfl -> %.3g", it, sf, m0, mn, lsfree, cfl)
                    verbose && (println(line); flush(stdout)); log === nothing || (println(log, line); flush(log))
                    continue
                end
                cfl = lsup ? min(30 * cfl, cflmax) : max(cfl / (cflfeed ? 10 : 4), cflmin); line = @sprintf("%3d  refused (no decrease of the summed measure down to step factor %.4f: %.3e -> %.3e), cfl %s-> %.3g", it, sf, m0, mn, lsup ? "raised " : "", cfl)
                verbose && (println(line); flush(stdout)); log === nothing || (println(log, line); flush(log))
                continue
            end
            lsfrac = sf / s; nlspoor = sf < 0.1 * s ? nlspoor + 1 : 0; lscrawl = lsfail > 0 && lsfree > 0 && nlspoor >= lsfail && timestep != :global   # lsfail: a crawling search (see the failure branch)
            sf < s && (why = @sprintf("; line search %.3f of the step", sf / s)); grew = rnn < rn; s = sf
        elseif linesearch && freeleft == 0
            sf = s; halv = 0
            while !(isfinite(rnn) && rnn < rn) && halv < 4
                sf /= 2; halv += 1; qn = update(sf); Rn = residual(C, qn); rnn = rel(Rn)
            end
            if !(isfinite(rnn) && rnn < rn)
                cfl = max(cfl / 4, cflmin); line = @sprintf("%3d  refused (no decrease down to step factor %.3f: %.2e -> %.2e), cfl -> %.3g", it, sf, rn, rnn, cfl)
                verbose && (println(line); flush(stdout)); log === nothing || (println(log, line); flush(log))
                continue
            end
            s = sf
        end
        # From an impulsive start the residual rises while the flow develops: a step is refused only when it blows up
        # (not finite, or above `blowup` times the largest residual met so far); the CFL number grows after every accepted
        # step and is cut by four after a refused one.
        # (with tlocal the guard takes tlocal's measure: rwy_0910, started from a converged state, was refused eight times for a steady residual
        # going from 5.6e-4 to 3.0e-2, which is the omega of the vapour wall cells counted against the free stream)
        rmax = max(rmax, tlocal ? rell(R, q) : rn)
        # (26 Nov 2026, rx2_0910: with iterated time steps, tutol finite, the guard is left to the step's own residual: the steady residual after the
        # first solve may rise fifty times where a cell empties, and the iterations that follow are what deals with it)
        if !isfinite(rnn) || rnn > ceiling || (!(tacc && isfinite(tutol)) && (tlocal ? rell(Rn, qn) : rnn) > blowup * rmax)      # (ceiling: see settle!)
            cfl = max(cfl / 4, cflmin); line = @sprintf("%3d  refused (residual %.2e -> %.2e), cfl -> %.3g", it, rn, rnn, cfl)
            verbose && (println(line); flush(stdout)); log === nothing || (println(log, line); flush(log))
            continue
        end
        # tcorr = n (opt-in, 25 Nov 2026; timestep = :global only): n corrections of the time step with the same matrix (modified
        # Newton on the step's own equation F(q) = V [ca (U(q) - U^n) - cb (U^n - U^{n-1})] / dt + R(q), which the first solve
        # satisfies only to first order in the step: mass matrix and Jacobian are those of q^n, and the update of k and omega is
        # multiplicative). A correction costs one residual and one back-substitution; with it the march conserves in time to the
        # next order and the second-order scheme keeps its order. The log then carries the step's own residual ("unsteady"),
        # relative as the steady one. A shortened step (factor below 1) takes no correction.
        # Guards (25 Nov 2026, after u5_0842: at the instant the cavity's front condensed at the nose a correction with the old
        # matrix raised the step's residual from about 1e-3 to 5, the step was accepted, and the march never recovered): a
        # correction is kept only when it lowers the step's own residual; and with tutol (opt-in) a step whose own residual
        # stays above it is refused and the time step cut by three.
        # tshort (opt-in, 26 Nov 2026): a step the trust region shortened (factor s below 1, a time step of s dt) is iterated on its own
        # equation as well, and refused if it stays above tutol (pr_0910g: an accepted shortened step left a vapour cell out of
        # balance, and every step after it was refused down to a time step of 2e-5). The corrections with the first matrix are
        # for full steps only.
        if tacc && (s == 1.0 || tshort)
            Fu(qq, RR) = vec(RR) .+ (P.U / (s * cflused)) .* (ca .* (conserved(C, qq) .- Ucur) .- (bdf ? cb .* (Ucur .- Uprev) : 0.0))
            # tlocal (opt-in, 26 Nov 2026): in the step's own residual the k and omega rows are taken cell by cell over the cell's own k and omega
            # where those are above the free stream's (the relative rate of change), instead of over the free stream's reference alone. Reason:
            # a wall cell of pure vapour has omega = 60 nu / (0.075 d^2) with nu proportional to 1 / density: 1.5e5 against 5 in the free stream,
            # and k = 4e-11 there (no turbulence). 1 % of imbalance in that ONE cell's omega is 1e-2 of the field's norm, and the fluid's change
            # in time was refused for it at a density ratio of 10,700 (shf_1011) and of 29,400 (sif_0930). The steady residual, its norm and
            # the convergence criterion are untouched.
            relu(F3, qq) = begin
                tlocal || return rel(F3)
                vu = norms(C, F3) ./ r0
                for mu_ in 5:6
                    fsu = mu_ == 5 ? P.kinf : P.winf
                    vu[mu_] = sqrt(sum(abs2, view(F3, mu_, :, :) ./ G.vol .* (fsu ./ max.(view(qq, mu_, :, :), fsu))) / n) / r0[mu_]
                end
                maximum(vu[rows])
            end
            # turel = f (opt-in, 26 Nov 2026): the step's own residual must also be below f times the STEADY residual the step started from (not
            # below half the march's tolerance): the tolerance tueff used below. Reason (opt_sw9, real water, a design's trimmed flow stuck at
            # 2.028e-4 for 120 steps with the time step at its largest; scan_dir.jl on its saved state): along the Newton step the residual
            # follows the linear fall to 0.3 of the step, crosses a switch of the slope limiter there, is at 0.03 of its start at 0.6 of the step
            # and back at 1.01 of it at the full step. Every step overshot the answer by as much as it started from it, and its own residual,
            # 2.0e-4, was below tutol: accepted without an iteration, for ever. With f = 0.5 such a step is iterated (tnewton, tdamp).
            # (27 Nov 2026: only for time steps at or above the NOMINAL one, the cfl given. Below it the step's residual measures how well the
            # step was solved, the steady residual how fast the flow changes, and the one need not be half the other: rx8_0870 was refused eight
            # times at the floor for 2.1e-4, below tutol but above half the steady residual in tlocal's measure.)
            tueff = (turel > 0 && cflused >= cfl0 * (1 - 1e-12)) ? min(tutol, max(turel * (tlocal ? rell(R, q) : rn), 0.5 * tol)) : tutol
            ru = relu(reshape(Fu(qn, Rn), NQ, G.NI, G.NJ), qn); ncor = 0; ndamp = 0; ncell_lim = 0; nheldN = 0; nkap = 0; tbest = (Inf, qn, Rn, 0)
            # tkap for the step's FIRST solve (27 Nov 2026): it is the first Newton iteration of the step's equation from the old time level, where
            # that equation's residual is the steady residual R; when it leaves MORE than it started from it is taken again damped (kappa, then ten
            # kappa) and the better result kept (ktest: at 0.87 the first solve of a step of 4.5e-3 chords left 1.8e-1 from 3.6e-3).
            if tkap > 0 && !wet && s == 1.0 && !bdf && !(ru < (tlocal ? rell(R, q) : rn))
                A === nothing && (J = jacobian(C, q; lag=klag); A = J + lsD)   # (lsolve = :reusemf: the step's matrix, built for this rare path)
                dgK0 = abs.(diag(A)); rhsK0 = -vec(R)
                for kK0 in (tkap, 10 * tkap)
                    dK0 = reshape(direct_lu(A + kK0 * Diagonal(dgK0); control=lucontrol) \ rhsK0, NQ, G.NI, G.NJ)
                    qK0 = stepfrom(q, dK0, 1.0); RK0 = residual(C, qK0); rK0 = relu(reshape(Fu(qK0, RK0), NQ, G.NI, G.NJ), qK0)
                    if isfinite(rK0) && rK0 < ru
                        qn = qK0; Rn = RK0; ru = rK0; nkap += 1
                        ru < (tlocal ? rell(R, q) : rn) && break
                    end
                end
            end
            for _ in 1:((csolve === nothing || s < 1.0) ? 0 : tcorr)
                qc = stepfrom(qn, reshape(csolve(-Fu(qn, Rn)), NQ, G.NI, G.NJ), 1.0); Rc = residual(C, qc); rc = relu(reshape(Fu(qc, Rc), NQ, G.NI, G.NJ), qc)
                (isfinite(rc) && rc < ru) || break
                qn = qc; Rn = Rc; ru = rc; ncor += 1
            end
            # tnewton = n (opt-in, 25 Nov 2026): where the step's own residual is still above tutol, up to n Newton iterations
            # on the step's equation with a new matrix at the current iterate (a Jacobian and a factorisation each), kept
            # while they lower that residual: a step across a switch (a cavity's front or closure moving a cell) is then
            # solved at its length instead of being refused and repeated at a third of it (u6_0842: 26 refusals in 140 steps)
            nnew = 0
            # tdiag (opt-in, 26 Nov 2026): where a time step's own residual sits when a Newton iteration on it fails to lower it: the
            # equation with the largest relative norm, its three largest cells with their share of that norm squared and their
            # states, what the solve asked of those cells and what the update's limits applied, and the residual at shorter steps
            # along the same direction.
            # tdamp = n (opt-in, 26 Nov 2026): a Newton iteration of a time step that does not lower the step's residual at full
            # length is tried at up to n halvings (after rwn_0910: at the smallest time step the full iteration raised the
            # residual and the step was refused eight times in a row).
            tdprint(tag, qq, F3) = begin
                tv = norms(C, F3) ./ r0      # (with tlocal: the k and omega rows in that measure, as the step's acceptance takes them)
                tsc(mm) = (tlocal && mm >= 5) ? ((mm == 5 ? P.kinf : P.winf) ./ max.(view(qq, mm, :, :), mm == 5 ? P.kinf : P.winf)) : ones(G.NI, G.NJ)
                if tlocal; for mm in 5:6; tv[mm] = sqrt(sum(abs2, view(F3, mm, :, :) ./ G.vol .* tsc(mm)) / n) / r0[mm]; end; end
                tm = rows[argmax(tv[rows])]; tw = abs2.(view(F3, tm, :, :) ./ G.vol .* tsc(tm)); ttot = sum(tw); tord = sortperm(vec(tw); rev=true)[1:3]
                tln = @sprintf("      %s: equation %d at %.2e:", tag, tm, tv[tm]); tcs = [CartesianIndices(tw)[o] for o in tord]
                for ci in tcs
                    ti, tj = Tuple(ci); tp = eos(P, qq[1, ti, tj], qq[4, ti, tj])[1]
                    tln *= @sprintf(" cell (%d, %d) %.0f %% [p/p_v %.3f a %.3e rho %.5f u %.3f v %.3f];", ti, tj, 100 * tw[ci] / ttot, tp / P.pv, qq[4, ti, tj], qq[1, ti, tj], qq[2, ti, tj] / P.U, qq[3, ti, tj] / P.U)
                end
                println(tln); flush(stdout); log === nothing || (println(log, tln); flush(log)); tcs
            end
            while !(ru <= tueff) && nnew < tnewton && !wet
                # twdiag (opt-in, 26 Nov 2026): wdiag's turning of negative k and omega diagonals in the matrices of these iterations
                # too (wdiag alone treats the step's first matrix only)
                # (lsolve = :reusemf: no Jacobian unless this iteration factorises)
                lsNJ = !(lsmf && ls_fits(LK, NQ * n) && !LK.renew)
                tJn = @elapsed (Jn = lsNJ ? jacobian(C, qn; lag=klag) : nothing); Mn = mass_matrix(C, qn)
                An = Jn === nothing ? nothing : bdf ? Jn + ca * Diagonal(dtinv ./ s) * Mn : Jn + Diagonal(dtinv ./ s) * Mn; nneg = 0
                (kwvec === nothing || An === nothing) || (An = An + Diagonal(kwvec))         # (kwdiag: the same turbulence diagonal in the step's iterations)
                lswN = nothing
                if (twdiag || tdiag) && An !== nothing
                    for c in 1:n, m in 5:6
                        rw = NQ * (c - 1) + m; dw = An[rw, rw]
                        dw < 0 && (nneg += 1; twdiag && (An[rw, rw] = -dw))
                    end
                elseif twdiag || tdiag                                 # (lsolve = :reusemf without the matrix: from the rows' own diagonal entries)
                    jdN = jac_diag(C, qn; lag=klag); mdN = diag(Mn); lswN = zeros(NQ * n)
                    for c in 1:n, m in 5:6
                        rw = NQ * (c - 1) + m; dw = jdN[rw] + (bdf ? ca : 1.0) * (dtinv[rw] / s) * mdN[rw] + (kwvec === nothing ? 0.0 : kwvec[rw])
                        dw < 0 && (nneg += 1; twdiag && (lswN[rw] = -2 * dw))
                    end
                end
                if tdiag
                    tcs = tdprint(@sprintf("step's residual %.2e (%d negative turbulence diagonals%s)", ru, nneg, twdiag ? ", turned" : ""), qn, reshape(Fu(qn, Rn), NQ, G.NI, G.NJ))
                end
                DnN = An === nothing ? begin                               # (lsolve, matrix-free: the iteration matrix's block-diagonal part)
                    DxN = (bdf ? ca : 1.0) * Diagonal(dtinv ./ s) * Mn; kwvec === nothing || (DxN = DxN + Diagonal(kwvec)); lswN === nothing || (DxN = DxN + Diagonal(lswN)); DxN
                end : nothing
                if lsolve === :direct
                    Fn = direct_lu(An; control=lucontrol, keep=lukeep2)
                    dN = reshape(Fn \ (-Fu(qn, Rn)), NQ, G.NI, G.NJ)
                else
                    # lsolve (see LSOLVE): the iteration by GMRES with the kept factors, to eta = min(lseta, the step's own residual); factorised (and kept) when it misses
                    rhsLN = -Fu(qn, Rn); etaLN = clamp(ru, LS_ETAMIN, lseta)
                    xLN, lnLN = ls_try(LK, An === nothing ? LSMF(C, qn, klag, Int[], DnN) : LSMat(An), rhsLN, lsd, etaLN, lsits)
                    if xLN === nothing
                        An === nothing && (tJn = @elapsed (Jn = jacobian(C, qn; lag=klag)); An = Jn + DnN)
                        xLN = ls_factor!(LK, An, lucontrol, lsmf ? tJn : 0.0) \ rhsLN
                    end
                    dN = reshape(xLN, NQ, G.NI, G.NJ)
                end
                # tabound (opt-in, 26 Nov 2026): abound's active set in these iterations too: a cell whose full update would leave [0, 1] is put
                # exactly ON the bound by the iteration (its vapour row replaced by "composition change = bound - composition") and the system
                # solved again, up to three rounds. Reason (shf5_1011, density ratio 24,000): the first wall cell of vapour lost its last liquid,
                # the iteration asked it for composition 1 + 4e-4, the update cut that at 1, and the rest of the update no longer fitted.
                if tabound && !wet
                    heldN = falses(n); targN = zeros(n); qvN = reshape(qn, NQ, n); rhsN = -Fu(qn, Rn)
                    for _ in 1:3
                        dvN = reshape(dN, NQ, n); naddN = 0
                        for cN in 1:n
                            heldN[cN] && continue
                            qvN[4, cN] + dvN[4, cN] > 1 + 1e-12 && (heldN[cN] = true; targN[cN] = 1 - qvN[4, cN]; naddN += 1)
                            qvN[4, cN] + dvN[4, cN] < -1e-12 && (heldN[cN] = true; targN[cN] = -qvN[4, cN]; naddN += 1)
                        end
                        naddN == 0 && break
                        An === nothing && (Jn = jacobian(C, qn; lag=klag); An = Jn + DnN)   # (lsolve = :reusemf: the matrix, built for this rare path)
                        nheldN += naddN; A2N = copy(An); rvN = rowvals(A2N); nzN = nonzeros(A2N)
                        @inbounds for kkN in eachindex(rvN)
                            local rwN = rvN[kkN]; (rwN % NQ == 4 && heldN[(rwN - 1) ÷ NQ + 1]) && (nzN[kkN] = 0.0)
                        end
                        rhs2N = copy(rhsN)
                        for cN in 1:n
                            heldN[cN] && (A2N[NQ * (cN - 1) + 4, NQ * (cN - 1) + 4] = 1.0; rhs2N[NQ * (cN - 1) + 4] = targN[cN])
                        end
                        dN = reshape(direct_lu(A2N; control=lucontrol) \ rhs2N, NQ, G.NI, G.NJ)
                    end
                end
                # tcell = d (opt-in, 26 Nov 2026): each cell's own update of an iteration is shortened so that its composition moves by at most d
                # (the other cells take theirs in full; the next iteration goes on). Reason: the last wall cell of mixture at a cavity's
                # front is soft (rwp_0910: an iteration asked it for composition 0.939 to 0.761, its omega equation then carried the
                # step's residual and the iteration was not kept, at any length of the whole step).
                if tcell > 0
                    for jc in 1:G.NJ, ic in 1:G.NI
                        scc = tcell / max(abs(dN[4, ic, jc]), 1e-300)
                        scc < 1 && (for mc in 1:NQ; dN[mc, ic, jc] *= scc; end; ncell_lim += 1)
                    end
                end
                qc = stepfrom(qn, dN, 1.0); Rc = residual(C, qc); rc = relu(reshape(Fu(qc, Rc), NQ, G.NI, G.NJ), qc)
                if !(isfinite(rc) && rc < ru) && tdiag
                    for ci in tcs
                        ti, tj = Tuple(ci); tp0 = eos(P, qn[1, ti, tj], qn[4, ti, tj])[1]; tp1 = eos(P, qc[1, ti, tj], qc[4, ti, tj])[1]
                        tln = @sprintf("        cell (%d, %d): asked d rho %.3e d a %.3e d u %.3e d v %.3e, k by %.2e of itself, omega by %.2e of itself; applied d rho %.3e d a %.3e; p/p_v %.3f -> %.3f; k %.3e omega %.3e", ti, tj, dN[1, ti, tj], dN[4, ti, tj], dN[2, ti, tj] / P.U, dN[3, ti, tj] / P.U, dN[5, ti, tj] / qn[5, ti, tj], dN[6, ti, tj] / qn[6, ti, tj], qc[1, ti, tj] - qn[1, ti, tj], qc[4, ti, tj] - qn[4, ti, tj], tp0 / P.pv, tp1 / P.pv, qn[5, ti, tj], qn[6, ti, tj])
                        println(tln); log === nothing || println(log, tln)
                    end
                    tdprint(@sprintf("%.2e after it at full length", rc), qc, reshape(Fu(qc, Rc), NQ, G.NI, G.NJ))
                    for tsf in (0.5, 0.25, 0.125, 0.0625)
                        tq = stepfrom(qn, dN, tsf); tdprint(@sprintf("  at %.4f of it", tsf), tq, reshape(Fu(tq, residual(C, tq)), NQ, G.NI, G.NJ))
                    end
                    # tdump = <file> (opt-in, 26 Nov 2026; with tdiag): the iterate, the direction asked, the time level's conserved state, the step's
                    # length and the fluid's constants of this failed iteration, serialized for an offline scan along the direction (diag/step_scan.jl)
                    tdump === nothing || serialize(tdump, (; q=copy(qn), d=copy(dN), U=copy(Ucur), s=s, cfl=cflused, par=deepcopy(P), ru=ru, rc=rc, it=it, pkeep=pkeep, tlim=tlim))
                end
                # tkap = kappa (opt-in, 27 Nov 2026): where the plain iteration does not lower the step's residual, the iteration is taken again with
                # kappa times the absolute value of the matrix's own diagonal added (then with ten kappa): every unknown's change is held back by its
                # own row's stiffness, which costs a stiff direction a factor 1 / (1 + kappa) and removes the soft one. Reason (diag/step_damp.jl on
                # the dumps of the two steps that stopped the real-water sweep): the plain direction is a hundred times longer than its linear
                # range at the cavity's front (half a cell's void asked to remove a residual of 1e-3; diag/step_scan.jl), and a shorter fraction of
                # it (tdamp) shortens the useful part with it. At sigma 0.9245 the plain step left 103 times the residual, kappa = 0.03 left 0.029
                # of it (composition changes of 3e-4 instead of 8e-2); at 0.878 plain 1.38, kappa 0.03 to 1: 0.34 to 0.52.
                if !(isfinite(rc) && rc < ru) && tkap > 0
                    An === nothing && (Jn = jacobian(C, qn; lag=klag); An = Jn + DnN)   # (lsolve = :reusemf: the matrix, built for this rare path)
                    dgK = abs.(diag(An)); rhsK = -Fu(qn, Rn)
                    for kK in (tkap, 10 * tkap)
                        dK = reshape(direct_lu(An + kK * Diagonal(dgK); control=lucontrol) \ rhsK, NQ, G.NI, G.NJ)
                        qK = stepfrom(qn, dK, 1.0); RK = residual(C, qK); rK = relu(reshape(Fu(qK, RK), NQ, G.NI, G.NJ), qK)
                        if isfinite(rK) && rK < ru
                            qc = qK; Rc = RK; rc = rK; nkap += 1; break
                        end
                    end
                end
                if !(isfinite(rc) && rc < ru) && tdamp > 0
                    tsf = 1.0
                    for _ in 1:tdamp
                        tsf /= 2; qc = stepfrom(qn, dN, tsf); Rc = residual(C, qc); rc = relu(reshape(Fu(qc, Rc), NQ, G.NI, G.NJ), qc)
                        (isfinite(rc) && rc < ru) && break
                    end
                    (isfinite(rc) && rc < ru) && (ndamp += 1)
                end
                # tfree (opt-in, 26 Nov 2026): the iterations go on through a rise of the step's residual (a cell that an iteration
                # puts at composition 1 above the vapour pressure raises the vapour row by orders, and the next iteration takes it
                # back); the best iterate is kept, and the step is accepted only if one of them is below tutol.
                if tfree
                    isfinite(rc) || break
                    ru < tbest[1] && (tbest = (ru, copy(qn), copy(Rn), nnew))
                    qn = qc; Rn = Rc; ru = rc; nnew += 1
                    continue
                end
                (isfinite(rc) && rc < ru) || break
                qn = qc; Rn = Rc; ru = rc; nnew += 1
            end
            if tfree && tbest[1] < ru                        # the last iterate is not the best one: back to the best
                ru, qn, Rn = tbest[1], tbest[2], tbest[3]; nnew = tbest[4]
            end
            # tfloor = f (opt-in, 26 Nov 2026): AT the smallest time step a step is accepted up to f times tutol (rw6_1011: eight refusals at the
            # floor for 5.2e-4 against 5e-4: the step cannot be cut further and the same step comes again)
            if !(ru <= tueff * ((tfloor > 1 && cflused <= cflmin * (1 + 1e-12)) ? tfloor : 1.0))
                cfl = max(cfl / 3, cflmin); line = @sprintf("%3d  refused (the step's own residual %.1e after %d corrections%s), cfl -> %.3g", it, ru, ncor, nnew > 0 ? @sprintf(" and %d Newton iterations", nnew) : "", cfl)
                verbose && (println(line); flush(stdout)); log === nothing || (println(log, line); flush(log))
                continue
            end
            ru1 = ru; nn1 = nnew                                       # (prate's measures of how hard the accepted step was)
            rnn = rel(Rn); lin *= @sprintf("; unsteady %.1e%s%s", ru, ncor < tcorr ? @sprintf(" (%d of %d corrections kept)", ncor, tcorr) : "", (nnew > 0 || nkap > 0) ? @sprintf(" (%d Newton%s%s%s)", nnew, (ndamp > 0 ? @sprintf(", %d shortened", ndamp) : "") * (nkap > 0 ? @sprintf(", %d damped", nkap) : ""), ncell_lim > 0 ? @sprintf(", %d cell updates limited", ncell_lim) : "", nheldN > 0 ? @sprintf(", %d compositions put on their bound", nheldN) : "") : "")
        end
        # CFL: up to `cflramp` it grows after every full step (the start-up, where the residual rises); beyond, it grows when
        # the residual fell and shrinks by 0.7 when it rose by more than half
        cflhold = cfl                                            # sigstep: the time step is held while the cavitation number moves
        if cflfeed && lsfrac < 1                                 # cflfeed: the search shortened this step (see the search's failure branch)
            lsfrac < 0.5 && (cfl = max(cfl * max(2 * lsfrac, 0.1), cflmin))
        elseif s == 1.0
            cfl = (cfl < cflramp || rnn < rn) ? min(cfl * growth, cflmax) : (rnn > 1.5 * rn ? max(0.7 * cfl, cflmin) : cfl)
        elseif grew                                              # merit = :l2: a shortened step that lowered the residual also raises the CFL number
            cfl = min(cfl * growth, cflmax)
        end
        (sigstep > 0 && isfinite(sigtarget) && P.sigma != sigtarget) && (cfl = cflhold)
        (pramp !== nothing && pramp.moving()) && (cfl = cflhold)
        if prate && ((sigstep > 0 && isfinite(sigtarget) && P.sigma != sigtarget) || (pramp !== nothing && pramp.moving()))
            # (the next time step from the effort of this one: three or more Newton iterations: times 0.7; one or two: held; none: the usual growth
            # if the step's residual ended below 0.3 tutol, else held. pr8_0925: the first solve's own residual does NOT fall with the time step, the
            # stiff cells at the front jump to their balance in any step longer than their own transit time, 5e-4 chords; the correction with the
            # same matrix then takes it from 1e-4 to 1e-6: a rule on the first solve's residual held the step at 1e-3 chords for no reason)
            cfl = clamp(cflhold * (!(tacc && isfinite(tutol)) ? growth : (nn1 >= 3 ? 0.7 : (nn1 >= 1 ? 1.0 : (ru1 <= 0.3 * tutol ? growth : 1.0)))), cflmin, cfl0)
        end
        q .= qn; R = Rn; rn = rnn; push!(hist, rn); L = loads(C, q); sigadv = true
        if VORTEX[] > 0                                          # (see VORTEX: the far field's vortex follows the lift; the residual is taken anew)
            VORTEX_G[] += vrelax * (0.5 * P.U * L.cl - VORTEX_G[]); R = residual(C, q); rn = rel(R)
        end
        prate && (sig_acc = P.sigma; (pramp !== nothing && hasproperty(pramp, :commit!)) && pramp.commit!()); ru1 = 0.0; nn1 = 0
        freeleft > 0 && (freeleft -= 1; lin *= @sprintf("; free step (%d left)", freeleft))
        if lscrawl                                               # lsfail: this step was the last of a crawl; the next lsfree steps are free
            lscrawl = false; nlspoor = 0; nsusp += 1; cfl = max(cfl / 1000, 100.0); freeleft = lsfree
            lin *= @sprintf("; the search crawls (%d steps in a row below a tenth or failed): suspended for %d steps, cfl -> %.3g", lsfail, lsfree, cfl)
            if stalltol > 0 && nsusp >= 2 && rn < stalltol         # stalltol also ends the march on a crawl's suspension (26 Nov 2026): the caller goes on in physical time
                lin *= @sprintf("; stopped: suspension %d with the residual below the loose tolerance %.1e (not converged to %.1e)", nsusp, stalltol, tol); stalled = true
            end
        end
        tacc && (Uprev = Ucur; dtprev = s * cflused)            # the history of the second-order scheme: the state before this step and the step's length
        timestep == :global && (tphys += s * cflused; lin *= @sprintf("; t %.5f (dt %.2e)", tphys, s * cflused))   # the time marched, in chord times
        (sigstep > 0 && isfinite(sigtarget)) && (lin *= @sprintf("; sigma %.5f", P.sigma))
        pramp === nothing || (lin *= "; " * pramp.note())
        klag > 0 && (lin *= "; kw lagged")
        line = @sprintf("%3d  res/ref %.3e  cfl %.3g  step %.2f  CL %.5f  CD %.6f  vapour %.3e  %.0f s%s", it, rn, cfl, s, L.cl, L.cd, L.vapour, time() - t0, ((s < 1 || celltrust) ? why : "") * lin * wnote * anote)
        verbose && (println(line); flush(stdout)); log === nothing || (println(log, line); flush(log))
        tclock === nothing || (tclock[] = tphys)
        # series (opt-in: an open file): one line per accepted step in full precision: step, time marched, C_L, C_D, vapour volume, residual
        series === nothing || (@printf(series, "%d,%.8f,%.10f,%.10f,%.8e,%.4e\n", it, tphys, L.cl, L.cd, L.vapour, rn); flush(series))
        onstep === nothing || onstep(it, q, hist)              # after every accepted step (run_case.jl: a checkpoint of the state every ten steps)
        (maxacc > 0 && length(hist) >= maxacc) && break       # maxacc (opt-in, 26 Nov 2026): the march ends after this many accepted steps (a caller that changes the problem between steps)
        rn < tol && !(sigstep > 0 && isfinite(sigtarget) && P.sigma != sigtarget) && !(pramp !== nothing && pramp.moving()) && break
    end
    if LK !== nothing                                          # lsolve: what the linear solves of this march cost
        line = @sprintf("linear solves (lsolve=%s): %d factorisations (%.0f s), %d GMRES solves with %d iterations (%.0f s), %d GMRES misses (%.0f s)", lsolve,
            LK.nfac - lsc0[1], LK.tf - lsc0[5], LK.ngm - lsc0[2], LK.nits - lsc0[3], LK.tg - lsc0[6], LK.nfail - lsc0[4], LK.tw - lsc0[7])
        verbose && (println(line); flush(stdout)); log === nothing || (println(log, "# ", line); flush(log))
    end
    q, hist
end

"""The flow without vapour from a state near its answer (a design's next shape): full Newton steps at once, the outer vortex set to each new lift
(the lift answers that circulation with 0.007 of it), and the residual may rise up to `ceiling` on the way, as Newton's does when the
start is nearly in balance. Only if this has not settled in `steps` steps does `slow` (the march with a growing time step) run, from the same
start; returns the history of the residual, with the quick steps before the slow ones.
Reason (31 Dec 2026, hydrofoil section, 448 x 128 cells, the angle changed by 0.1 degrees): the march from 1e3 cell times refused the first
step for its rise from 8e-7 to 8e-5, and at medium time steps a slowly growing disturbance of this flow then gained a factor 1.3 a step: not
settled in 25 steps. Full steps: 5e-4, 1e-5, 8e-7, ..., 2e-11 in seven."""
function settle!(slow, C::Cav, q::Array{Float64,3}; tol, ref, steps=12, ceiling=1e-2, kw...)
    q0 = copy(q); rows = [1, 2, 3, 5, 6]; left() = maximum(norms(C, residual(C, q))[rows] ./ ref[rows])
    _, h = newton!(C, q; steps, tol, ref, ceiling, vrelax=1.0, cfl=1e9, cflmin=1e9, cflmax=1e12, growth=3.0, blowup=Inf, floorstop=1, wet=true, kw...)
    all(isfinite, q) && left() < tol && return h
    q .= q0; append!(h, slow())
end

# ---- the opt-in switches by name, and the reference of the residual ----------------------------------------------------------------
"Set the opt-in switches of this file from a dictionary key => string (the keys of run_case.jl); returns one line per switch set."
function apply_options!(kv)
    out = String[]
    haskey(kv, "comp_bound") && (COMP_BOUND[] = parse(Float64, kv["comp_bound"]); push!(out, "composition slope bound-limited with eps $(COMP_BOUND[])"))
    haskey(kv, "laminar_x") && (SST_LAMINAR_X[] = parse(Float64, kv["laminar_x"]); push!(out, "diagnostic: no production of k where x < $(SST_LAMINAR_X[])"))
    if haskey(kv, "trip_upper") || haskey(kv, "trip_lower")
        (haskey(kv, "trip_upper") && haskey(kv, "trip_lower")) || error("trips: give both trip_upper and trip_lower (x/c)")
        TRIP_UPPER[] = parse(Float64, kv["trip_upper"]); TRIP_LOWER[] = parse(Float64, kv["trip_lower"]); TRIP_RAMP[] = parse(Float64, get(kv, "trip_ramp", "0.02")); TRIP_ON[] = true
        TRIP_RAMP[] > 0 || error("trips: trip_ramp must be positive")
        push!(out, string("laminar ahead of the trips: the turbulence production rises from 0 to 1 over ", TRIP_RAMP[], " c behind x/c ", TRIP_UPPER[], " (upper surface) and ", TRIP_LOWER[], " (lower surface)"))
    end
    get(kv, "production", "strain") == "kato" && (SST_PRODUCTION[] = 2; push!(out, "production of k and omega: strain times vorticity (Kato and Launder)"))
    haskey(kv, "upw_smooth") && (UPW_SMOOTH[] = parse(Float64, kv["upw_smooth"]); UPW_SCALAR[] = parse(Float64, get(kv, "upw_scalar", "0")); push!(out, string("upwind choices smoothed over a normal speed of ", UPW_SMOOTH[], " U; scalars: ", UPW_SCALAR[] >= 1 ? "blended" : (UPW_SCALAR[] > 0 ? string("upwind, rounded at zero flux over ", UPW_SCALAR[], " U (positive)") : "sharp upwind"))))
    haskey(kv, "vortex") && (VORTEX[] = parse(Float64, kv["vortex"]); VORTEX[] > 0 && push!(out, string("the far field carries a point vortex (Prandtl-Glauert), its strength relaxed by ", VORTEX[], " per step")))
    haskey(kv, "shear_floor") && (SHEAR_FLOOR[] = parse(Float64, kv["shear_floor"]); SHEAR_FLOOR[] > 0 && push!(out, string("AUSM+-up's shear floor (the transonic solver's): cf ", SHEAR_FLOOR[])))
    haskey(kv, "lsq_unit") && (LSQ_UNIT[] = parse(Int, kv["lsq_unit"]); LSQ_UNIT[] > 0 && push!(out, "reconstruction gradients: least squares with unit weights (PBCav's)"))
    # (the accuracy keys of 11 Dec 2026, item W112: see T_CONV)
    for (key, ref, top, says) in (("tconv", T_CONV, 2, ("k and omega (nt) convected with limited second-order face values, kept positive (tconv=1)",
                                                        "DIAGNOSTIC: k and omega (nt) convected with unlimited linear face values (tconv=2; for manufactured-solution tests only)")),
                                  ("tdiff", T_DIFF, 1, ("k and omega (nt) diffused with the full face gradient, the non-orthogonal correction included (tdiff=1)",)),
                                  ("cutfix", CUT_FIX, 1, ("the wake cut's faces as ordinary interior faces: reconstructed, AUSM+-up, the full viscous flux (cutfix=1)",)),
                                  ("bface", B_FACE, 1, ("the outlets' and the far field's boundary states from the face's reconstructed state (bface=1)",)),
                                  ("wallp", WALL_P, 1, ("the wall and slip faces' pressure from the face's reconstructed state (wallp=1)",)),
                                  ("wallv", WALL_V, 1, ("the wall's normal viscous stress by a one-sided second-order difference, the viscosity at the wall (wallv=1)",)),
                                  ("wallt", WALL_T, 1, ("the wall's tangential traction by a one-sided second-order difference, the viscosity at the wall (wallt=1)",)),
                                  ("vlsq", V_LSQ, 1, ("DIAGNOSTIC: the viscous face gradient from the reconstruction's least-squares gradients (vlsq=1)",)))
        haskey(kv, key) || continue
        ref[] = parse(Int, kv[key]); 0 <= ref[] <= top || error("$key must be one of 0..$top; got $(kv[key])")
        ref[] > 0 && push!(out, says[ref[]])
    end
    haskey(kv, "venkat_chord") && (VENKAT_CHORD[] = parse(Float64, kv["venkat_chord"]); VENKAT_CHORD[] > 0 && push!(out, string("the velocities' limiter with a fixed smoothing scale (the transonic solver's venkat_chord): kappa ", VENKAT_CHORD[])))
    haskey(kv, "lim_smooth") && (LIM_SMOOTH[] = parse(Float64, kv["lim_smooth"]); LIM_SMOOTH[] > 0 && push!(out, string("the velocities' slope limiter without its switches (smooth extremes, power mean over the faces): weight ", LIM_SMOOTH[])))
    haskey(kv, "upw_sharm") && (UPW_SHARM[] = parse(Float64, kv["upw_sharm"]); UPW_SHARM[] > 0 && push!(out, string("the scalars' band density towards the harmonic mean of the two sides': weight ", UPW_SHARM[])))
    haskey(kv, "mo_smooth") && (MO_SMOOTH[] = parse(Float64, kv["mo_smooth"]); MO_SMOOTH[] > 0 && push!(out, string("the Mach scaling's cut-off as a smooth maximum: weight ", MO_SMOOTH[])))
    haskey(kv, "upw_harm") && (UPW_HARM[] = parse(Float64, kv["upw_harm"]); UPW_HARM[] > 0 && push!(out, string("the mass flux's density blended about the harmonic mean of the two sides': weight ", UPW_HARM[])))
    get(kv, "upw_sdens", "face") == "harm" && (UPW_SDENS[] = 1; push!(out, "the scalars' band is scaled with the harmonic mean of the two sides' densities"))
    haskey(kv, "mix_first") && (MIX_FIRST[] = parse(Float64, kv["mix_first"]); push!(out, string("first order in and next to the mixture (composition sum over the cell and its neighbours against ", MIX_FIRST[], ")")))
    haskey(kv, "rfloor") && (RHO_FLOOR[] = parse(Float64, kv["rfloor"]); push!(out, string("floor of the face densities: ", RHO_FLOOR[], " of the saturated vapour's density")))
    haskey(kv, "muratio") && (MU_RATIO[] = parse(Float64, kv["muratio"]); push!(out, string("molecular viscosity of the mixture: liquid's over vapour's dynamic viscosity ", MU_RATIO[])))
    haskey(kv, "cond_cap") && (COND_CAP[] = parse(Float64, kv["cond_cap"]); push!(out, string("condensation of nearly pure vapour no faster than at a density ratio of ", COND_CAP[])))
    haskey(kv, "nuclei") && (NUCLEI[] = parse(Float64, kv["nuclei"]); NUCLEI[] > 0 && push!(out, string("nuclei in the liquid: composition ", NUCLEI[], " (the void they have at the vapour pressure)")))
    haskey(kv, "src_smooth") && (SRC_SMOOTH[] = parse(Float64, kv["src_smooth"]); push!(out, string("Merkle's switch at p = p_v smoothed over a band of half-width ", SRC_SMOOTH[], " p_v")))
    haskey(kv, "nutinf") && (NUT_INF[] = parse(Float64, kv["nutinf"]); push!(out, string("free stream: eddy viscosity ", NUT_INF[], " times the molecular one (sets its omega)")))
    SST_BAND[] = parse(Float64, get(kv, "sst_band", "0")); 0 <= SST_BAND[] < 1 || error("sst_band must be in [0, 1)")
    SST_BAND[] > 0 && push!(out, string("turbulence: the eddy-viscosity limiter's max smooth over a band of ", SST_BAND[], " (transonic solver's form)"))
    parse(Float64, get(kv, "sst_guard", "0")) > 0 && (SST_GUARD[] = parse(Float64, kv["sst_guard"]); push!(out, string("turbulence: the free stream's k and omega sustained, the cross-diffusion's 1/omega guarded (against the low-omega branch)", SST_GUARD[] >= 2 ? "; only the positive part of the cross-diffusion kept" : "")))
    if get(kv, "source", "merkle") == "ss"                         # the Schnerr-Sauer source (SS_ON)
        (SRC_SMOOTH[] > 0 || NUCLEI[] > 0 || COND_CAP[] > 0) && error("source=ss: src_smooth, nuclei and cond_cap are Merkle's switches; leave them unset")
        haskey(kv, "ss_chord") || error("source=ss needs ss_chord, the physical chord in metres (0.07 for the Clark-Y tunnel model); it has no default")
        n0 = parse(Float64, get(kv, "ss_n0", "1.6e13")); dn = parse(Float64, get(kv, "ss_dnuc", "2e-6")); ch = parse(Float64, kv["ss_chord"])
        N0 = n0 * ch^3; D = dn / ch; vn = pi * N0 * D^3 / 6; an = vn / (1 + vn); c3 = 3 * cbrt(4pi * N0 / 3)
        (isfinite(c3) && c3 > 0 && 0 < an < 1e-2) || error("source=ss: the nucleus seed alpha_nuc = $an must lie in (0, 1e-2)")
        SS_ON[] = true; SS_C3[] = c3; SS_AN[] = an
        push!(out, @sprintf("phase change: the Schnerr-Sauer source (version 1's form), n0 %.3g per m^3, d_nuc %.3g m, chord %.4g m: N0 %.4g per chord^3, D %.4g chords, c3 %.6g, alpha_nuc %.4g", n0, dn, ch, N0, D, c3, an))
    elseif haskey(kv, "source") && kv["source"] != "merkle"
        error("source must be merkle or ss; got $(kv["source"])")
    end
    if get(kv, "turb", "sst") == "sa"                              # Spalart-Allmaras (SA_ON)
        parse(Float64, get(kv, "kwlag", "0")) > 0 && error("turb=sa: kwlag is SST's lagged matrix; leave it unset")
        SA_ON[] = true; SA_NTINF[] = parse(Float64, get(kv, "sa_ntinf", "3"))
        push!(out, @sprintf("turbulence: Spalart-Allmaras (standard, ft2, the TMR's modified S-tilde), free-stream nt %.3g nu; omega held at the free stream's value", SA_NTINF[]))
    elseif haskey(kv, "turb") && kv["turb"] != "sst"
        error("turb must be sst or sa; got $(kv["turb"])")
    end
    SA_OMEGA[] = parse(Int, get(kv, "saomega", "0")); SA_OMEGA[] in (0, 1) || error("saomega must be 0 or 1; got $(kv["saomega"])")   # (see SA_OMEGA; set at every call)
    SA_OMEGA[] > 0 && push!(out, SA_ON[] ? "Spalart-Allmaras: omega's row of the time-accurate system without the density (U = V omega, M = V)" : "saomega=1 has no effect under SST")
    if haskey(kv, "lsolve")                                        # the linear solves of newton! and adjoints (LSOLVE; 10 Dec 2026): carried by a saved state's options
        LSOLVE[] = Symbol(kv["lsolve"]); LSOLVE[] in (:direct, :reuse, :reusemf) || error("lsolve must be direct, reuse or reusemf; got $(kv["lsolve"])")
        LS_ETA[] = parse(Float64, get(kv, "lseta", "1e-3")); LS_ITS[] = parse(Int, get(kv, "lsits", "50")); LS_ATOL[] = parse(Float64, get(kv, "lsatol", "1e-12"))
        LSOLVE[] === :direct || push!(out, @sprintf("linear solves: GMRES preconditioned by a kept factorisation (%s), forcing term min(%.1e, residual), at most %d iterations; adjoint to %.1e",
            LSOLVE[] === :reusemf ? "matrix-free products on the steps without a factorisation" : "the step matrix assembled", LS_ETA[], LS_ITS[], LS_ATOL[]))
    end
    out
end
"The key => value arguments a saved state was produced with (its run's own; a start state's are not inherited)."
saved_options(S) = Dict{String,String}(split(a, '=')[1] => split(a, '=')[2] for a in S.args[2:end] if occursin('=', a))
"""The state q, made with the constants P0, carried to the constants P at fixed pressure coefficient (26 Nov 2026: run_case.jl's remap=1 as a
function, for the fluid's change in physical time): each cell keeps its pressure over the dynamic pressure (a cell below the old vapour
pressure: its pressure as a fraction of the vapour pressure), its velocity over the free-stream speed, its composition and its turbulence
pair in free-stream units; the density is the new equation of state's. Returns the number of cells below the vapour pressure."""
function remap_state!(q, P0::Par, P::Par)
    nb = 0
    for j in axes(q, 3), i in axes(q, 2)
        p0, _ = eos(P0, q[1, i, j], q[4, i, j]); cp = (p0 - P0.pref) / P0.qinf
        pn = p0 < P0.pv ? P.pv * p0 / P0.pv : P.pref + cp * P.qinf; nb += p0 < P0.pv
        pn = max(pn, 0.6 * P.psm)
        q[1, i, j] = rho_of(P, pn, q[4, i, j]); q[2, i, j] *= P.U / P0.U; q[3, i, j] *= P.U / P0.U
        q[5, i, j] *= (P.U / P0.U)^2; q[6, i, j] *= P.U / P0.U
    end
    nb
end
"Reference norms of the residual: the free stream's, with the vapour row from the mass row and a floor on the k row (run_case.jl)."
function reference(C::Cav)
    P = C.P; ref = norms(C, residual(C, freestream(C))); ref[4] = ref[1] * P.rv / P.rl
    SA_ON[] || (ref[5] = max(ref[5], ref[1] * 1e-3 * P.U^2); return ref)
    ref[5] = max(ref[5], ref[1] * P.kinf); ref[6] = P.winf * P.U; ref  # Spalart-Allmaras: nt's floor at its free-stream value; omega's trivial row (|w - w_inf| / w_inf)
end
