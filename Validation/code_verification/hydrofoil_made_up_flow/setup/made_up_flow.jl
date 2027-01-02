# made_up_flow.jl : order of accuracy of the hydrofoil solver, part by part, against flows that are made up. The solver is used as it is.
#   julia --startup-file=no --threads=4 --project=src Validation/code_verification/hydrofoil_made_up_flow/setup/made_up_flow.jl <name> case=<case> mesh=<mesh> [levels=32,64,128,256] [switches=tconv=2,tdiff=1]
#   case    a_euler (no friction) | b_lam (laminar) | c_sa (Spalart-Allmaras) | d_sst (SST) | e_cond, e_evap (vapour condensing, forming) | f_wall1, f_wall2 (wall) | f_far (far field) | f_out (outlet) | f_slip | g_cut_euler, g_cut_lam (wake line) | g_if_euler, g_if_lam (seam of the strip behind the edge)
#   mesh    uniform | stretched | curved ; chsyn for the wake line and the seam, with levels=1,2,4,8
#   venkat  constant of the limiter [1000, which leaves it idle; the solver's usual value is 5]       out  folder for the results [results_made_up_flow, where the command is started]
# How it works: q_ex is the made-up flow in the cells. S_h, its exact residual averaged over each cell, is subtracted from the solver's residual, so that q_ex is the exact answer.
# `trunc` is what the solver's residual leaves over at q_ex; `disc` the error of the solution itself, found by Newton steps with the solver's exact matrix.
# On the sides that are not under test the two outer rows of cells are held at the exact flow.
using Printf, Serialization, LinearAlgebra, SparseArrays
const HERE = pwd()
const SCRATCH = mktempdir()
const PORTFILE = normpath(joinpath(@__DIR__, "..", "..", "..", "..", "solvers", "hydrofoil", "cav_lin.jl"))
include(PORTFILE)
for a in ARGS; startswith(a, "switches=") && apply_options!(Dict(String(split(x, '=')[1]) => String(split(x, '=')[2]) for x in split(a[10:end], ','))); end
BLAS.set_num_threads(max(1, min(4, Threads.nthreads())))

# =====================================================================================================================================
# Nested forward-mode dual numbers in two directions (x, y). MD{Float64} carries a value and its gradient; MD{MD{Float64}} also the
# second derivatives. Mixed MD{T} op MD{S} with T != S is a MethodError on purpose (no perturbation confusion).
struct MD{T<:Real} <: Real
    v::T; x::T; y::T
end
const CRN = Union{AbstractFloat,Integer,Irrational,Rational}
mval(a::MD) = mval(a.v); mval(a::Real) = a
Base.zero(::Type{MD{T}}) where {T} = MD{T}(zero(T), zero(T), zero(T)); Base.zero(::MD{T}) where {T} = zero(MD{T})
Base.one(::Type{MD{T}}) where {T} = MD{T}(one(T), zero(T), zero(T)); Base.one(::MD{T}) where {T} = one(MD{T})
Base.convert(::Type{MD{T}}, a::MD{T}) where {T} = a
Base.convert(::Type{MD{T}}, b::CRN) where {T} = MD{T}(convert(T, b), zero(T), zero(T))
Base.promote_rule(::Type{MD{T}}, ::Type{S}) where {T,S<:CRN} = MD{T}
Base.float(a::MD) = a
Base.:+(a::MD{T}, b::MD{T}) where {T} = MD{T}(a.v + b.v, a.x + b.x, a.y + b.y)
Base.:-(a::MD{T}, b::MD{T}) where {T} = MD{T}(a.v - b.v, a.x - b.x, a.y - b.y)
Base.:-(a::MD) = MD(-a.v, -a.x, -a.y)
Base.:*(a::MD{T}, b::MD{T}) where {T} = MD{T}(a.v * b.v, a.x * b.v + a.v * b.x, a.y * b.v + a.v * b.y)
Base.:/(a::MD{T}, b::MD{T}) where {T} = (r = a.v / b.v; MD{T}(r, (a.x - r * b.x) / b.v, (a.y - r * b.y) / b.v))
Base.:+(a::MD, b::CRN) = MD(a.v + b, a.x, a.y); Base.:+(b::CRN, a::MD) = MD(b + a.v, a.x, a.y)
Base.:-(a::MD, b::CRN) = MD(a.v - b, a.x, a.y); Base.:-(b::CRN, a::MD) = MD(b - a.v, -a.x, -a.y)
Base.:*(a::MD, b::CRN) = MD(a.v * b, a.x * b, a.y * b); Base.:*(b::CRN, a::MD) = MD(b * a.v, b * a.x, b * a.y)
Base.:/(a::MD, b::CRN) = MD(a.v / b, a.x / b, a.y / b)
Base.:/(b::CRN, a::MD) = (r = b / a.v; MD(r, -(r * a.x) / a.v, -(r * a.y) / a.v))
Base.:<(a::MD, b::MD) = mval(a) < mval(b); Base.:<(a::MD, b::Real) = mval(a) < b; Base.:<(a::Real, b::MD) = a < mval(b)
Base.:<=(a::MD, b::MD) = mval(a) <= mval(b); Base.:<=(a::MD, b::Real) = mval(a) <= b; Base.:<=(a::Real, b::MD) = a <= mval(b)
Base.isless(a::MD, b::MD) = mval(a) < mval(b); Base.isless(a::MD, b::Real) = mval(a) < b; Base.isless(a::Real, b::MD) = a < mval(b)
Base.max(a::MD{T}, b::MD{T}) where {T} = mval(a) >= mval(b) ? a : b
Base.min(a::MD{T}, b::MD{T}) where {T} = mval(a) <= mval(b) ? a : b
Base.max(a::MD{T}, b::CRN) where {T} = mval(a) >= b ? a : convert(MD{T}, b); Base.max(b::CRN, a::MD) = max(a, b)
Base.min(a::MD{T}, b::CRN) where {T} = mval(a) <= b ? a : convert(MD{T}, b); Base.min(b::CRN, a::MD) = min(a, b)
Base.abs(a::MD) = mval(a) >= 0 ? a : -a
Base.sqrt(a::MD) = (s = sqrt(a.v); h = 0.5 / s; MD(s, a.x * h, a.y * h))
Base.sin(a::MD) = (s = sin(a.v); c = cos(a.v); MD(s, c * a.x, c * a.y))
Base.cos(a::MD) = (s = sin(a.v); c = cos(a.v); MD(c, -(s * a.x), -(s * a.y)))
Base.exp(a::MD) = (e = exp(a.v); MD(e, e * a.x, e * a.y))
Base.log(a::MD) = MD(log(a.v), a.x / a.v, a.y / a.v)
Base.tanh(a::MD) = (t = tanh(a.v); s = 1 - t * t; MD(t, s * a.x, s * a.y))
Base.:^(a::MD, n::Integer) = n == 0 ? one(a) : n == 1 ? a : (p = a.v^(n - 1); MD(p * a.v, (n * p) * a.x, (n * p) * a.y))
Base.:^(a::MD, r::AbstractFloat) = (p = a.v^(r - 1); MD(p * a.v, (r * p) * a.x, (r * p) * a.y))
"Value, d/dx, d/dy of a first-level dual (or a plain number: zero gradient)."
vxy(a::MD{Float64}) = (a.v, a.x, a.y); vxy(a::Real) = (Float64(a), 0.0, 0.0)

# =====================================================================================================================================
# The continuous model the solver discretises . Generic in the number type.
"Liquid-vapour mixture: raw pressure x of the root of A x^2 + B x + C = 0 (cav_lin.jl 101-116; the positive root, stable form) and the guarded pressure (118-121)."
function eos_c(P::Par, rho, a)
    L = (1 - a) / (P.rl * P.a2l); rsat = P.rl * (1 - a) + P.rv * a
    A = rho * L; B = rsat - rho * (1 - a) - rho * P.pv * L; C = -rho * a * P.pv
    sq = sqrt(B * B - 4 * A * C)
    x = B >= 0 ? (2 * C) / (-B - sq) : (-B + sq) / (2 * A)          # the same root in the two cancellation-free forms
    0.5 * (x + sqrt(x * x + P.psm * P.psm))
end
"Density at a guarded pressure p and composition a (the inverse of eos_c; cav_lin.jl 123-126)."
rho_of_c(P::Par, p, a) = (x = p - P.psm * P.psm / (4 * p); L = (1 - a) / (P.rl * P.a2l); rsat = P.rl * (1 - a) + P.rv * a; rsat / (1 - (x - P.pv) * (L + a / x)))
"Vapour mass fraction Y(a) = a rho_v / rho_sat(a) (cav_lin.jl 127)."
massfrac_c(P::Par, a) = a * P.rv / (P.rl * (1 - a) + P.rv * a)
"Merkle's mass-transfer source per unit volume, default switches (cav_lin.jl 183-195, 91)."
function merkle_c(P::Par, rho, a, p)
    rsat = P.rl * (1 - a) + P.rv * a
    E = P.kprod * max(P.pv - p, zero(p)); D = P.kdest * max(p - P.pv, zero(p))
    rho * P.rl * P.rv / (rsat * rsat) * (E * (1 - a) - D * a)
end
"SST-2003 (cav_lin.jl 779-791, 828: the default branch): eddy viscosity, sigma_k nu_t, sigma_w nu_t, the k and omega sources per unit mass."
function sst_c(rho, k, w, ux, uy, vx, vy, kx, ky, wx, wy, d, nu)
    S2 = 2 * (ux * ux + vy * vy) + (uy + vx) * (uy + vx); S = sqrt(S2 + 1e-30)
    gkw = kx * wx + ky * wy; CD = max(2 * 0.856 / w * gkw, 1e-10 / rho)
    sk = sqrt(k); t1 = max(sk / (0.09 * w * d), 500 * nu / (d * d * w))
    arg1 = min(min(t1, 4 * 0.856 * k / (CD * d * d)), 4.0); F1 = tanh(arg1^4)
    arg2 = min(max(2 * sk / (0.09 * w * d), 500 * nu / (d * d * w)), 4.0); F2 = tanh(arg2 * arg2)
    nut = 0.31 * k / max(0.31 * w, S * F2)
    sigk = 0.85 * F1 + 1.0 * (1 - F1); sigw = 0.5 * F1 + 0.856 * (1 - F1); beta = 0.075 * F1 + 0.0828 * (1 - F1); gam = (5 / 9) * F1 + 0.44 * (1 - F1)
    Pk = min(nut * S2, 10 * 0.09 * k * w)
    Pw = gam * min(S2, (10 * 0.09 / 0.31) * w * max(0.31 * w, S * F2))
    nut, sigk * nut, sigw * nut, Pk - 0.09 * w * k, Pw - beta * w * w + 2 * (1 - F1) * 0.856 / w * gkw
end
const CV1 = 7.1; const CT3 = 1.2; const CT4 = 0.5; const CV2 = 0.7; const CV3 = 0.9; const CB1 = 0.1355; const SIGSA = 2 / 3; const CB2 = 0.622
const KAP = 0.41; const CW2 = 0.3; const CW3 = 2.0; const CW1 = CB1 / KAP^2 + (1 + CB2) / SIGSA
"Spalart-Allmaras (cav_lin.jl 834-846): the momentum eddy viscosity nt fv1, nt's diffusivity (nu + nt)/sigma, the source per unit mass."
function sa_c(nt, ux, uy, vx, vy, nx_, ny_, d, nu)
    chi = nt / nu; c3 = chi * chi * chi; fv1 = c3 / (c3 + CV1^3); fv2 = 1 - chi / (1 + chi * fv1); ft2 = CT3 * exp(-CT4 * chi * chi)
    Om = abs(uy - vx); kd2 = KAP * KAP * d * d; Sb = nt * fv2 / kd2
    St = Sb >= -CV2 * Om ? Om + Sb : Om + Om * (CV2 * CV2 * Om + CV3 * Sb) / ((CV3 - 2 * CV2) * Om - Sb)
    r = St > 0 ? min(nt / (St * kd2), 10.0) : one(St) * 10.0
    g = r + CW2 * (r^6 - r); fw = g * ((1 + CW3^6) / (g^6 + CW3^6))^(1 / 6)
    nt * fv1, (nu + nt) / SIGSA, CB1 * (1 - ft2) * St * nt - (CW1 * fw - CB1 / (KAP * KAP) * ft2) * nt * nt / (d * d) + CB2 / SIGSA * (nx_ * nx_ + ny_ * ny_)
end

"""The continuous flux F = F_inviscid - F_viscous of the six equations at a point (x and y components), from the values and gradients
of the unknowns (and the wall distance d). mode: :euler (nu = 0), :lam (eddy viscosity 0), :sa, :sst."""
function cflux(P::Par, mode::Symbol, r, u, v, a, k, w, ux, uy, vx, vy, kx, ky, wx, wy, d)
    p = eos_c(P, r, a); Y = massfrac_c(P, a); ru = r * u; rv = r * v
    fx = [ru, ru * u + p, ru * v, ru * Y, ru * k, ru * w]
    fy = [rv, rv * u, rv * v + p, rv * Y, rv * k, rv * w]
    if mode !== :euler
        nu = P.nu
        if mode === :sst
            nut, dk, dw, _, _ = sst_c(r, k, w, ux, uy, vx, vy, kx, ky, wx, wy, d, nu)
        elseif mode === :sa
            nut, dk, _ = sa_c(k, ux, uy, vx, vy, kx, ky, d, nu); dk = dk - nu; dw = zero(dk)   # (the solver's dk = (nu + nt)/sigma - nu)
        else
            nut = zero(r); dk = zero(r); dw = zero(r)
        end
        mu = r * (nu + nut); dv = ux + vy
        txx = mu * (2 * ux - (2 / 3) * dv); tyy = mu * (2 * vy - (2 / 3) * dv); txy = mu * (uy + vx)
        fx[2] -= txx; fx[3] -= txy; fy[2] -= txy; fy[3] -= tyy
        fx[5] -= r * (nu + dk) * kx; fy[5] -= r * (nu + dk) * ky
        fx[6] -= r * (nu + dw) * wx; fy[6] -= r * (nu + dw) * wy
    end
    fx, fy
end
"The physical sources (per unit volume) of the six equations at a point (Float64 values and gradients)."
function csource(P::Par, mode::Symbol, r, u, v, a, k, w, ux, uy, vx, vy, kx, ky, wx, wy, d)
    p = eos_c(P, r, a); s = zeros(6)
    s[4] = merkle_c(P, r, a, p)
    if mode === :sst
        _, _, _, sk, sw = sst_c(r, k, w, ux, uy, vx, vy, kx, ky, wx, wy, d, P.nu); s[5] = r * sk; s[6] = r * sw
    elseif mode === :sa
        _, _, sk = sa_c(k, ux, uy, vx, vy, kx, ky, d, P.nu); s[5] = r * sk
    end
    s
end

# =====================================================================================================================================
# Manufactured fields. phi = c0 + lx (x - 1/2) + ly (y - 1/2) + cx sin(ax x + bx) + cy cos(ay y + by) + cxy cos(axy x y + bxy).
struct Term
    c0::Float64; lx::Float64; ly::Float64; cx::Float64; ax::Float64; bx::Float64; cy::Float64; ay::Float64; by::Float64; cxy::Float64; axy::Float64; bxy::Float64
end
phi(t::Term, x, y) = t.c0 + t.lx * (x - 0.5) + t.ly * (y - 0.5) + t.cx * sin(t.ax * x + t.bx) + t.cy * cos(t.ay * y + t.by) + t.cxy * cos(t.axy * x * y + t.bxy)
const T0 = Term(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0)
# liquid (terms a, b, f): density about 1 (+-0.012), velocity (0.62, 0.45) U (+-0.12 U each)
const RHO_LIQ = Term(1.0, 0, 0, 0.005, 0.75pi, 0.3, 0.004, 1.00pi, -0.4, 0.003, 1.25pi, 0.2)
const RHO_W2 = Term(1.0, 0, 0, 0.005, 0.75pi, 0.3, 0.004, 1.00pi, 0.0, 0.003, 1.25pi, 0.0)     # d/dy = 0 at y = 0 (the wall control)
const U_LIQ = Term(0.62, 0, 0, 0.05, 0.67pi, 0.5, 0.04, 1.10pi, 0.1, 0.03, 0.90pi, -0.3)
const V_LIQ = Term(0.45, 0, 0, 0.04, 0.80pi, -0.2, 0.05, 0.95pi, 0.6, 0.03, 1.10pi, 0.4)
# turbulent mean flow (terms c, d): a shear du/dy 0.3 U so that the vorticity keeps one sign (SA's |Omega|)
const U_TRB = Term(0.55, 0, 0.30, 0.03, 0.67pi, 0.5, 0.025, 1.10pi, 0.1, 0.015, 0.90pi, -0.3)
const V_TRB = Term(0.42, 0, 0, 0.02, 0.80pi, -0.2, 0.05, 0.95pi, 0.6, 0.015, 1.10pi, 0.4)
const NT_SA = Term(20.0, 0, 0, 3.0, 0.80pi, 0.2, 2.5, 0.90pi, -0.3, 1.5, 1.00pi, 0.1)          # nt / nu
const K_SST = Term(1.0, 0, 0.30, 0.04, 0.80pi, 0.2, 0.04, 0.90pi, -0.3, 0.02, 1.00pi, 0.1)     # k / k0
const W_SST = Term(1.0, 0, -0.25, 0.02, 0.70pi, -0.4, 0.04, 1.00pi, 0.5, 0.0, 0.0, 0.0)        # omega / w0
const K0_SST = 3.9e-3; const W0_SST = 1.0
# mixture (term e): pressure over p_v and composition
const P_COND = Term(1.70, 0, 0, 0.12, 0.75pi, 0.3, 0.10, 1.00pi, -0.4, 0.06, 1.25pi, 0.2)
const P_EVAP = Term(0.60, 0, 0, 0.08, 0.75pi, 0.3, 0.06, 1.00pi, -0.4, 0.04, 1.25pi, 0.2)
const A_COND = Term(0.005, 0, 0, 0.0012, 0.90pi, 0.1, 0.0010, 0.70pi, -0.7, 0.0006, 1.20pi, 0.5)
const A_EVAP = Term(0.0015, 0, 0, 0.0003, 0.90pi, 0.1, 0.00025, 0.70pi, -0.7, 0.00015, 1.20pi, 0.5)
const U_COND = Term(0.42, 0, 0, 0.03, 0.67pi, 0.5, 0.025, 1.10pi, 0.1, 0.015, 0.90pi, -0.3)
const V_COND = Term(0.32, 0, 0, 0.025, 0.80pi, -0.2, 0.03, 0.95pi, 0.6, 0.015, 1.10pi, 0.4)
const U_EVAP = Term(0.22, 0, 0, 0.015, 0.67pi, 0.5, 0.012, 1.10pi, 0.1, 0.008, 0.90pi, -0.3)
const V_EVAP = Term(0.20, 0, 0, 0.012, 0.80pi, -0.2, 0.015, 0.95pi, 0.6, 0.008, 1.10pi, 0.4)

"""A test case: the solver's mode, the parameters, the pinned sides (:W, :E, :S, :N; a side not listed is under test with the solver's own
closure) and the fields. term: the label of the registration (a ... f)."""
struct MCase
    name::String; term::String; mode::Symbol; Re::Float64; alpha::Float64; pinned::Vector{Symbol}; field::Symbol; wd::Symbol; topkind::UInt8
end
const CASES = Dict(
    "a_euler" => MCase("a_euler", "a", :euler, Inf, 0.0, [:W, :E, :S, :N], :liq, :none, 0x00),
    "b_lam"   => MCase("b_lam", "b", :lam, 20.0, 0.0, [:W, :E, :S, :N], :liq, :none, 0x00),
    "c_sa"    => MCase("c_sa", "c", :sa, 1000.0, 0.0, [:W, :E, :S, :N], :sa, :sa, 0x00),
    "d_sst"   => MCase("d_sst", "d", :sst, 1000.0, 0.0, [:W, :E, :S, :N], :sst, :sst, 0x00),
    "e_cond"  => MCase("e_cond", "e", :lam, 100.0, 0.0, [:W, :E, :S, :N], :cond, :none, 0x00),
    "e_evap"  => MCase("e_evap", "e", :lam, 100.0, 0.0, [:W, :E, :S, :N], :evap, :none, 0x00),
    "f_wall1" => MCase("f_wall1", "f", :lam, 20.0, 0.0, [:W, :E, :N], :wall1, :none, 0x00),
    "f_wall2" => MCase("f_wall2", "f", :lam, 20.0, 0.0, [:W, :E, :N], :wall2, :none, 0x00),
    "f_far"   => MCase("f_far", "f", :euler, Inf, 26.74, [:W, :E, :S], :far, :none, 0x01),
    "f_out"   => MCase("f_out", "f", :euler, Inf, 0.0, [:W, :S, :N], :out, :none, 0x00),
    "f_slip"  => MCase("f_slip", "f", :euler, Inf, 0.0, [:W, :E, :S], :slip, :none, 0x00),     # (the frictionless outer wall at y = 1)
    # mesh chsyn: the synthetic C+H mesh; the wake cut native (g_cut_*) or its two strip rows pinned (g_if_*: the strip-to-leg interface)
    "g_cut_euler" => MCase("g_cut_euler", "f", :euler, Inf, 0.0, [:CH], :liq, :none, 0x01),
    "g_cut_lam"   => MCase("g_cut_lam", "f", :lam, 20.0, 0.0, [:CH], :liq, :none, 0x01),
    "g_if_euler"  => MCase("g_if_euler", "f", :euler, Inf, 0.0, [:CHIF], :liq, :none, 0x01),
    "g_if_lam"    => MCase("g_if_lam", "f", :lam, 20.0, 0.0, [:CHIF], :liq, :none, 0x01))

"Wall distance used in the turbulence models (box cases: a manufactured smooth field written into G.wd)."
dist_ms(cs::MCase, x, y) = cs.wd === :sa ? 0.5 + 0.5 * y : cs.wd === :sst ? 0.6 + 0.6 * y : one(y)

"""The manufactured unknowns (rho, u, v, a, k-or-nt, omega) at (x, y), generic in the number type."""
function fields(cs::MCase, P::Par, x, y)
    U = P.U; f = cs.field
    if f === :liq || f === :wall1 || f === :wall2 || f === :far || f === :out || f === :slip
        r = phi(f === :wall2 ? RHO_W2 : RHO_LIQ, x, y); u = U * phi(U_LIQ, x, y); v = U * phi(V_LIQ, x, y)
        if f === :wall1 || f === :wall2                                  # no slip at y = 0: u = v = 0 there
            wy = y * (2 - y); u = u * wy; v = v * wy
        elseif f === :far                                                # the far field's incoming invariant: v - v_inf = (p - p_inf)/Z at y = 1
            Z = sqrt(P.a2m); r1 = phi(RHO_LIQ, x, one(y)); p1 = eos_c(P, r1, zero(r1)); v1 = U * phi(V_LIQ, x, one(y))
            v = v + (P.vinf + (p1 - P.pref) / Z - v1) * (y * y * y * y)
        elseif f === :out                                                # the outlet's pressure: p = p_ref (rho = 1, a = 0) at x = 1
            r = 1 + 2 * (1 - x) * (r - 1)
        elseif f === :slip                                               # the slip face at y = 1: u_n = v = 0 there
            v = v * (1 - y * y)
        end
        return r, u, v, zero(r), zero(r), one(r)                         # a = 0, k = 0, omega = 1 (turbulence rows pinned)
    elseif f === :sa
        r = phi(RHO_LIQ, x, y); u = U * phi(U_TRB, x, y); v = U * phi(V_TRB, x, y)
        return r, u, v, zero(r), P.nu * phi(NT_SA, x, y), zero(r) + P.winf
    elseif f === :sst
        r = phi(RHO_LIQ, x, y); u = U * phi(U_TRB, x, y); v = U * phi(V_TRB, x, y)
        return r, u, v, zero(r), K0_SST * phi(K_SST, x, y), W0_SST * phi(W_SST, x, y)
    elseif f === :cond || f === :evap
        p = P.pv * phi(f === :cond ? P_COND : P_EVAP, x, y); a = phi(f === :cond ? A_COND : A_EVAP, x, y); r = rho_of_c(P, p, a)
        u = U * phi(f === :cond ? U_COND : U_EVAP, x, y); v = U * phi(f === :cond ? V_COND : V_EVAP, x, y)
        return r, u, v, a, zero(r), one(r)
    end
    error("unknown field $f")
end

"Exact source (per unit volume) of the six rows at (x, y): div F(q_ex) - S(q_ex) by nested duals."
function source_at(cs::MCase, P::Par, x::Float64, y::Float64)
    X = MD(MD(x, 1.0, 0.0), MD(1.0, 0.0, 0.0), MD(0.0, 0.0, 0.0)); Y = MD(MD(y, 0.0, 1.0), MD(0.0, 0.0, 0.0), MD(1.0, 0.0, 0.0))
    r, u, v, a, k, w = fields(cs, P, X, Y); d = dist_ms(cs, X, Y)
    dd = d isa MD ? d.v : MD(Float64(d), 0.0, 0.0)
    fx, fy = cflux(P, cs.mode, r.v, u.v, v.v, a.v, k.v, w.v, u.x, u.y, v.x, v.y, k.x, k.y, w.x, w.y, dd)
    s = csource(P, cs.mode, mval(r), mval(u), mval(v), mval(a), mval(k), mval(w), mval(u.x), mval(u.y), mval(v.x), mval(v.y),
        mval(k.x), mval(k.y), mval(w.x), mval(w.y), mval(d))
    ntuple(m -> (cs.mode === :sa && m == 6) ? 0.0 : fx[m].x + fy[m].y - s[m], 6)   # (SA: row 6 is the solver's trivial row (omega - omega_inf) U V)
end
"Exact unknowns and their gradients at a point (first-level duals)."
state_at(cs::MCase, P::Par, x, y) = fields(cs, P, MD(x, 1.0, 0.0), MD(y, 0.0, 1.0))

# =====================================================================================================================================
# Meshes: the unit square mapped smoothly (flat sides; nested families N = 32, 64, ...). Index orientation as the solver's C mesh: j = 1 the
# "wall" row (box: y = 0), j = NJ + 1 the outer row (y = 1), i = 1 and NI + 1 the outlet columns (x = 0, x = 1).
const STRETCH_X = -1.2   # x = (e^(b xi) - 1)/(e^b - 1): spacing ratio 3.3 (fine at x = 1)
const STRETCH_Y = 1.5    # y likewise: spacing ratio 4.5 (fine at y = 0)
const CURVE_A = 0.04     # curved: x += A sin(pi x) sin(2 pi y), y += A sin(2 pi x) sin(pi y): grid lines tilted by up to 16 deg, non-orthogonal by up to ~30 deg
str(s, b) = (exp(b * s) - 1) / (exp(b) - 1)
function box_nodes(fam::Symbol, N::Int)
    X = zeros(N + 1, N + 1); Y = zeros(N + 1, N + 1)
    for j in 1:N+1, i in 1:N+1
        xi = (i - 1) / N; et = (j - 1) / N
        if fam === :uniform
            x = xi; y = et
        elseif fam === :stretched
            x = str(xi, STRETCH_X); y = str(et, STRETCH_Y)
        elseif fam === :curved
            xs = str(xi, STRETCH_X); ys = str(et, STRETCH_Y)
            x = xs + CURVE_A * sin(pi * xs) * sin(2pi * ys); y = ys + CURVE_A * sin(2pi * xs) * sin(pi * ys)
        else
            error("unknown mesh family $fam")
        end
        X[i, j] = x; Y[i, j] = y
    end
    X, Y
end

# =====================================================================================================================================
mutable struct Setup
    cs::MCase; P::Par; C::Cav; N::Int
    qex::Array{Float64,3}; Sh::Array{Float64,3}; pin::BitArray{3}; pscale::Array{Float64,3}
    solved::BitMatrix; subsets::Dict{String,BitMatrix}
end

"""Build the solver's case (Par, Geo, Cav) and the exact data on a level N: a box of N x N cells, or (mesh chsyn) the synthetic C+H mesh at
the multiplier N of its base sizes."""
function build(cs::MCase, fam::Symbol, N::Int; venkat=1000.0)
    SA_ON[] = cs.mode === :sa                                            # (read by derive!: the free-stream nt)
    P = make_par(; sigma=1.0, alpha_deg=cs.alpha, Re=cs.Re, venkat=Float64(venkat))
    cs.mode in (:euler, :lam) && (P.kinf = 0.0; P.winf = 1.0)            # (the far field's turbulence = the pinned k = 0, omega = 1; Re = Inf gives omega_inf = Inf)
    if fam === :chsyn
        X, Y, NIW, NIF, NH = chsyn_nodes(N)
        G = Geo(X, Y, NIW, NIF, ch_kind(fill(0x01, size(X, 1) - 1), NH))  # (the solver's C+H geometry: geo_ch)
    else
        X, Y = box_nodes(fam, N)
        G = Geo(X, Y, 0, N, fill(cs.topkind, N))
        for j in 1:N, i in 1:N; G.wd[i, j] = Float64(dist_ms(cs, G.xc[i, j], G.yc[i, j])); end
    end
    C = Cav(G, P)
    NI, NJ = G.NI, G.NJ
    qex = zeros(NQ, NI, NJ)
    for j in 1:NJ, i in 1:NI
        st = (G.NH > 0 && G.dum[i, j]) ? (1.0, P.uinf, P.vinf, 0.0, P.kinf, P.winf) : fields(cs, P, G.xc[i, j], G.yc[i, j])   # (C+H dummy cells: the solver's trivial state)
        for m in 1:NQ; qex[m, i, j] = Float64(st[m]); end
    end
    Sh = cell_sources(cs, P, X, Y)
    pin = falses(NQ, NI, NJ)
    pc = fam === :chsyn ? pin_ch(cs, G) : nothing
    ring(i, j) = pc !== nothing ? pc[i, j] : (:W in cs.pinned && i <= 2) || (:E in cs.pinned && i > NI - 2) || (:S in cs.pinned && j <= 2) || (:N in cs.pinned && j > NJ - 2)
    for j in 1:NJ, i in 1:NI
        ring(i, j) && (pin[:, i, j] .= true)
        cs.mode in (:euler, :lam) && (pin[5, i, j] = true; pin[6, i, j] = true)   # the turbulence rows (k = 0, omega = 1) in laminar and inviscid cases
    end
    pscale = zeros(NQ, NI, NJ); for j in 1:NJ, i in 1:NI, m in 1:NQ; pscale[m, i, j] = P.U * G.vol[i, j]; end
    solved = BitMatrix([!pin[1, i, j] for i in 1:NI, j in 1:NJ])
    Setup(cs, P, C, N, qex, Sh, pin, pscale, solved, fam === :chsyn ? subsets_ch(G, solved) : subsets_box(cs, N, solved))
end

# =====================================================================================================================================
# a synthetic C+H mesh in the solver's index space (geo_ch). The C block is parabolic coordinates x + i y = (xi + i eta)^2 / 2 (conformal,
# orthogonal) for eta0 <= eta <= etam: the body is the parabola eta = eta0 between xi = -xiT and xiT (lower surface, nose at x = -eta0^2/2,
# upper surface), the two legs are the same parabola beyond the corners (|xi| > xiT), the far boundary eta = etam, the outlets xi = -+xim.
# The strip (the H block) fills each wake column between its leg node and the centre line y = 0 with NH uniform rows (node row 1 on the
# centre line: the wake cut; row NH + 1 the leg); the base is the straight segment from the corner (x_TE, -+xiT eta0) to (x_TE, 0). Node
# columns are mirror images across y = 0 (partner NI + 1 - i, as the solver's cut assumes). The strip's lines meet the C block's at the
# leg with a kink (straight vertical strip lines against curved coordinate lines): the strip-to-leg interface of the solver's C+H mesh.
const CH_ETA0 = 0.15; const CH_XIT = 1.4; const CH_XIM = 2.0; const CH_ETAM = 1.0
function chsyn_nodes(L::Int)
    NIW = 12L; NIF = 56L; NJc = 18L; NH = 3L; NI = 2NIW + NIF; NJ = NH + NJc
    X = zeros(NI + 1, NJ + 1); Y = zeros(NI + 1, NJ + 1)
    xi(i) = i <= NIW + 1 ? -CH_XIM + (CH_XIM - CH_XIT) * (i - 1) / NIW :
            i <= NIW + NIF + 1 ? -CH_XIT + 2CH_XIT * (i - 1 - NIW) / NIF : CH_XIT + (CH_XIM - CH_XIT) * (i - 1 - NIW - NIF) / NIW
    for jc in 0:NJc, i in 1:NI+1
        s = xi(i); e = CH_ETA0 + (CH_ETAM - CH_ETA0) * jc / NJc
        X[i, NH+1+jc] = 0.5 * (s * s - e * e); Y[i, NH+1+jc] = s * e
    end
    for J in 1:NH, i in 1:NI+1
        X[i, J] = X[i, NH+1]
        Y[i, J] = (i <= NIW + 1 || i >= NIW + NIF + 1) ? Y[i, NH+1] * (J - 1) / NH : Y[i, NH+1]   # strip rows; the dummies' nodes on the wall node above
    end
    X, Y, NIW, NIF, NH
end
"""Pinned cells on the C+H mesh: every cell within two face steps of a cell that reads a ghost of the solver's boundaries (the cells beside a
wall face: foil and base; the outer row; the two outlet columns), so that no solved residual reads a wall, far-field or outlet ghost;
the dummy cells; and for [:CHIF] also the two strip rows at the wake cut (so that no solved residual reads the cut's partner exchange)."""
function pin_ch(cs::MCase, G)
    NI, NJ, NIW, NIF = G.NI, G.NJ, G.NIW, G.NIF; wake(i) = i <= NIW || i > NIW + NIF
    l1 = falses(NI, NJ)
    for (i, j, _, _) in G.walls; l1[i, j] = true; end
    l1[:, NJ] .= true; l1[1, :] .= true; l1[NI, :] .= true
    pin = copy(l1)
    for j in 1:NJ, i in 1:NI
        l1[i, j] || continue
        for (di, dj) in ((1, 0), (-1, 0), (0, 1), (0, -1))
            ii = i + di; jj = j + dj
            if jj == 0
                wake(i) && (pin[NI+1-i, 1] = true)                     # the neighbour across the cut
            elseif 1 <= ii <= NI && 1 <= jj <= NJ
                pin[ii, jj] = true
            end
        end
    end
    pin .|= G.dum
    if :CHIF in cs.pinned
        for j in 1:2, i in 1:NI; wake(i) && (pin[i, j] = true); end
    end
    pin
end
"""Cell subsets on the C+H mesh: solved; strip (rows 1..NH of the wake columns); cut2 (the two strip rows at the cut); iface (rows NH - 1 ..
NH + 2 of the wake columns: the strip-to-leg interface); cblk (the C block beyond the interface rows)."""
function subsets_ch(G, solved)
    NI, NJ, NIW, NIF, NH = G.NI, G.NJ, G.NIW, G.NIF, G.NH; wake(i) = i <= NIW || i > NIW + NIF
    Dict{String,BitMatrix}("solved" => copy(solved),
        "strip" => BitMatrix([wake(i) && j <= NH for i in 1:NI, j in 1:NJ]),
        "cut2" => BitMatrix([wake(i) && j <= 2 for i in 1:NI, j in 1:NJ]),
        "iface" => BitMatrix([wake(i) && NH - 1 <= j <= NH + 2 for i in 1:NI, j in 1:NJ]),
        "cblk" => BitMatrix([j > NH + 2 for i in 1:NI, j in 1:NJ]))
end

"V x cell average of the exact source: 4 x 4 Gauss points on the bilinear cell map."
function cell_sources(cs::MCase, P::Par, X, Y)
    NI = size(X, 1) - 1; NJ = size(X, 2) - 1; Sh = zeros(NQ, NI, NJ)
    gp = (-0.8611363115940526, -0.3399810435848563, 0.3399810435848563, 0.8611363115940526)
    gw = (0.3478548451374538, 0.6521451548625461, 0.6521451548625461, 0.3478548451374538)
    Threads.@threads for j in 1:NJ
        for i in 1:NI
            x1, x2, x3, x4 = X[i, j], X[i+1, j], X[i+1, j+1], X[i, j+1]; y1, y2, y3, y4 = Y[i, j], Y[i+1, j], Y[i+1, j+1], Y[i, j+1]
            acc = zeros(6)
            for (b, eta) in enumerate(gp), (aa, xi) in enumerate(gp)
                N1 = 0.25 * (1 - xi) * (1 - eta); N2 = 0.25 * (1 + xi) * (1 - eta); N3 = 0.25 * (1 + xi) * (1 + eta); N4 = 0.25 * (1 - xi) * (1 + eta)
                x = N1 * x1 + N2 * x2 + N3 * x3 + N4 * x4; y = N1 * y1 + N2 * y2 + N3 * y3 + N4 * y4
                dxdxi = 0.25 * (-(1 - eta) * x1 + (1 - eta) * x2 + (1 + eta) * x3 - (1 + eta) * x4)
                dxdet = 0.25 * (-(1 - xi) * x1 - (1 + xi) * x2 + (1 + xi) * x3 + (1 - xi) * x4)
                dydxi = 0.25 * (-(1 - eta) * y1 + (1 - eta) * y2 + (1 + eta) * y3 - (1 + eta) * y4)
                dydet = 0.25 * (-(1 - xi) * y1 - (1 + xi) * y2 + (1 + xi) * y3 + (1 - xi) * y4)
                wq = gw[aa] * gw[b] * (dxdxi * dydet - dxdet * dydxi)
                s = source_at(cs, P, x, y)
                for m in 1:6; acc[m] += wq * s[m]; end
            end
            for m in 1:6; Sh[m, i, j] = acc[m]; end
        end
    end
    Sh
end

"""Cell subsets (all fixed physical regions on nested levels; N a multiple of 8):
  solved  every cell not pinned;
  core    computational square (1/8, 7/8]^2: never touches a boundary (the gate's region for the pinned tests);
  coreb   the core extended to the side under test (the gate's region for the boundary tests);
  bnd2    the two cell rows at the side under test, within the core's range along it."""
function subsets_box(cs::MCase, N::Int, solved)
    s = Dict{String,BitMatrix}("solved" => copy(solved))
    lo = N ÷ 8; hi = 7N ÷ 8
    core = falses(N, N); core[lo+1:hi, lo+1:hi] .= true; s["core"] = core
    tested = setdiff([:W, :E, :S, :N], cs.pinned)
    if !isempty(tested)
        t = tested[1]; cb = copy(core); b2 = falses(N, N)
        t === :S && (cb[lo+1:hi, 1:hi] .= true; b2[lo+1:hi, 1:2] .= true)
        t === :N && (cb[lo+1:hi, lo+1:N] .= true; b2[lo+1:hi, N-1:N] .= true)
        t === :W && (cb[1:hi, lo+1:hi] .= true; b2[1:2, lo+1:hi] .= true)
        t === :E && (cb[lo+1:N, lo+1:hi] .= true; b2[N-1:N, lo+1:hi] .= true)
        s["coreb"] = cb; s["bnd2"] = b2
    end
    s
end

# =====================================================================================================================================
"G(q) = residual!(q) - S_h with the pinned rows replaced by (q - q_ex) U V."
function forced!(G::Array{Float64,3}, S::Setup, q::Array{Float64,3})
    residual!(G, q, S.C.wf, S.C.G, S.C.P)
    pin = S.pin; qex = S.qex; Sh = S.Sh; ps = S.pscale
    @inbounds for k in eachindex(G)
        G[k] = pin[k] ? (q[k] - qex[k]) * ps[k] : G[k] - Sh[k]
    end
    G
end
"""The solver's exact Jacobian restricted to the free unknowns. The rows and columns of pinned unknowns are removed: those unknowns stay at
q_ex (their rows are (q - q_ex) U V, so their Newton update is zero), and the reduced matrix keeps the structurally symmetric pattern of
the interior stencil (a full matrix with diagonal pinned rows made UMFPACK's factorisation at 256^2 take over 8 minutes)."""
function free_jac(S::Setup, q::Array{Float64,3}, free::Vector{Int})
    J = jacobian(S.C, q)
    J[free, free]
end

"""UMFPACK's controls for the reduced matrix: the symmetric strategy (the solver's lustrategy=3: the automatic choice takes the unsymmetric
strategy on a pattern whose upwind entries are missing on one side, many times slower; cav_lin.jl 1564-1566) and the ordering of the
environment variable MADE_UP_ORDERING (0: UMFPACK's default AMD, 3: METIS; default 3: at 256^2 the reduced matrix factorises in 107 s with METIS)."""
function lu_control()
    c = SparseArrays.UMFPACK.get_umfpack_control(Float64, Int); c[6] = 3
    o = parse(Int, get(ENV, "MADE_UP_ORDERING", "3")); o > 0 && (c[SparseArrays.UMFPACK.JL_UMFPACK_ORDERING] = o)
    c
end

"Solve G(q) = 0 from q_ex: Newton on the free unknowns with the solver's exact Jacobian, kept while the contraction is fast, refreshed when it is slow."
function solve_forced(S::Setup; maxit=20, verbose=true)
    q = copy(S.qex); G = similar(q); t0 = time()
    free = findall(!, vec(S.pin))
    J = free_jac(S, q, free); tJ = time() - t0
    F = lu(J; control=lu_control()); tF = time() - t0 - tJ
    verbose && @printf("    Jacobian %d free unknowns of %d, %d nonzeros (%.1f s), LU %.1f s\n", length(free), length(q), nnz(J), tJ, tF)
    F0 = F; J = nothing
    sc = varscale(S); hist = Float64[]; last = Inf; nfact = 1; vol = S.C.G.vol
    forced!(G, S, q)
    for it in 1:maxit
        dq = zeros(size(q)); dq[free] .= F \ G[free]; q .-= dq
        st = maximum(maximum(abs, view(dq, m, :, :)) / sc[m] for m in 1:NQ); push!(hist, st)
        forced!(G, S, q)
        rr = maximum(abs(G[m, i, j]) / vol[i, j] for m in 1:NQ, i in axes(G, 2), j in axes(G, 3))
        verbose && (@printf("    it %2d  max|G/V| %.3e  max|dq|/scale %.3e\n", it, rr, st); flush(stdout))
        st < 1e-13 && break
        if it >= 2 && st > 0.2 * last
            st < 1e-11 && break
            nfact >= 4 && break
            F = lu(free_jac(S, q, free); control=lu_control()); nfact += 1
            verbose && println("    slow contraction: Jacobian refreshed")
        end
        last = st
    end
    rr = maximum(abs(G[m, i, j]) / vol[i, j] for m in 1:NQ, i in axes(G, 2), j in axes(G, 3))
    (; q, hist, nfact, seconds=time() - t0, resid=rr, F0, free)
end
"A scale per unknown for the Newton test (the field's size)."
function varscale(S::Setup)
    sc = [1.0, S.P.U, S.P.U, 0.0, 0.0, 0.0]
    for (m, fl) in ((4, 1e-3), (5, 1e-4), (6, 1e-2)); sc[m] = max(maximum(abs, view(S.qex, m, :, :)), fl); end
    sc
end

# =====================================================================================================================================
const VARS = ("rho", "u", "v", "a", "k", "w")
varname(cs::MCase, m) = cs.mode === :sa && m == 5 ? "nt" : VARS[m]
"Norms (L1, L2 volume-weighted means; Linf) of E (NQ, NI, NJ) per unknown over a cell mask."
function norms(E::AbstractArray{Float64,3}, vol, mask)
    out = Vector{NTuple{3,Float64}}(undef, size(E, 1))
    for m in axes(E, 1)
        a1 = 0.0; a2 = 0.0; ai = 0.0; vs = 0.0
        @inbounds for j in axes(vol, 2), i in axes(vol, 1)
            mask[i, j] || continue
            e = abs(E[m, i, j]); w = vol[i, j]
            a1 += e * w; a2 += e * e * w; ai = max(ai, e); vs += w
        end
        out[m] = (a1 / vs, sqrt(a2 / vs), ai)
    end
    out
end
"The unknowns whose rows are solved (not pinned everywhere) in this case."
active(S::Setup) = [m for m in 1:NQ if any(S.pin[m, i, j] == false for i in axes(S.pin, 2), j in axes(S.pin, 3)) &&
                    !(S.cs.mode === :sa && m == 6) && !(m == 4 && maximum(abs, view(S.qex, 4, :, :)) == 0)]

function writerows(io, tag, fam, S::Setup, test, E, h, its, resid, secs; ms=active(S))
    for (name, mask) in sort(collect(S.subsets); by=first)
        any(mask .& S.solved) || continue
        nr = norms(E, S.C.G.vol, mask .& S.solved)
        for m in ms
            @printf(io, "%s,%s,%d,%d,%.6e,%s,%s,%s,%s,%s,%.6e,%.6e,%.6e,%d,%.3e,%.1f\n", tag, fam, S.N, ncell(S.C), h, S.cs.name, S.cs.term, test, name,
                varname(S.cs, m), nr[m][1], nr[m][2], nr[m][3], its, resid, secs)
        end
    end
end
"The subsets printed in the log (all are in the CSV): core first when there is one; trunc: core and coreb only."
logsubs(S::Setup, short::Bool) = (o = short ? ("core", "coreb", "solved", "strip", "cut2", "iface", "cblk") : ("core", "solved", "coreb", "bnd2", "strip", "cut2", "iface", "cblk");
    l = [s for s in o if haskey(S.subsets, s) && any(S.subsets[s] .& S.solved)]; short && haskey(S.subsets, "core") ? [s for s in l if s in ("core", "coreb")] : l)
logline(S::Setup, test, sub, E) = (ms = active(S); nr = norms(E, S.C.G.vol, S.subsets[sub] .& S.solved);
    @sprintf("  %-6s %-6s L2 %s   Linf %s", test, sub, join([@sprintf("%s %.3e", varname(S.cs, m), nr[m][2]) for m in ms], " "), join([@sprintf("%.3e", nr[m][3]) for m in ms], " ")))

# =====================================================================================================================================
# Design check (no error is computed): the side of every switch of the solver's operator at the exact state, with margins.
function design_check(S::Setup)
    P = S.P; G = S.C.G; cs = S.cs; NI, NJ = G.NI, G.NJ
    un_min = Inf; mb_lo = Inf; mb_hi = -Inf; mmax = 0.0; nface = 0
    for (fi, nI, nJ) in ((true, NI + 1, NJ), (false, NI, NJ + 1)), j in 1:nJ, i in 1:nI
        if fi
            sx, sy = G.Six[i, j], G.Siy[i, j]; xf = 0.5 * (G.X[i, j] + G.X[i, j+1]); yf = 0.5 * (G.Y[i, j] + G.Y[i, j+1])
        else
            sx, sy = G.Sjx[i, j], G.Sjy[i, j]; xf = 0.5 * (G.X[i, j] + G.X[i+1, j]); yf = 0.5 * (G.Y[i, j] + G.Y[i+1, j])
        end
        st = fields(cs, P, xf, yf); r, u, v, a = Float64.(st[1:4]); sm = hypot(sx, sy)
        _, c2 = eos(P, r, a); un = (u * sx + v * sy) / sm
        if cs.field in (:wall1, :wall2) && yf < 0.1; continue; end          # no-slip: the flux vanishes at the wall (switch near zero there, recorded)
        un_min = min(un_min, un / P.U); mb = un * un / c2 / P.minf2; mb_lo = min(mb_lo, mb); mb_hi = max(mb_hi, mb); mmax = max(mmax, abs(un) / sqrt(c2)); nface += 1
    end
    @printf("    faces (%d): min u_n/U %.3f (>0: one upwind side); Mb2/Minf2 in [%.3f, %.3f] (<1 or >1 throughout: one cut-off branch); max |M| %.3f\n",
        nface, un_min, mb_lo, mb_hi, mmax)
    pmin = Inf; pmax = -Inf; amin = Inf; amax = -Inf; rmin = Inf; rmax = -Inf; cmin = Inf; cmax = -Inf
    t = Dict{String,Vector{Float64}}()
    rec(k, x) = (v = get!(t, k, [Inf, -Inf]); v[1] = min(v[1], x); v[2] = max(v[2], x))
    for j in 1:NJ, i in 1:NI
        x = G.xc[i, j]; y = G.yc[i, j]
        r, u, v, a, k, w = state_at(cs, P, x, y); d = Float64(dist_ms(cs, x, y))
        rv_, av_ = r.v, a.v; p, c2 = eos(P, rv_, av_)
        pmin = min(pmin, p / P.pv); pmax = max(pmax, p / P.pv); amin = min(amin, av_); amax = max(amax, av_); rmin = min(rmin, rv_); rmax = max(rmax, rv_)
        cmin = min(cmin, sqrt(c2)); cmax = max(cmax, sqrt(c2))
        if cs.mode === :sst
            kk, kx, ky = vxy(k); ww, wx, wy = vxy(w); ux, uy = u.x, u.y; vx, vy = v.x, v.y
            S2 = 2 * (ux^2 + vy^2) + (uy + vx)^2; Sm = sqrt(S2); gkw = kx * wx + ky * wy
            ta = sqrt(kk) / (0.09 * ww * d); tb = 500 * P.nu / (d^2 * ww)
            arg2 = min(max(2 * ta, tb), 4.0); F2 = tanh(arg2^2)
            rec("t1 branch: sqrt(k)/(b* w d) over 500 nu/(d^2 w) (>1)", ta / tb); rec("arg1 = sqrt(k)/(b* w d) (<4)", ta)
            rec("grad k . grad w (<0: CD at its floor)", gkw); rec("arg2 (<4)", 2 * ta)
            rec("a1 w / (S F2) (>1: nu_t = k/w)", 0.31 * ww / (Sm * F2)); rec("nu_t S^2 / (10 b* k w) (<1)", (kk / ww) * S2 / (0.9 * kk * ww))
            rec("S^2 / (0.9 w^2 max(1, S F2/(a1 w))) (<1)", S2 / ((10 * 0.09 / 0.31) * ww * max(0.31 * ww, Sm * F2))); rec("F1", tanh(ta^4)); rec("nu_t / nu", kk / ww / P.nu)
        elseif cs.mode === :sa
            nt, nx_, ny_ = vxy(k); ux, uy = u.x, u.y; vx, vy = v.x, v.y
            chi = nt / P.nu; fv1 = chi^3 / (chi^3 + CV1^3); fv2 = 1 - chi / (1 + chi * fv1); om = uy - vx
            kd2 = KAP^2 * d^2; Sb = nt * fv2 / kd2; St = abs(om) + Sb
            rec("nt / nu", chi); rec("uy - vx over U (one sign)", om / P.U); rec("(Sb + cv2 |Om|) / |Om| (>0: main S-tilde branch)", (Sb + CV2 * abs(om)) / abs(om))
            rec("r = nt / (St k^2 d^2) (<10)", nt / (St * kd2)); rec("nu_t / nu", nt * fv1 / P.nu)
        end
    end
    @printf("    cells: p/p_v in [%.3f, %.3f]; a in [%.3e, %.3e]; rho in [%.5f, %.5f]; c in [%.4f, %.4f] (U %.4f)\n", pmin, pmax, amin, amax, rmin, rmax, cmin, cmax, P.U)
    for (k, v) in sort(collect(t); by=first); @printf("    %-58s [%.4g, %.4g]\n", k, v[1], v[2]); end
    nothing
end

# =====================================================================================================================================
# Consistency checks (key check=1)
function consistency_checks(S::Setup)
    P = S.P; worst = zeros(6)
    for t in 1:300
        # liquid and mixture states; random gradients
        a = rand() < 0.3 ? 0.0 : 0.01 * rand(); p = P.pv * (0.3 + 2rand()); a == 0 && (p = P.pref * (0.5 + rand()))
        rho = rho_of(P, p, a); p1, _ = eos(P, rho, a)
        worst[1] = max(worst[1], abs(eos_c(P, rho, a) - p1) / P.pv, abs(rho_of_c(P, p, a) - rho))
        worst[2] = max(worst[2], abs(merkle_c(P, rho, a, p1) - merkle(P, rho, a, p1)) / max(abs(merkle(P, rho, a, p1)), 1e-30))
        g = 0.1 * (rand(8) .- 0.5); k = 1e-3 * (0.5 + rand()); w = 0.5 + rand(); d = 0.3 + rand(); nu = 1e-4 * (0.5 + rand())
        o1 = sst_cell(P, rho, k, w, g..., d, 1.0, false, nu, true, 1.0); o2 = sst_c(rho, k, w, g..., d, nu)
        worst[3] = max(worst[3], maximum(abs(o1[m] - o2[m]) / max(abs(o1[m]), 1e-30) for m in 1:5))
        nt = nu * 40 * rand()
        o1 = sa_cell(P, rho, nt, g[1], g[2], g[3], g[4], g[5], g[6], d, 1.0, false, nu, 1.0); o2 = sa_c(nt, g[1], g[2], g[3], g[4], g[5], g[6], d, nu)
        worst[4] = max(worst[4], abs(o1[1] - o2[1]) / max(abs(o1[1]), 1e-30), abs(o1[2] - (o2[2] - nu)) / max(abs(o1[2]), 1e-30), abs(o1[4] - o2[3]) / max(abs(o1[4]), 1e-30))
        u = P.U * (rand() - 0.5); v = P.U * (rand() - 0.5); th = 2pi * rand(); nx = cos(th); ny = sin(th); _, c2 = eos(P, rho, a)
        md, fx, fy, _ = ausm(P, rho, u, v, p1, c2, rho, u, v, p1, c2, nx, ny); un = u * nx + v * ny
        worst[5] = max(worst[5], abs(md - rho * un) / P.U, abs(fx - (rho * un * u + p1 * nx)) / P.qinf, abs(fy - (rho * un * v + p1 * ny)) / P.qinf)
    end
    @printf("  check 1: continuous model of this file against the solver's functions (max relative difference, 300 random states):\n")
    @printf("    eos/rho_of %.2e (absolute, in p_v / density)  merkle %.2e  sst_cell %.2e  sa_cell %.2e\n", worst[1], worst[2], worst[3], worst[4])
    @printf("  check 2: AUSM+-up of two equal states against the Euler flux: %.2e (mass flux over U, momentum over q_inf)\n", worst[5])
    # uniform-flow preservation: a uniform liquid state, no ring pinned; the rows of mass and momentum of the interior
    q = zeros(size(S.qex)); q[1, :, :] .= 1.0; q[2, :, :] .= 0.6 * P.U; q[3, :, :] .= 0.4 * P.U; q[5, :, :] .= 0.0; q[6, :, :] .= 1.0
    R = residual(S.C, q); G = S.C.G; m3 = 0.0
    for j in 3:G.NJ-2, i in 3:G.NI-2, m in 1:3; m3 = max(m3, abs(R[m, i, j]) / G.vol[i, j]); end
    @printf("  check 3: uniform-flow preservation, interior rows 1-3: max |R/V| %.2e\n", m3)
    nothing
end

# =====================================================================================================================================
function main(args)
    tag = args[1]
    kv = Dict(split(a, '=')[1] => split(a, '=')[2] for a in args[2:end])
    cs = CASES[get(kv, "case", "a_euler")]; fam = Symbol(get(kv, "mesh", "curved"))
    levels = parse.(Int, split(get(kv, "levels", "32,64,128,256"), ','))
    venkat = parse(Float64, get(kv, "venkat", "1000"))
    tests = split(get(kv, "tests", "trunc,disc"), ','); check = get(kv, "check", "0") == "1"; dosplit = get(kv, "split", "0") in ("1", "2")
    outdir = joinpath(HERE, get(kv, "out", "results_made_up_flow")); mkpath(outdir); mkpath(joinpath(SCRATCH, "states"))
    @printf("made-up flow %s: case %s (term %s, mode %s, Re %.4g), mesh %s, levels %s, venkat K %.4g, tests %s; threads %d, BLAS %d; clock %s\n",
        tag, cs.name, cs.term, cs.mode, cs.Re, fam, string(levels), venkat, join(tests, ","), Threads.nthreads(), BLAS.get_num_threads(), string(Libc.strftime(time())))
    println("  residual from ", PORTFILE, "")
    csv = joinpath(outdir, tag * ".csv")
    "design" in tests || open(csv, "w") do io
        println(io, "tag,mesh,level,ncells,h,case,term,test,subset,var,L1,L2,Linf,newton_its,newton_resid,seconds")
    end
    for (il, N) in enumerate(levels)
        t0 = time()
        S = build(cs, fam, N; venkat)
        h = sqrt(sum(S.C.G.vol) / ncell(S.C))
        @printf("level %d: %d x %d cells, h %.4e, %d solved (setup %.1f s)\n", N, S.C.G.NI, S.C.G.NJ, h, count(S.solved), time() - t0); flush(stdout)
        check && il == 1 && consistency_checks(S)
        if "design" in tests
            design_check(S); continue
        end
        if "trunc" in tests
            t1 = time(); G = similar(S.qex); forced!(G, S, S.qex)
            tau = similar(G); for j in axes(G, 3), i in axes(G, 2), m in 1:NQ; tau[m, i, j] = S.pin[m, i, j] ? 0.0 : G[m, i, j] / S.C.G.vol[i, j]; end
            # the solver's sources and eddy viscosity at q_ex (its Work after the residual) against the exact point values
            W = S.C.wf; Esrc = zeros(NQ, S.C.G.NI, S.C.G.NJ); Enut = zeros(NQ, S.C.G.NI, S.C.G.NJ)
            for j in 1:S.C.G.NJ, i in 1:S.C.G.NI
                x = S.C.G.xc[i, j]; y = S.C.G.yc[i, j]; r, u, v, a, k, w = state_at(cs, S.P, x, y); d = S.C.G.wd[i, j]
                sx = csource(S.P, cs.mode, mval(r), mval(u), mval(v), mval(a), mval(k), mval(w), u.x, u.y, v.x, v.y, vxy(k)[2], vxy(k)[3], vxy(w)[2], vxy(w)[3], d)
                Esrc[4, i, j] = W.sq[i, j] - sx[4]; Esrc[5, i, j] = W.sk[i, j] - sx[5]; Esrc[6, i, j] = W.sw[i, j] - sx[6]
                if cs.mode === :sst
                    nut = sst_c(mval(r), mval(k), mval(w), u.x, u.y, v.x, v.y, vxy(k)[2], vxy(k)[3], vxy(w)[2], vxy(w)[3], d, S.P.nu)[1]; Enut[1, i, j] = W.nut[i+1, j+1] - nut
                elseif cs.mode === :sa
                    nut = sa_c(mval(k), u.x, u.y, v.x, v.y, vxy(k)[2], vxy(k)[3], d, S.P.nu)[1]; Enut[1, i, j] = W.nut[i+1, j+1] - nut
                end
            end
            open(csv, "a") do io
                writerows(io, tag, fam, S, "trunc", tau, h, 0, 0.0, time() - t1)
                cs.mode in (:sst, :sa) && writerows(io, tag, fam, S, "src", Esrc, h, 0, 0.0, 0.0; ms=(cs.mode === :sst ? [5, 6] : [5]))
                any(m -> m == 4, active(S)) && writerows(io, tag, fam, S, "src", Esrc, h, 0, 0.0, 0.0; ms=[4])
                cs.mode in (:sst, :sa) && writerows(io, tag, fam, S, "nut", Enut, h, 0, 0.0, 0.0; ms=[1])
            end
            for sub in logsubs(S, true); println(logline(S, "trunc", sub, tau)); end
            flush(stdout)
        end
        if "disc" in tests
            t1 = time()
            sol = solve_forced(S)
            E = sol.q .- S.qex
            open(csv, "a") do io; writerows(io, tag, fam, S, "disc", E, h, length(sol.hist), sol.resid, time() - t1); end
            for sub in logsubs(S, false); println(logline(S, "disc", sub, E)); end
            @printf("    max |a_h| where a_ex = 0: %.2e\n", all(iszero, view(S.qex, 4, :, :)) ? maximum(abs, view(sol.q, 4, :, :)) : 0.0)
            if dosplit
                G0 = similar(S.qex); forced!(G0, S, S.qex); g0 = vec(G0); fr = sol.free
                linsol(g) = (e = zeros(length(g)); e[fr] .= -(sol.F0 \ g[fr]); reshape(e, size(G0)))
                comps = Pair{String,Array{Float64,3}}["lin" => linsol(g0)]
                for m in active(S)
                    gm = zeros(length(g0)); gm[m:NQ:end] .= g0[m:NQ:end]
                    push!(comps, "lin_eq" * varname(cs, m) => linsol(gm))
                end
                if get(kv, "split", "0") == "2"
                    sv = S.solved; vol = S.C.G.vol; mr = sum(G0[1, :, :][sv]) / sum(vol[sv])
                    gu = zeros(size(G0)); gu[1, :, :] .= ifelse.(sv, mr .* vol, 0.0)
                    Eu = linsol(vec(gu)); push!(comps, "lin_rhomean" => Eu); push!(comps, "lin_rest" => comps[1][2] .- Eu)
                    @printf("    mean mass-row truncation per unit volume over the solved cells: %.4e\n", mr)
                end
                open(csv, "a") do io; for (cn, Ec) in comps; writerows(io, tag, fam, S, cn, Ec, h, 0, 0.0, 0.0); end; end
                for (cn, Ec) in comps; println(logline(S, cn, first(logsubs(S, true)), Ec)); end
            end
            serialize(joinpath(SCRATCH, "states", @sprintf("%s_L%d.jls", tag, N)), (; q=sol.q, qex=S.qex, hist=sol.hist, xc=S.C.G.xc, yc=S.C.G.yc, vol=S.C.G.vol))
        end
        @printf("level %d done in %.1f s\n", N, time() - t0); flush(stdout)
        S = nothing; GC.gc()
    end
    println("END ", tag, " clock ", Libc.strftime(time()))
end

if abspath(PROGRAM_FILE) == abspath(@__FILE__)
    main(ARGS)
end
