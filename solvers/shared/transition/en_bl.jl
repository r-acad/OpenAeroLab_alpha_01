# e^N transition from a RANS wall pressure distribution (4 Dec 2026; development notes section 119; the user: "Fix the laminar calculations so
# that they can be used for optimization"). The design route: the transition point of each surface from the RANS solution's own wall
# pressure, by a laminar integral boundary layer (Thwaites, with the local edge state of the compressible isentropic edge flow) and
# the e^N envelope of XFOIL (DAMPL: Drela and Giles 1987, the amplification rate of the Falkner-Skan profiles against Re_theta, with
# XFOIL's cubic onset ramp over log10 Re_theta within 0.08 of the critical value), N integrated from the stagnation point; transition
# where N reaches Ncrit, or at laminar separation (Thwaites lambda = -0.09) if that comes first; each located by linear interpolation
# between stations, so that it moves continuously with the pressure and the geometry. Imposed in the RANS as the smooth trip
# (build_metrics trip_upper / trip_lower). JXfoil's own transition point jumps between its stations (forward and backward differences
# differing 2-10x, a trial of 4 December 2026), so it cannot carry an optimiser's gradient; this reading can.
# Limitations: incompressible stability (Drela-Giles) with compressible edge properties (Thwaites with the local nu and ue): no
# compressible stabilisation of Tollmien-Schlichting waves (conservative at transonic speed: earlier transition), no crossflow,
# no free-stream turbulence beyond Ncrit.
#   en_transition(x, y, cp; mach, re, ncrit=9.0, tinf=300.0) with the wall faces in wall order (lower trailing edge -> nose -> upper
#   trailing edge): returns (upper=x/c, lower=x/c, how_upper, how_lower, stations=...) ("N" or "separation" or "none")

const _EN_G = 1.4
_sutherland(t, tinf) = (t)^1.5 * (tinf + 110.4) / (t * tinf + 110.4)        # mu / mu_inf for T / T_inf = t (T_inf in K)

"Thwaites' shear and shape functions (Cebeci and Bradshaw fits); lambda clamped to [-0.1, 0.25] for the correlations."
function _thwaites_H(lam)
    l = clamp(lam, -0.1, 0.25)
    l >= 0 ? 2.61 - 3.75l + 5.24l^2 : 2.088 + 0.0731 / (l + 0.14)
end

"XFOIL's envelope amplification rate dN/ds (DAMPL, with the 6.9 term 0.1 exp(-20/(H-1))) for shape factor H, momentum thickness th, Re_theta rt."
function _dampl(H, th, rt)
    (rt > 1 && th > 0) || return 0.0
    hmi = 1 / (max(H, 1.05) - 1)
    aa = 2.492 * hmi^0.43; bb = tanh(14hmi - 9.24); grcrit = aa + 0.7 * (bb + 1); gr = log10(rt); dgr = 0.08
    gr < grcrit - dgr && return 0.0
    rn = (gr - (grcrit - dgr)) / (2dgr); rfac = rn >= 1 ? 1.0 : 3rn^2 - 2rn^3
    ex = exp(-(3.87hmi - 2.52)^2); dadr = 0.028 * (H - 1) - 0.0345ex
    af = -0.05 + 2.7hmi - 5.5hmi^2 + 3.0hmi^3 + 0.1 * exp(-20hmi)
    af * dadr / th * rfac
end

"""Edge state of a wall station from its Cp (isentropic edge flow from the free stream): (ue / U_inf, nu_e / nu_inf)."""
function _edge(cp, mach, tinf)
    g = _EN_G; pr = max(1 + 0.5g * mach^2 * cp, 1e-6)                 # p / p_inf
    p0 = (1 + 0.5(g - 1) * mach^2)^(g / (g - 1))                      # p0 / p_inf
    me2 = max(((p0 / pr)^((g - 1) / g) - 1) / (0.5(g - 1)), 0.0)
    t = (1 + 0.5(g - 1) * mach^2) / (1 + 0.5(g - 1) * me2)             # T_e / T_inf
    ue = sqrt(me2 / mach^2 * t); rho = pr / t
    ue, _sutherland(t, tinf) / rho, me2
end

"""The laminar march along one surface: stations at arc length s (from the stagnation point, increasing), x positions xs, edge
velocity ue and kinematic viscosity nu (over the free stream's, chord 1, nu_inf = 1/Re). Returns (x_tr, how, N, lambda, H, Re_theta)."""
function _march(s, xs, ue, nu, re, ncrit)
    n = length(s); th2u6 = 0.0; Nv = zeros(n); lv = zeros(n); Hv = zeros(n); rtv = zeros(n); ax = zeros(n)
    sp = 0.0; up = 0.0; nup = nu[1]
    dudx(k) = k == 1 ? (ue[2] - ue[1]) / (s[2] - s[1]) : k == n ? (ue[n] - ue[n-1]) / (s[n] - s[n-1]) :
        ((ue[k+1] - ue[k]) / (s[k+1] - s[k]) * (s[k] - s[k-1]) + (ue[k] - ue[k-1]) / (s[k] - s[k-1]) * (s[k+1] - s[k])) / (s[k+1] - s[k-1])
    for k in 1:n
        th2u6 += 0.45 * 0.5 * (nup * up^5 + nu[k] * ue[k]^5) * (s[k] - sp) / re      # d(theta^2 ue^6)/ds = 0.45 nu ue^5
        th2 = th2u6 / max(ue[k], 1e-12)^6; th = sqrt(th2)
        lv[k] = th2 * dudx(k) / (nu[k] / re); Hv[k] = _thwaites_H(lv[k]); rtv[k] = ue[k] * th / (nu[k] / re)
        ax[k] = _dampl(Hv[k], th, rtv[k])
        k > 1 && (Nv[k] = Nv[k-1] + 0.5 * (ax[k] + ax[k-1]) * (s[k] - s[k-1]))
        sp = s[k]; up = ue[k]; nup = nu[k]
    end
    for k in 2:n
        if lv[k] < -0.09 && lv[k-1] >= -0.09 && xs[k] > 0.02                          # laminar separation (not the nose's first points)
            f = (lv[k-1] + 0.09) / (lv[k-1] - lv[k]); xsep = xs[k-1] + f * (xs[k] - xs[k-1])
            kN = findfirst(>=(ncrit), Nv[1:k])
            kN === nothing && return (xsep, "separation", Nv, lv, Hv, rtv)
            break
        end
        if Nv[k] >= ncrit
            f = (ncrit - Nv[k-1]) / (Nv[k] - Nv[k-1]); return (xs[k-1] + f * (xs[k] - xs[k-1]), "N", Nv, lv, Hv, rtv)
        end
    end
    (xs[n], "none", Nv, lv, Hv, rtv)
end

include(joinpath(@__DIR__, "en_xfoil.jl"))
function en_transition(x, y, cp; mach, re, ncrit=9.0, tinf=300.0, method=:xfoil)
    n = length(x); S = zeros(n)
    for k in 2:n; S[k] = S[k-1] + hypot(x[k] - x[k-1], y[k] - y[k-1]); end
    k0 = argmax(cp); k0 = clamp(k0, 2, n - 1)
    # the stagnation point: the vertex of the parabola through the largest Cp and its neighbours (continuous in the pressure)
    s1, s2, s3 = S[k0-1], S[k0], S[k0+1]; c1, c2, c3 = cp[k0-1], cp[k0], cp[k0+1]
    den = (s1 - s2) * (s1 - s3) * (s2 - s3); A = (s3 * (c2 - c1) + s2 * (c1 - c3) + s1 * (c3 - c2)) / den
    B = (s3^2 * (c1 - c2) + s2^2 * (c3 - c1) + s1^2 * (c2 - c3)) / den
    ss = A < 0 ? clamp(-B / (2A), s1, s3) : s2
    ed = [_edge(c, mach, tinf) for c in cp]; ue = getindex.(ed, 1); nu = getindex.(ed, 2); m2 = getindex.(ed, 3)
    iu = [k for k in 1:n if S[k] > ss]; il = reverse([k for k in 1:n if S[k] < ss])
    # the stagnation station itself (ue = 0) starts each march
    mk(idx, sg) = (vcat(0.0, sg .* (S[idx] .- ss)), vcat(NaN, x[idx]), vcat(0.0, ue[idx]), vcat(nu[idx[1]], nu[idx]), vcat(0.0, m2[idx]))
    su, xu, uu, nuu, mu = mk(iu, 1.0); sl, xl, ul, nul, ml = mk(il, -1.0)
    xu[1] = xu[2]; xl[1] = xl[2]
    ru = method == :xfoil ? _march_xfoil(su, xu, uu, nuu, mu, re, ncrit) : _march(su, xu, uu, nuu, re, ncrit)
    rl = method == :xfoil ? _march_xfoil(sl, xl, ul, nul, ml, re, ncrit) : _march(sl, xl, ul, nul, re, ncrit)
    (upper=ru[1], lower=rl[1], how_upper=ru[2], how_lower=rl[2], su=su, xu=xu, Nu=ru[3], lu=ru[4], sl=sl, xl=xl, Nl=rl[3], ll=rl[4], sstag=ss)
end
