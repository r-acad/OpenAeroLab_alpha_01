# en_xfoil.jl (4 Dec 2026): the two-equation laminar march of en_bl.jl (method=:xfoil, the default): XFOIL's laminar integral boundary
# layer on a prescribed edge velocity: the momentum and kinetic-energy shape equations (BLDIF's laminar residuals in their
# logarithmic form, trapezoidal in arc length), XFOIL's laminar closure (HKIN, HSL, CFL, DIL, HCT; copied from the repository's
# JXfoil, src/viscous_closure.jl) and the amplification of AXSET (DAMPL at both ends, root-mean-square average, the small term that
# keeps dN/ds positive near Ncrit). Stagnation start: Hiemenz (theta^2 = 0.075 nu / (due/ds), Hk 2.216).
_hkin(h, m2) = (h - 0.29m2) / (1 + 0.113m2)
_hsl(hk) = hk < 4.35 ? (t = hk - 4.35; 0.0111t^2 / (hk + 1) - 0.0278t^3 / (hk + 1) + 1.528 - 0.0002 * (t * hk)^2) : 0.015 * (hk - 4.35)^2 / hk + 1.528
_cfl(hk, rt) = hk < 5.5 ? (0.0727 * (5.5 - hk)^3 / (hk + 1) - 0.07) / rt : (0.015 * (1 - 1 / (hk - 4.5))^2 - 0.07) / rt
_dil(hk, rt) = hk < 4 ? (0.00205 * (4 - hk)^5.5 + 0.207) / rt : (hb = hk - 4; (-0.0016hb^2 / (1 + 0.02hb^2) + 0.207) / rt)
_hct(hk, m2) = m2 * (0.064 / (hk - 0.8) + 0.251)
function _dampl0(hk, th, rt)
    hk = max(hk, 1.0001); th = max(th, 1e-12); rt = max(rt, 1e-12); dgr = 0.08
    hmi = 1 / (hk - 1); grcrit = 2.492 * hmi^0.43 + 0.7 * (tanh(14hmi - 9.24) + 1); gr = log10(rt)
    gr < grcrit - dgr && return 0.0
    rfac = gr >= grcrit + dgr ? 1.0 : (rn = (gr - (grcrit - dgr)) / (2dgr); 3rn^2 - 2rn^3)
    dadr = 0.028 * (hk - 1) - 0.0345 * exp(-(3.87hmi - 2.52)^2)
    af = -0.05 + 2.7hmi - 5.5hmi^2 + 3hmi^3
    max(af * dadr / th * rfac, 0.0)
end
function _axset(hk1, t1, rt1, a1, hk2, t2, rt2, a2, ncrit)
    ax1 = _dampl0(hk1, t1, rt1); ax2 = _dampl0(hk2, t2, rt2); sq = 0.5 * (ax1^2 + ax2^2)
    arg = min(20 * (ncrit - 0.5 * (a1 + a2)), 20.0); exn = arg <= 0 ? 1.0 : exp(-arg)
    (sq > 0 ? sqrt(sq) : 0.0) + exn * 0.002 / (t1 + t2)
end

"""The station's closure: (Hk, Re_theta, Hs, Cf, DI = 2 CD / Hs, Hss) for theta th, shape H, edge ue (/U_inf), nu (/nu_inf), M_e^2."""
function _lamclos(th, H, ue, nu, m2, re)
    hk = _hkin(H, m2); rt = max(ue * th * re / nu, 1e-6)
    (hk, rt, _hsl(hk), _cfl(hk, rt), _dil(hk, rt), _hct(hk, m2))
end

"""The march: stations s (from the stagnation point, s[1] = 0 with ue 0), x, ue, nu, me2. Returns (x_tr, how, N, Hk, Re_theta, theta)."""
function _march_xfoil(s, xs, ue, nu, me2, re, ncrit)
    n = length(s); th = fill(NaN, n); H = fill(NaN, n); Nv = zeros(n); hkv = fill(NaN, n); rtv = fill(NaN, n); cfv = fill(NaN, n)
    # Hiemenz at the first station whose edge speed is at least 0.03 U_inf (the faces beside the stagnation point can read Cp just
    # above its isentropic value, i.e. ue = 0); the stations before it carry N = 0
    k1 = something(findfirst(k -> k >= 2 && ue[k] >= 0.03, 1:n), n); dud = ue[k1] / s[k1]
    th[k1] = sqrt(0.075 * nu[k1] / re / max(dud, 1e-8)); H[k1] = 2.216 * (1 + 0.113me2[k1]) + 0.29me2[k1]
    c = _lamclos(th[k1], H[k1], ue[k1], nu[k1], me2[k1], re); hkv[k1], rtv[k1], cfv[k1] = c[1], c[2], c[4]
    # one trapezoidal step of the two equations from (t1, H1) at station a to station b (edge data given): (ok, theta, H, closure)
    function step(t1, H1, sa, ua, nua, ma, sb, ub, nub, mb)
        ds = sb - sa; ul = log(ub / ua); c1 = _lamclos(t1, H1, ua, nua, ma, re)
        function r(lt2, H2)
            t2 = exp(lt2); c2 = _lamclos(t2, H2, ub, nub, mb, re)
            Ha = 0.5(H1 + H2); Ma = 0.5(ma + mb); Hsa = 0.5(c1[3] + c2[3]); Hca = 0.5(c1[6] + c2[6])
            ((lt2 - log(t1)) + (Ha + 2 - Ma) * ul - ds * 0.5 * (c1[4] / (2t1) + c2[4] / (2t2)),
             log(c2[3] / c1[3]) + (2Hca / Hsa + 1 - Ha) * ul - ds * 0.5 * ((c1[5] - c1[4] / 2) / t1 + (c2[5] - c2[4] / 2) / t2), c2)
        end
        lt = log(t1); h = H1
        for it in 1:40
            r1, r2, c2 = r(lt, h); max(abs(r1), abs(r2)) < 1e-11 && return (true, exp(lt), h, c2)
            e = 1e-7; a1, a2, _ = r(lt + e, h); b1, b2, _ = r(lt, h + e)
            J11 = (a1 - r1) / e; J21 = (a2 - r2) / e; J12 = (b1 - r1) / e; J22 = (b2 - r2) / e; D = J11 * J22 - J12 * J21
            (abs(D) < 1e-30 || !isfinite(D)) && break
            dl = -(J22 * r1 - J12 * r2) / D; dh = -(-J21 * r1 + J11 * r2) / D
            f = min(1.0, 0.3 / max(abs(dh), 1e-30), 0.5 / max(abs(dl), 1e-30)); lt += f * dl; h += f * dh
            (isfinite(lt) && isfinite(h) && h > 1.02) || break
        end
        (false, NaN, NaN, nothing)
    end
    # the step from station k-1 to k, sub-divided (2, 4, ... 32 parts, edge data linear in s) when it does not converge
    function substep(k)
        for m in (1, 2, 4, 8, 16, 32)
            t = th[k-1]; h = H[k-1]; ok = true; c2 = nothing; sa = s[k-1]; ua = ue[k-1]; na = nu[k-1]; ma = me2[k-1]
            for j in 1:m
                w = j / m; sb = sa + (s[k] - s[k-1]) / m; ub = (1 - w) * ue[k-1] + w * ue[k]; nb = (1 - w) * nu[k-1] + w * nu[k]; mb = (1 - w) * me2[k-1] + w * me2[k]
                ok, t, h, c2 = step(t, h, sa, ua, na, ma, sb, ub, nb, mb); ok || break
                (c2[4] <= 0 && j < m) && break                                  # separated inside the step: the caller interpolates
                sa, ua, na, ma = sb, ub, nb, mb
            end
            ok && return (true, t, h, c2)
        end
        (false, NaN, NaN, nothing)
    end
    for k in k1+1:n
        ok, t2, h2, c2 = substep(k)
        if !ok || c2[4] <= 0                                               # laminar separation (Cf = 0) or no solution: the march stops
            # Cf interpolated to zero between the stations (extrapolated from the last two converged ones when the step failed)
            xsep = ok ? xs[k-1] + cfv[k-1] / (cfv[k-1] - c2[4]) * (xs[k] - xs[k-1]) :
                   (k - 2 >= k1 && cfv[k-2] > cfv[k-1] ? xs[k-1] + clamp(cfv[k-1] / (cfv[k-2] - cfv[k-1]), 0.0, 1.0) * (xs[k-1] - xs[k-2]) : xs[k-1])
            return (xsep, ok ? "separation" : "separation_extrapolated", Nv, hkv, rtv, th)
        end
        th[k] = t2; H[k] = h2; hkv[k], rtv[k], cfv[k] = c2[1], c2[2], c2[4]
        Nv[k] = Nv[k-1] + _axset(hkv[k-1], th[k-1], rtv[k-1], Nv[k-1], hkv[k], th[k], rtv[k], Nv[k-1], ncrit) * (s[k] - s[k-1])
        if Nv[k] >= ncrit
            f = (ncrit - Nv[k-1]) / (Nv[k] - Nv[k-1]); return (xs[k-1] + f * (xs[k] - xs[k-1]), "N", Nv, hkv, rtv, th)
        end
    end
    (xs[n], "none", Nv, hkv, rtv, th)
end
