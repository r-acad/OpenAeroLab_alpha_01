# =====================================================================================================================
# spalart.jl -- the Spalart-Allmaras model, the second turbulence model of the coupled path (29 Dec 2026; opt-in,
# PB_TURBULENCE=sa / PBConfig.turbulence = :sa). The SST path is untouched: its functions branch here at their entry.
#
# THE MODEL: the standard one with the ft2 term (Spalart and Allmaras 1994; "SA" of the NASA Turbulence Modeling Resource), with
# the modified vorticity of the Resource's note 1(c), as the transonic solver has it (src/compressible/cmesh_steady_newton_sa_ka.jl;
# the point function below is that kernel's arithmetic). Per unit density, n the working variable:
#   D n/Dt = cb1 (1 - ft2) St n - (cw1 fw - cb1 ft2/kappa^2) (n/d)^2 + (1/sigma) [div((nu + n) grad n) + cb2 |grad n|^2]
#   nu_t = n fv1,  fv1 = chi^3/(chi^3 + cv1^3),  chi = n/nu.
# THE STORAGE: rk = rho_l n in the place of rho_l k; rw = rho_l win is constant, win = 1/fv1(3), so that every place that forms the
# inflow's mu_t = rho_l kin/win from the inflow values (kin = 3 nu, the Resource's) gets n fv1 of the inflow. The second system is
# neither assembled nor solved, and its residual reads 0.
# THE DISCRETISATION is the k equation's (assemble_komega.jl): conservative upwind convection, two-point diffusion with the full
# non-orthogonal correction split by sign (and its bound, turb_k_bound), n = 0 on no-slip walls through the two-point flux with
# mu/sigma, inflow values where the flow enters. The production and cb2 |grad n|^2 stand on the right side; the destruction in
# Newton form with its exact derivative, its diagonal at least D/n, so the matrix stays an M-matrix with a non-negative right side.
# A LAMINAR PART (transition.jl) takes away the production and nu_t there, as with SST.
# =====================================================================================================================

"Whether a turbulence model is on: SST (assemble_komega.jl) or Spalart-Allmaras (spalart.jl)."
turb_on(cfg) = cfg.turbulence !== :laminar

"The inflow's n/nu (the Resource's value for a fully turbulent flow: 3 to 5)."
const SA_INFLOW = 3.0
const SA_SIGMA = 2/3
"fv1 of the model at chi = n/nu."
@inline sa_fv1(chi::T) where {T<:AbstractFloat} = (c3 = chi*chi*chi; c3/(c3 + T(7.1)^3))
"The inflow values in the solver's two places: n and the constant that gives the inflow's nu_t as their quotient."
sa_freestream(nu::Real) = (SA_INFLOW*Float64(nu), 1/sa_fv1(SA_INFLOW))
"The inflow's two turbulence values of the configuration's model."
turb_freestream(cfg) = cfg.turbulence === :sa ? sa_freestream(cfg.mu/cfg.rho_l) :
    sst_freestream(cfg.U_ref, cfg.sst_tu, cfg.sst_mut_ratio, cfg.mu/cfg.rho_l)

"""
    sa_terms(n, d, nu, Om, gn2, share=1) -> (nut, pos, lin, dia, P, D)

The terms of one cell per unit density: n > 0, the wall distance d, the laminar viscosity nu, the vorticity's size Om, gn2 = |grad n|^2 and the
cell's turbulent share (0 in a laminar part). The equation's sources are P - D + cb2/sigma gn2 = pos + lin - dia n: pos the positive part that is
no linearisation, lin >= 0 the linearisation's, dia >= 0 the diagonal.
"""
@inline function sa_terms(n::T, d::T, nu::T, Om::T, gn2::T, share::T=one(T)) where {T<:AbstractFloat}
    z = zero(T); cb1 = T(0.1355); sig = T(2)/T(3); cb2 = T(0.622); k2 = T(0.41)^2; cw1 = cb1/k2 + (1 + cb2)/sig
    cw2 = T(0.3); c6 = T(64); ct3 = T(1.2); ct4 = T(0.5); cv2 = T(0.7); cv3 = T(0.9); cv13 = T(7.1)^3
    chi = n/nu; fv1 = sa_fv1(chi); fv2 = 1 - chi/(1 + chi*fv1); ft2 = ct3*exp(-ct4*chi*chi); kd2 = k2*d*d
    Sb = n*fv2/kd2; low = Sb < -cv2*Om; q = (cv3 - 2*cv2)*Om - Sb
    St = low ? Om + Om*(cv2*cv2*Om + cv3*Sb)/q : Om + Sb
    r = St > z ? min(n/(St*kd2), T(10)) : T(10)
    g = r + cw2*(r^6 - r); h = ((1 + c6)/(g^6 + c6))^(one(T)/6); fw = g*h
    cd = cw1*fw - cb1/k2*ft2; P = share*cb1*(1 - ft2)*St*n; D = cd*n*n/(d*d)
    # the exact derivatives with respect to n
    dfv1 = 3*chi*chi*cv13/(chi*chi*chi + cv13)^2/nu; dfv2 = -(1/nu - chi*chi*dfv1)/(1 + chi*fv1)^2
    dSb = (fv2 + n*dfv2)/kd2
    dSt = low ? Om*(cv3*q + (cv2*cv2*Om + cv3*Sb))/(q*q)*dSb : dSb
    dr = St > z && n/(St*kd2) < T(10) ? (1 - n*dSt/St)/(St*kd2) : z
    dfw = h*c6/(g^6 + c6)*(1 + cw2*(6*r^5 - 1))*dr; dft2 = -2*ct4*chi*ft2/nu
    dD = (2*cd*n + (cw1*dfw - cb1/k2*dft2)*n*n)/(d*d); dP = share*cb1*((1 - ft2)*(St + n*dSt) - dft2*St*n)
    lp = max(-dP, -P/n, z); cr = cb2/sig*gn2                                 # a production that falls with n enters the diagonal
    nut = share*n*fv1
    if cd > z
        dp = max(dD, D/n)
        return (nut=nut, pos=max(P, z) + cr, lin=lp*n + (dp*n - D) + min(P, z), dia=dp + lp, P=P, D=D)
    end
    (nut=nut, pos=max(P, z) + cr - D, lin=lp*n + min(P, z), dia=lp, P=P, D=D)
end

@inline _share(::Nothing, c) = 1.0
@inline _share(l, c) = @inbounds l[c]
@kernel function _k_sa_cell!(mut, pos, lin, dia, stat, n, wdist, r::Float64, guy, gvx, gnx, gny, nu::Float64, lam)
    c = @index(Global)
    @inbounds begin
        nn = n[c]; good = nn > 0 && isfinite(nn)
        if good
            t = sa_terms(nn, wdist[c], nu, abs(guy[c] - gvx[c]), gnx[c]*gnx[c] + gny[c]*gny[c], _share(lam, c))
            mut[c] = r*t.nut; pos[c] = t.pos; lin[c] = t.lin; dia[c] = t.dia
            good = isfinite(t.nut) && isfinite(t.pos) && isfinite(t.lin) && isfinite(t.dia)
        else
            mut[c] = 0.0; pos[c] = 0.0; lin[c] = 0.0; dia[c] = 0.0
        end
        stat[c] = good ? 0.0 : 1.0
    end
end
"turb_update! of this model: n's boundary values and gradient, the velocity's gradients, the terms, mu_t and the momentum's face viscosities."
function sa_update!(w, m::PBMesh, st::PBState, bc, cfg, level::Integer)
    be = cfg.backend; T = w.turb; G = w.lsq; mut = lev(st.mut, 1)
    _launch!(_k_turb_prim!, be, m.nc, T.k, T.w, lev(st.rk, level), lev(st.rw, level), cfg.rho_l)
    _launch!(_k_turb_bvals!, be, m.nb, T.kb, T.wb, T.k, T.w, bc.kind, m.bown, T.wwall, T.kin, T.win, lev(st.Fb, level))
    pb_sync(be)
    velocity_gradients!(w, m, st, bc, cfg; level)
    _launch!(_k_lsq_grad!, be, m.nc, T.gkx, T.gky, T.k, T.kb, G.u11, G.u12, G.u22, m.cface, m.own, m.nei, m.dx, m.dy,
             m.bdx, m.bdy, bc.kind, Int32(m.nf), LSQ_VEL, Int32(0), Int32(0))
    _launch!(_k_sa_cell!, be, m.nc, mut, T.Pk, T.cross, T.bet, T.stat, T.k, T.wdist, cfg.rho_l, w.guy, w.gvx, T.gkx, T.gky, T.nu, T.lam)
    _launch!(_k_mueff_face!, be, m.nf, w.muf, mut, m.fw, m.own, m.nei, cfg.mu)
    _launch!(_k_mueff_bface!, be, m.nb, w.mub, mut, bc.kind, m.bown, cfg.mu, cfg.rho_l*T.kin/T.win, lev(st.Fb, level))
    pb_sync(be)
    pb_maxabs(T.stat; backend=be) == 0.0
end

"Internal faces: the two coefficients and the deferred non-orthogonal diffusion, as _k_kw_face! forms k's, with (mu + rho_l n)/sigma."
@kernel function _k_sa_face!(up, lo, fc, F, n, gnx, gny, own, nei, fw, fa, kx, ky, rho_l::Float64, mu::Float64, lamn::Float64)
    f = @index(Global)
    @inbounds begin
        P = own[f]; N = nei[f]; a = fw[f]; a1 = 1 - a
        phi = rho_l*F[f]; G = (mu + rho_l*(a*n[P] + a1*n[N]))/SA_SIGMA*fa[f]
        up[f] = -(G + max(-phi, 0.0)); lo[f] = -(G + max(phi, 0.0))
        c = 0.0
        if lamn > 0
            c = G/fa[f]*(kx[f]*(a*gnx[P] + a1*gnx[N]) + ky[f]*(a*gny[P] + a1*gny[N]))
            lamn < 1 && (l = lamn/(1 - lamn)*abs(G*(n[N] - n[P])); c = clamp(c, -l, l))
        end
        fc[f] = c
    end
end
@kernel function _k_sa_bface!(bd, br, Fb, bkind, ba, rho_l::Float64, mu::Float64, nin::Float64)
    b = @index(Global)
    @inbounds begin
        kd = bkind[b]; phi = rho_l*Fb[b]; d = 0.0; r = 0.0
        if is_wall_bc(kd)
            d = mu/SA_SIGMA*ba[b]                                      # n = 0 on the wall
        elseif kd != UInt8(BC_SLIP)
            phi >= 0 ? (d = phi) : (r = -phi*nin)
        end
        bd[b] = d; br[b] = r
    end
end
"Cells: the diagonal and the right side, with the split and the bound of the non-orthogonal correction of _k_kw_cell! (k's part)."
@kernel function _k_sa_assemble!(dg, rhs, up, lo, fc, bd, br, cface, nf::Int32, vol, rho1, rhon, rkn, n, pos, lin, dia, dt::Float64, tw::Float64,
                                 r::Float64, split::Int32, shr, own, nei, bnd::Float64, cutv, budget)
    c = @index(Global)
    @inbounds begin
        V = vol[c]; d = tw*rho1[c]*V/dt + r*dia[c]*V; b = tw*rhon[c]/r*V/dt*rkn[c] + r*(pos[c] + lin[c])*V
        q = r*pos[c]*V; cc = 0.0
        for s in 1:4
            code = cface[s, c]
            if code > nf
                e = code - nf; d += bd[e]; b += br[e]; q += br[e]
            elseif code > 0
                d -= lo[code]; q -= up[code]*n[nei[code]]; cc += fc[code]
            else
                d -= up[-code]; q -= lo[-code]*n[own[-code]]; cc -= fc[-code]
            end
        end
        cut = 0.0
        if bnd > 0 && split == Int32(1)
            l = -bnd*q; cc < l && (cut = l - cc; cc = l)
        end
        cutv[c] = cut; budget[c] = bnd > 0 ? q : 0.0; s1 = 0.0; x = n[c]
        if split == Int32(1) && cc < 0 && x > 0
            s1 = -cc/x; d += s1
        else
            b += cc
        end
        dg[c] = d; rhs[c] = b; shr[c] = s1
    end
end
"assemble_komega! of this model: the one system, in w.turb.ksys."
function assemble_sa!(w, m::PBMesh, st::PBState, bc, cfg, time_term::Bool)
    be = cfg.backend; T = w.turb; s = T.ksys
    _launch!(_k_sa_face!, be, m.nf, s.upper, s.lower, T.kfc, lev(st.F, 1), T.k, T.gkx, T.gky, m.own, m.nei, m.fw, m.fa, m.kx, m.ky,
             cfg.rho_l, cfg.mu, Float64(cfg.turb_nonorth))
    _launch!(_k_sa_bface!, be, m.nb, T.kbd, T.kbr, lev(st.Fb, 1), bc.kind, m.ba, cfg.rho_l, cfg.mu, T.kin)
    _launch!(_k_sa_assemble!, be, m.nc, s.diag, s.rhs, s.upper, s.lower, T.kfc, T.kbd, T.kbr, m.cface, Int32(m.nf), m.vol, lev(st.rho, 1),
             lev(st.rho, 2), lev(st.rk, 2), T.k, T.Pk, T.cross, T.bet, st.dt, time_term ? 1.0 : 0.0, cfg.rho_l,
             Int32(cfg.turb_nonorth == 1 && cfg.turb_nonorth_split ? 1 : 0), T.kshr, m.own, m.nei, Float64(cfg.turb_k_bound), T.kcut, T.kbq)
    pb_sync(be)
    nothing
end
