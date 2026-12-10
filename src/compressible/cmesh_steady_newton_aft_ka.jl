# Amplification-factor transport (AFT) transition model for the Newton-Krylov airfoil march, single block (3 Dec 2026).
# EXPERIMENTAL AND OPT-IN: nothing changes unless set_newton_aft!(s, X, Y) registered a solver that set_newton_sa! registered
# first; the SA kernel takes its ft2 from this model only for such a solver. Included into module CMeshSolverKA from
# cmesh_steady_newton_ka.jl, after the SA file. Not for the C+H pair, not for BDF dual time (refused).
#
# Model: SA-AFT2017b of the NASA Turbulence Modeling Resource (page "aft_transition_3eqn", corrected 10/04/2022; Coder,
# Pulliam and Jensen, AIAA 2018-1039), with the SA-AFT2019b correlations as an option (Coder, AIAA 2019-0039). Beside SA:
#   D n/Dt = Omega Fcrit Fgrowth dn/dRe_theta + div(sigma_n (nu + nu_t) grad n)                  n: approximate envelope N factor
#   D g/Dt = c1 S Fonset (1 - e^g) - c2 Omega Fturb (c3 e^g - 1) + div((nu + nu_t/sigma_y) grad g)  g: log of the intermittency
# and in SA ft2 = ct3 (1 - e^g) in place of ct3 exp(-ct4 chi^2). Kinematic form, as the SA and SST equations of this march.
# 2017b correlations:
#   H_L = d^2/mu [grad(rho u . grad d) . grad d],   H12 = 0.376960 + sqrt((H_L + 2.453432)/0.653181)
#   Re_V = rho S d^2/(mu + mu_t),   Re_V0 = k_V Re_theta0,   k_V = 0.246175 H12^2 - 0.141831 H12 + 0.008886,   Fcrit = [Re_V >= Re_V0]
#   log10 Re_theta0 = 0.7 tanh(14/(H12-1) - 9.24) + 2.492/(H12-1)^0.43 + 0.62
#   Fgrowth = D (1+m)/2 l,  D = H12/(0.5482 H12 - 0.5185),  l = (6.54 H12 - 14.07)/H12^2,  m = (0.058 (H12-4)^2/(H12-1) - 0.068)/l
#   dn/dRe_theta = 0.028 (H12-1) - 0.0345 exp(-(3.87/(H12-1) - 2.52)^2)
#   Fonset = max(min(n/Ncrit, 2) - max(1 - (R_T/3.5)^3, 0), 0),   Fturb = exp(-(R_T/2)^4),   R_T = mu_t/mu
#   sigma_n = 1, c1 = 100, c2 = 0.06, c3 = 50, sigma_y = 1, ct3 = 1.2;   Ncrit = -8.43 - 2.4 ln(tau/100), tau = 2.5 tanh(Tu%/2.5)
# 2019b: H_L = d^2/nu [grad(u . grad d) . grad d], H12 = 0.26 H_L + 2.4, D = 2.4 H12/(H12-1), k_V = 1/(0.4036 H12^2 - 2.5394 H12 + 4.3273).
# Boundary values: n = g = 0 in the free stream, zero normal gradient at the wall (scalar system with isk = 2: no wall
# coupling); the page suggests SA's free-stream nt = 0.1 nu (set_newton_sa!(s; nut_ratio=0.1)).
# Guards of this implementation, not in the reference: H12 clamped to [2.2, 8] before the correlations (they are singular at
# H12 = 1 and l(H12) < 0 below 2.15; near a stagnation point H_L is strongly negative); n clamped to [0, 100] and g to
# [-10, 0] after each step (the page: "some implementations limit n and g"). The wall-distance gradient is the unit vector
# from the nearest point of the wall polyline (computed once). Option fcrit_width w > 0 (default 0, the reference's step):
# Fcrit = (1 + tanh((Re_V/Re_V0 - 1)/w))/2, a smooth switch for adjoint work (a switch of the model is a source of gradient noise).
# Option onset_width w_o > 0 (default 0, the reference's min/max; 3 Dec 2026): Fonset's max(., 0) and min(., 2) replaced by
# softplus forms, sp(x) = w_o log(1 + e^(x/w_o)) (max(x, 0) as w_o -> 0): Fonset = sp(2 - sp(2 - n/Ncrit) - sp(1 - (R_T/3.5)^3)).
# With c1 = 100 the reference's kink at n = Ncrit switches the g source's slope between 0 and about 1e4 in the front cells, and a
# Newton iteration bounces across it (KS ledger section 119).
# Options h12_width w_H > 0 and dmax d_m > 0 (defaults 0, the reference's clamps and wall distance; 3 Dec 2026): H12's clamps to
# [2.2, 8] and the sqrt's max(., 0) become softplus forms of width w_H, and the wall distance in H_L becomes d/(1 + d/d_m). H_L
# carries d^2/nu (1e12 at tens of chords): in the outer flow and the wake H12 jumped between its clamps from cell to cell and the
# n rows' Jacobian was wrong in more than 1 % of the cells (KS 119, aft_lin_check.jl, outer_probe.jl).
# Option dprod d_c > 0 (default 0, the reference's unconfined production; 3 Dec 2026): the production of n is multiplied by
# (1 - (d/d_c)^2)^2 for d < d_c and 0 beyond: away from the walls H_L's sign change sweeps H12 across its whole band within a
# perturbation of 1e-6 of the flow (column_check.jl), a step in the n source that no smoothing in H12 removes; n's production
# matters only inside the boundary layers.
# Option omega_eps e > 0 (default 0, the reference's |omega|; 3 Dec 2026): the vorticity magnitude in both rows becomes
# sqrt(omega^2 + e^2) - e, e = omega_eps times the free-stream speed per unit length: in the irrotational outer flow omega changes sign and |omega| kinks in every cell, and g's destruction
# c2 Omega (c3 e^g - 1) (49 c2 Omega at g = 0) made the g row's Jacobian wrong there (column_check.jl).
# Option c1 (default 100, the reference's onset rate; 4 Dec 2026, diagnostic): with c1 = 100 the coupled Jacobian is nearly
# singular at the transition front (newton_mode.jl, KS 119), the front position almost neutral; a smaller c1 tests that.

const _AFT_SIGMAN=1.0;const _AFT_C1=100.0;const _AFT_C2=0.06;const _AFT_C3=50.0;const _AFT_SIGY=1.0;const _AFT_CT3=1.2
const _AFT_H12MIN=2.2;const _AFT_H12MAX=8.0;const _AFT_NMAX=100.0;const _AFT_GMIN=-10.0

"Settings and fields of a solver registered for the AFT transition model (n and g with ghost layers, the size of s.tk)."
struct NewtonAFTState{A,B}
    n::A;g::A;gdx::B;gdy::B;aW::A;aE::A;aS::A;aN::A;dg::A;src::A
    ncrit::Float64;variant::Int32;fcrit_width::Float64;onset_width::Float64;h12_width::Float64;dmax::Float64;dprod::Float64;omega_eps::Float64;c1::Float64
end
const _NEWTON_AFT=WeakKeyDict{Any,Any}()

"True when `s` was registered for the AFT transition model by set_newton_aft!."
newton_aft_on(s)=haskey(_NEWTON_AFT,s)

"Ncrit of the AFT page from the free-stream turbulence intensity in per cent (Mack's correlation with Drela's limiter)."
aft_ncrit_from_tu(tu_percent::Real)=-8.43-2.4*log(2.5*tanh(tu_percent/2.5)/100)

"""
    set_newton_aft!(s, X, Y; ncrit=9.0, variant=:aft2017b, fcrit_width=0.0, onset_width=0.0, h12_width=0.0, dmax=0.0, dprod=0.0, omega_eps=0.0, c1=100.0) -> s

Register the solver `s` (already registered by set_newton_sa!, single block, on the CPU) for the AFT transition model; X, Y
are the mesh nodes ((NI+1) x (NJ+1)). The fields start at the free-stream values n = g = 0. `variant`: :aft2017b (the
reference) or :aft2019b. `fcrit_width`: 0 for the reference's step in Fcrit, w > 0 for the smooth switch; `onset_width`: 0 for
the reference's min/max in Fonset, w_o > 0 for the softplus forms; `h12_width`, `dmax`: 0 for the reference's H12 clamps and wall
distance in H_L, > 0 for the smooth forms; `dprod`: 0 for the unconfined production of n, d_c > 0 for its cut-off; `omega_eps`: 0 for |omega|, e > 0 for the smooth form
(see the header).
"""
function set_newton_aft!(s::KSol,X,Y;ncrit::Real=9.0,variant::Symbol=:aft2017b,fcrit_width::Real=0.0,onset_width::Real=0.0,h12_width::Real=0.0,dmax::Real=0.0,dprod::Real=0.0,omega_eps::Real=0.0,c1::Real=100.0)
    newton_sa_on(s)||throw(ArgumentError("the AFT transition model is coupled with SA: call set_newton_sa! first (nut_ratio=0.1 suggested)"))
    variant in (:aft2017b,:aft2019b)||throw(ArgumentError("variant must be :aft2017b or :aft2019b"))
    isfinite(ncrit)&&ncrit>0||throw(ArgumentError("ncrit must be positive"))
    isfinite(fcrit_width)&&fcrit_width>=0||throw(ArgumentError("fcrit_width must be non-negative"))
    isfinite(onset_width)&&onset_width>=0||throw(ArgumentError("onset_width must be non-negative"))
    isfinite(h12_width)&&h12_width>=0&&isfinite(dmax)&&dmax>=0&&isfinite(dprod)&&dprod>=0&&isfinite(omega_eps)&&omega_eps>=0&&isfinite(c1)&&c1>0||throw(ArgumentError("h12_width, dmax, dprod and omega_eps must be non-negative"))
    size(X)==size(Y)==(s.NI+1,s.NJ+1)||throw(ArgumentError("the nodes do not match the solver"))
    NI,NJ,g,NIW,NIF=s.NI,s.NJ,s.g,s.NIW,s.NIF
    # cell centres (vertex means, the solver's) and the wall polyline (the foil's j = 1 nodes)
    xc=[.25*(X[i,j]+X[i+1,j]+X[i,j+1]+X[i+1,j+1]) for i in 1:NI,j in 1:NJ]
    yc=[.25*(Y[i,j]+Y[i+1,j]+Y[i,j+1]+Y[i+1,j+1]) for i in 1:NI,j in 1:NJ]
    wx=Float64[X[i,1] for i in NIW+1:NIW+NIF+1];wy=Float64[Y[i,1] for i in NIW+1:NIW+NIF+1]
    gx=zeros(NI+2g,NJ+2g);gy=zeros(NI+2g,NJ+2g)
    Threads.@threads for j in 1:NJ
        for i in 1:NI
            px,py=xc[i,j],yc[i,j];best=Inf;bx=0.0;by=0.0
            for k in 1:length(wx)-1
                ax,ay=wx[k],wy[k];ex,ey=wx[k+1]-ax,wy[k+1]-ay;L2=ex*ex+ey*ey
                t=L2>0 ? clamp(((px-ax)*ex+(py-ay)*ey)/L2,0.0,1.0) : 0.0
                qx,qy=ax+t*ex,ay+t*ey;d2=(px-qx)^2+(py-qy)^2
                if d2<best;best=d2;bx=px-qx;by=py-qy;end
            end
            r=sqrt(best);r>0||(r=1.0;bx=0.0;by=1.0)
            gx[i+g,j+g]=bx/r;gy[i+g,j+g]=by/r
        end
    end
    for i in 1:NI,l in 1:g                                   # ghosts below j = 1: the wall cell's own (wall), the cut partner (wake)
        src_i=(NIW<i<=NIW+NIF) ? i : NI+1-i;src_j=(NIW<i<=NIW+NIF) ? 1 : l
        gx[i+g,g+1-l]=gx[src_i+g,src_j+g];gy[i+g,g+1-l]=gy[src_i+g,src_j+g]
    end
    for i in 1:NI,l in 1:g;gx[i+g,g+NJ+l]=gx[i+g,g+NJ];gy[i+g,g+NJ+l]=gy[i+g,g+NJ];end
    for j in 1:NJ+2g,l in 1:g;gx[g+1-l,j]=gx[g+1,j];gy[g+1-l,j]=gy[g+1,j];gx[g+NI+l,j]=gx[g+NI,j];gy[g+NI+l,j]=gy[g+NI,j];end
    dev(a)=_dev(s.backend,a)
    R=eltype(s.tk);mk()=fill!(similar(s.tk),zero(R));ci()=similar(s.dtf)
    _NEWTON_AFT[s]=NewtonAFTState(mk(),mk(),dev(R.(gx)),dev(R.(gy)),ci(),ci(),ci(),ci(),ci(),ci(),
        Float64(ncrit),Int32(variant===:aft2017b ? 1 : 2),Float64(fcrit_width),Float64(onset_width),Float64(h12_width),Float64(dmax),Float64(dprod),Float64(omega_eps),Float64(c1))
    s
end

"Softplus w log(1 + e^(x/w)), overflow-safe (onset_width)."
@inline _aft_sp(x,w)=x>30*w ? x : w*log1p(exp(x/w))

@inline function _aft_h12(H_L,variant::Int32,hw)
    if hw>0                                                  # h12_width (see the header): softplus forms of the max and the clamps
        Hr=variant==Int32(1) ? 0.376960+sqrt(_aft_sp(H_L+2.453432,hw)/0.653181) : 0.26*H_L+2.4
        Hs=_AFT_H12MIN+_aft_sp(Hr-_AFT_H12MIN,hw)
        return _AFT_H12MAX-_aft_sp(_AFT_H12MAX-Hs,hw)
    end
    H=variant==Int32(1) ? 0.376960+sqrt(max(H_L+2.453432,0.0)/0.653181) : 0.26*H_L+2.4
    clamp(H,_AFT_H12MIN,_AFT_H12MAX)
end

# Coefficients of one AFT scalar system (which = 1: n, which = 2: g), in the form of the SA kernel: neighbour coefficients,
# implicit diagonal, explicit source. Velocity gradients and the gradient of rho u . grad d by central differences with the
# metric of NewtonPairSSTGeo, as the SA kernel.
@kernel function _k_newton_aft_coeffs!(aW,aE,aS,aN,dg,src,@Const(nf),@Const(gf),@Const(nut),@Const(rho),@Const(T),@Const(ux),@Const(uy),
    @Const(gdx),@Const(gdy),@Const(Six),@Const(Siy),@Const(Sjx),@Const(Sjy),@Const(vol),@Const(wdist),
    @Const(mxxi),@Const(myxi),@Const(mxet),@Const(myet),@Const(dE),@Const(dW),@Const(dN),@Const(dS),
    nu_inf,rho_inf,suth,air_sutherland::Int32,NI::Int32,NJ::Int32,g::Int32,which::Int32,variant::Int32,ncrit,fw,ow,hw,dm,dp,oe,c1)
    i,j=@index(Global,NTuple)
    @inbounds if i<=NI&&j<=NJ
        ia=i+g;ja=j+g
        nu=_air_nu_local(rho[ia,ja],T[ia,ja],nu_inf,rho_inf,suth,air_sutherland)
        R=typeof(nu);z=zero(R)
        xxi=mxxi[i,j];yxi=myxi[i,j];xet=mxet[i,j];yet=myet[i,j]
        J=xxi*yet-xet*yxi;J=abs(J)<R(1e-30) ? R(1e-30) : J
        duxi=(ux[ia+1,ja]-ux[ia-1,ja])/2;duet=(ux[ia,ja+1]-ux[ia,ja-1])/2
        dvxi=(uy[ia+1,ja]-uy[ia-1,ja])/2;dvet=(uy[ia,ja+1]-uy[ia,ja-1])/2
        dudx=(duxi*yet-duet*yxi)/J;dudy=(-duxi*xet+duet*xxi)/J
        dvdx=(dvxi*yet-dvet*yxi)/J;dvdy=(-dvxi*xet+dvet*xxi)/J
        Om=oe>z ? sqrt((dudy-dvdx)^2+oe*oe)-oe : abs(dudy-dvdx);S=sqrt(2*(dudx*dudx+dvdy*dvdy)+(dudy+dvdx)*(dudy+dvdx))
        ntc=max(nut[ia,ja],z);RT=ntc/nu
        if which==Int32(1)||which==Int32(3)
            d=max(wdist[i,j],R(1e-8))
            # phi = (rho) u . grad d at the four neighbours, its gradient, and H_L
            r1=variant==Int32(1)
            pE=(r1 ? rho[ia+1,ja] : one(R))*(ux[ia+1,ja]*gdx[ia+1,ja]+uy[ia+1,ja]*gdy[ia+1,ja])
            pW=(r1 ? rho[ia-1,ja] : one(R))*(ux[ia-1,ja]*gdx[ia-1,ja]+uy[ia-1,ja]*gdy[ia-1,ja])
            pN=(r1 ? rho[ia,ja+1] : one(R))*(ux[ia,ja+1]*gdx[ia,ja+1]+uy[ia,ja+1]*gdy[ia,ja+1])
            pS=(r1 ? rho[ia,ja-1] : one(R))*(ux[ia,ja-1]*gdx[ia,ja-1]+uy[ia,ja-1]*gdy[ia,ja-1])
            pxi=(pE-pW)/2;pet=(pN-pS)/2
            dpdx=(pxi*yet-pet*yxi)/J;dpdy=(-pxi*xet+pet*xxi)/J
            de=dm>z ? d/(1+d/dm) : d                       # dmax (see the header)
            HL=de*de/((variant==Int32(1) ? rho[ia,ja] : one(R))*nu)*(dpdx*gdx[ia,ja]+dpdy*gdy[ia,ja])
            H=R(_aft_h12(Float64(HL),variant,Float64(hw)))
            ReV=S*d*d/(nu+ntc)
            Rt0=exp10(R(0.7)*tanh(14/(H-1)-R(9.24))+R(2.492)/(H-1)^R(0.43)+R(0.62))
            kV=variant==Int32(1) ? R(0.246175)*H*H-R(0.141831)*H+R(0.008886) : one(R)/(R(0.4036)*H*H-R(2.5394)*H+R(4.3273))
            ReV0=kV*Rt0
            Fc=fw>z ? (1+tanh((ReV/ReV0-1)/fw))/2 : (ReV>=ReV0 ? one(R) : z)
            l=(R(6.54)*H-R(14.07))/(H*H);m=(R(0.058)*(H-4)^2/(H-1)-R(0.068))/l
            D=variant==Int32(1) ? H/(R(0.5482)*H-R(0.5185)) : R(2.4)*H/(H-1)
            dnr=R(0.028)*(H-1)-R(0.0345)*exp(-(R(3.87)/(H-1)-R(2.52))^2)
            cut=dp>z ? (d<dp ? (1-(d/dp)^2)^2 : z) : one(R)  # dprod (see the header)
            dg[i,j]=z;src[i,j]=max(Om*Fc*D*(1+m)/2*l*dnr,z)*cut
            if which==Int32(3)                                 # diagnostic fields (newton_aft_diagnostics)
                dg[i,j]=H;src[i,j]=ReV/ReV0;aW[i,j]=Fc*D*(1+m)/2*l*dnr;aE[i,j]=HL;aS[i,j]=ReV;aN[i,j]=ReV0
            end
            dfac=R(_AFT_SIGMAN);tfac=one(R)                    # diffusivity sigma_n (nu + nu_t)
        else
            Fo=ow>z ? _aft_sp(2-_aft_sp(2-nf[ia,ja]/R(ncrit),ow)-_aft_sp(1-(RT/R(3.5))^3,ow),ow) :
                max(min(nf[ia,ja]/R(ncrit),R(2))-max(1-(RT/R(3.5))^3,z),z);Ft=exp(-(RT/2)^4)
            A=c1*S*Fo;B=R(_AFT_C2)*Om*Ft;g0=gf[ia,ja];e=exp(g0)
            f=A*(1-e)-B*(R(_AFT_C3)*e-1);dd=(A+B*R(_AFT_C3))*e
            dg[i,j]=dd;src[i,j]=f+dd*g0
            dfac=one(R);tfac=one(R)/R(_AFT_SIGY)
        end
        if which!=Int32(3)
        iv=1/vol[i,j]
        SfE=hypot(Six[i+1,j],Siy[i+1,j]);SfW=hypot(Six[i,j],Siy[i,j])
        SfN=hypot(Sjx[i,j+1],Sjy[i,j+1]);SfS=hypot(Sjx[i,j],Sjy[i,j])
        tE=max((nut[ia,ja]+nut[ia+1,ja])/2,z);tW=max((nut[ia,ja]+nut[ia-1,ja])/2,z)
        tN=max((nut[ia,ja]+nut[ia,ja+1])/2,z);tS=max((nut[ia,ja]+nut[ia,ja-1])/2,z)
        gE=SfE/dE[i,j]*iv;gW=SfW/dW[i,j]*iv;gN=SfN/dN[i,j]*iv;gS=SfS/dS[i,j]*iv
        dE_=dfac*(nu+tfac*tE)*gE;dW_=dfac*(nu+tfac*tW)*gW;dN_=dfac*(nu+tfac*tN)*gN;dS_=dfac*(nu+tfac*tS)*gS
        u0=ux[ia,ja];v0=uy[ia,ja]
        Uci=(u0*(Six[i,j]+Six[i+1,j])/2+v0*(Siy[i,j]+Siy[i+1,j])/2)*iv
        Ucj=(u0*(Sjx[i,j]+Sjx[i,j+1])/2+v0*(Sjy[i,j]+Sjy[i,j+1])/2)*iv
        aE[i,j]=dE_+max(-Uci,z);aW[i,j]=dW_+max(Uci,z);aN[i,j]=dN_+max(-Ucj,z);aS[i,j]=dS_+max(Ucj,z)
        if TURB_ADVECTION_EXP
            aE[i,j]=_turb_expcoef(dE_,Uci);aW[i,j]=_turb_expcoef(dW_,-Uci);aN[i,j]=_turb_expcoef(dN_,Ucj);aS[i,j]=_turb_expcoef(dS_,-Ucj)
        end
        end
    end
end

function _newton_aft_coeffs!(s::KSol,st::NewtonAFTState,q::NewtonPairSSTGeo,which::Int)
    _k_newton_aft_coeffs!(s.backend)(st.aW,st.aE,st.aS,st.aN,st.dg,st.src,st.n,st.g,s.nut,s.rho,s.T,s.ux,s.uy,st.gdx,st.gdy,
        s.Six,s.Siy,s.Sjx,s.Sjy,s.vol,s.wdist,q.xxi,q.yxi,q.xet,q.yet,q.dE,q.dW,q.dN,q.dS,
        s.nu_lam,s.rho_inf,s.suth,s.air_sutherland,Int32(s.NI),Int32(s.NJ),Int32(s.g),Int32(which),st.variant,
        eltype(st.dg)(st.ncrit),eltype(st.dg)(st.fcrit_width),eltype(st.dg)(st.onset_width),
        eltype(st.dg)(st.h12_width),eltype(st.dg)(st.dmax),eltype(st.dg)(st.dprod),
        eltype(st.dg)(st.omega_eps*hypot(Float64(s.uxi),Float64(s.uyi))),eltype(st.dg)(st.c1);ndrange=(s.NI,s.NJ))
end
function _newton_aft_system!(s::KSol,st::NewtonAFTState,q,phi,invdt)
    # isk = 2: no wall coupling (zero normal gradient at the wall); far-field value 0 (n and g of the free stream)
    _k_newton_sst_system!(s.backend)(q.cW,q.cE,q.cS,q.cN,q.cP,q.rhs,st.aW,st.aE,st.aS,st.aN,st.dg,st.src,phi,invdt,
        s.rho,s.T,s.wdist,zero(eltype(q.cP)),Int32(2),s.nu_lam,s.rho_inf,s.suth,s.air_sutherland,
        Int32(s.NI),Int32(s.NJ),Int32(s.NIW),Int32(s.NIF),Int32(s.g);ndrange=(s.NI,s.NJ))
end

"""Implicit AFT step after the SA step (n first, then g), with the line-relaxation scalar solver and the SA step's pseudo-time
`invdt`. Returns the largest relative changes and the GMRES iterations."""
function newton_aft_step!(s::KSol,q::NewtonScalar,invdt;relax=1.0,tol=1e-3)
    st=_NEWTON_AFT[s];geo=_NEWTON_SA[s].geo;g=s.g;ir=g+1:g+s.NI;jr=g+1:g+s.NJ;out=Float64[];its=0
    for (which,f,lo,hi,scale) in ((1,st.n,0.0,_AFT_NMAX,max(st.ncrit,1.0)),(2,st.g,_AFT_GMIN,0.0,1.0))
        _newton_aft_coeffs!(s,st,geo,which)
        _newton_aft_system!(s,st,q,f,invdt)
        old=Array(view(f,ir,jr))
        nw,it,_=newton_scalar_solve!(s,q,old;tol)
        nw.=clamp.(old.+relax.*(nw.-old),lo,hi)
        push!(out,maximum(abs.(nw.-old))/scale);its+=it
        view(f,ir,jr).=nw
    end
    (;dnmax=out[1],dgmax=out[2],its)
end

"""Diagnostic fields of a registered solver (interior, host arrays): H12, Re_V/Re_V0, the production of n per unit vorticity
(Fcrit Fgrowth dn/dRe_theta), H_L, Re_V and Re_V0, besides n, e^g and nu_t/nu."""
function newton_aft_diagnostics(s::KSol)
    st=_NEWTON_AFT[s];g=s.g;ir=g+1:g+s.NI;jr=g+1:g+s.NJ
    _newton_aft_coeffs!(s,st,_NEWTON_SA[s].geo,3)
    (;H12=Array(st.dg),ratio=Array(st.src),prod=Array(st.aW),HL=Array(st.aE),ReV=Array(st.aS),ReV0=Array(st.aN),
      n=Array(view(st.n,ir,jr)),gamma=exp.(Array(view(st.g,ir,jr))),nut_ratio=Array(view(s.nut,ir,jr))./Float64(s.nu_lam))
end

"RMS of the steady n and g equation residuals (no pseudo-time term) of a registered solver."
function newton_aft_equation_l2(s::KSol)
    st=_NEWTON_AFT[s];geo=_NEWTON_SA[s].geo;q=_NEWTON_SA[s].scal;g=s.g;ir=g+1:g+s.NI;jr=g+1:g+s.NJ;out=Float64[]
    z=fill!(similar(s.dtf),0)
    for (which,f) in ((1,st.n),(2,st.g))
        _newton_aft_coeffs!(s,st,geo,which);_newton_aft_system!(s,st,q,f,z)
        _k_newton_scalar_residual!(s.backend)(q.r,q.rhs,Array(view(f,ir,jr)),q.cW,q.cE,q.cS,q.cN,q.cP,
            Int32(s.NI),Int32(s.NJ),Int32(s.NIW),Int32(s.NIF);ndrange=(s.NI,s.NJ))
        push!(out,sqrt(sum(abs2,q.r)/length(q.r)))
    end
    (n=out[1],g=out[2])
end

"Bilinear prolongation of n and g from the coarse level `sc` to the fine level `sf` (newton_prolong!'s rule for linear fields)."
function _newton_aft_prolong!(sf,sc,f::Int)
    a,b=_NEWTON_AFT[sf],_NEWTON_AFT[sc]
    NIc,NJc,NIWc,NIFc,gc=sc.NI,sc.NJ,sc.NIW,sc.NIF,sc.g;NI,NJ,g=sf.NI,sf.NJ,sf.g
    for (Fd,Cd) in ((a.n,b.n),(a.g,b.g))
        C=Array(Cd);F=Array(Fd);P=zeros(NIc+2,NJc+2)
        for J in 1:NJc,I in 1:NIc;P[I+1,J+1]=C[I+gc,J+gc];end
        for I in 1:NIc
            P[I+1,NJc+2]=P[I+1,NJc+1]
            P[I+1,1]=(NIWc<I<=NIWc+NIFc) ? P[I+1,2] : P[NIc+1-I+1,2]
        end
        P[1,:].=P[2,:];P[end,:].=P[end-1,:]
        for j in 1:NJ,i in 1:NI
            xi=(i-0.5)/f+0.5;eta=(j-0.5)/f+0.5
            I0=clamp(floor(Int,xi),0,NIc);tx=xi-I0;J0=clamp(floor(Int,eta),0,NJc);ty=eta-J0
            F[i+g,j+g]=(1-tx)*(1-ty)*P[I0+1,J0+1]+tx*(1-ty)*P[I0+2,J0+1]+(1-tx)*ty*P[I0+1,J0+2]+tx*ty*P[I0+2,J0+2]
        end
        copyto!(Fd,F)
    end
    sf
end

"""Transition locations of a registered solver from its wall columns (nodes X, Y): for each wall cell Spalart's turbulence
index i_t = (d nt/dn)_wall / (kappa sqrt(nu Omega_wall)) (the AFT page: 0 in a laminar and 1 in a turbulent boundary layer),
from the first cell (nt/d1 and the wall vorticity |u|/d1), and the largest nu_t/nu over the inner third of the column; from
the leading edge (the wall face of smallest x) along each surface, the first x where i_t exceeds 0.5 and where nu_t/nu exceeds 10.
NaN when never."""
function newton_aft_transition(s::KSol,X,Y)
    st=_NEWTON_AFT[s];g=s.g;NIW,NIF,NJ=s.NIW,s.NIF,s.NJ
    NU=Array(s.nut);TK=Array(s.tk);UX=Array(s.ux);UY=Array(s.uy);WD=Array(s.wdist);nu=Float64(s.nu_lam)
    xw=[0.5*(X[i,1]+X[i+1,1]) for i in NIW+1:NIW+NIF];ile=argmin(xw)
    function itx(i)
        d1=max(Float64(WD[i,1]),1e-30);om=hypot(Float64(UX[i+g,1+g]),Float64(UY[i+g,1+g]))/d1
        Float64(TK[i+g,1+g])/d1/(0.41*sqrt(max(nu*om,1e-300)))
    end
    gam=[itx(i) for i in NIW+1:NIW+NIF]
    rt=[maximum(Float64(NU[i+g,j+g]) for j in 1:max(1,NJ÷3))/nu for i in NIW+1:NIW+NIF]
    firstx(idx,v,t)=(k=findfirst(m->v[m]>t,idx);k===nothing ? NaN : xw[idx[k]])
    lo=collect(ile:-1:1);up=collect(ile:NIF)
    (;x_upper_index=firstx(up,gam,0.5),x_lower_index=firstx(lo,gam,0.5),x_upper_nut=firstx(up,rt,10.0),x_lower_nut=firstx(lo,rt,10.0),
      xw,turbulence_index=gam,nut_ratio_max=rt,ile)
end
