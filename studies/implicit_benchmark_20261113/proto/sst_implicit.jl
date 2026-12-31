# Prototype (private): implicit (backward-Euler, linearised) SST k-omega step for the free-air thermal airfoil.
# Included into module CMeshSolverKA. Same discrete equations as _k_sst_sweep! (SST branch, orthogonal
# diffusion, no lag/EARSM/k-eps): at a fixed point k_new = k, w_new = w the public raw residual is zero.
# Positivity by construction: destruction implicit, production explicit, upwind advection and diffusion
# as an M-matrix. The scalar systems are solved by a sparse LU for now (stand-in for the line solver).

# Per cell: neighbour coefficients a (>= 0) such that d(phi)/dt = S - D*phi + sum a_nb (phi_nb - phi_P).
@kernel function _k_lab_sst_coeffs!(akW,akE,akS,akN,awW,awE,awS,awN,dk,sk,dw,sw,sf2,
    @Const(tk),@Const(tom),@Const(nut),@Const(rho),@Const(T),@Const(ux),@Const(uy),@Const(xc),@Const(yc),
    @Const(Six),@Const(Siy),@Const(Sjx),@Const(Sjy),@Const(vol),@Const(wdist),@Const(gammat),
    nu_inf,rho_inf,suth,air_sutherland::Int32,NI::Int32,NJ::Int32,NIW::Int32,NIF::Int32,g::Int32,
    corrected_wall_metric::Int32)
    i,j=@index(Global,NTuple)
    @inbounds if i<=NI&&j<=NJ
        βs=0.09f0;a1=0.31f0
        σk1=0.85f0;σw1=0.5f0;β1=0.075f0;γ1=0.5532f0
        σk2=1.0f0;σw2=0.856f0;β2=0.0828f0;γ2=0.4403f0
        ia=i+g;ja=j+g
        nu=_air_nu_local(rho[ia,ja],T[ia,ja],nu_inf,rho_inf,suth,air_sutherland)
        k0=tk[ia,ja];w0=max(tom[ia,ja],1.0f-6);d=max(wdist[i,j],1.0f-8)
        xxi,yxi,xet,yet=_sst_index_metrics(xc,yc,Sjx,Sjy,wdist,i,j,NI,NJ,NIW,NIF,corrected_wall_metric)
        J=xxi*yet-xet*yxi;J=abs(J)<1.0f-30 ? oftype(J,1.0f-30) : J
        duxi=0.5f0*(ux[ia+1,ja]-ux[ia-1,ja]);duet=0.5f0*(ux[ia,ja+1]-ux[ia,ja-1])
        dvxi=0.5f0*(uy[ia+1,ja]-uy[ia-1,ja]);dvet=0.5f0*(uy[ia,ja+1]-uy[ia,ja-1])
        dudx=(duxi*yet-duet*yxi)/J;dudy=(-duxi*xet+duet*xxi)/J
        dvdx=(dvxi*yet-dvet*yxi)/J;dvdy=(-dvxi*xet+dvet*xxi)/J
        Sxy=0.5f0*(dudy+dvdx);S2=2.0f0*(dudx*dudx+dvdy*dvdy+2.0f0*Sxy*Sxy);Ssr=sqrt(S2)
        Ω=abs(dudy-dvdx)
        sqk=sqrt(max(k0,0.0f0))
        dkxi=0.5f0*(tk[ia+1,ja]-tk[ia-1,ja]);dket=0.5f0*(tk[ia,ja+1]-tk[ia,ja-1])
        dwxi=0.5f0*(tom[ia+1,ja]-tom[ia-1,ja]);dwet=0.5f0*(tom[ia,ja+1]-tom[ia,ja-1])
        dkdx=(dkxi*yet-dket*yxi)/J;dkdy=(-dkxi*xet+dket*xxi)/J
        dwdx=(dwxi*yet-dwet*yxi)/J;dwdy=(-dwxi*xet+dwet*xxi)/J
        gkw=dkdx*dwdx+dkdy*dwdy
        CDkw=max(2.0f0*σw2/w0*gkw,1.0f-10)
        arg1=min(max(sqk/(βs*w0*d),500.0f0*nu/(d*d*w0)),4.0f0*σw2*k0/(CDkw*d*d))
        arg1=min(arg1,4.0f0);F1=tanh(arg1^4)
        arg2=min(max(2.0f0*sqk/(βs*w0*d),500.0f0*nu/(d*d*w0)),4.0f0);F2=tanh(arg2^2)
        nut_t=a1*k0/max(a1*w0,Ssr*F2)
        pkcap=10.0f0*βs*k0*w0
        Pk=min(nut_t*Ssr*Ω,pkcap)*gammat[i,j]
        σk=F1*σk1+(1.0f0-F1)*σk2;σw=F1*σw1+(1.0f0-F1)*σw2
        βc=F1*β1+(1.0f0-F1)*β2;γc=F1*γ1+(1.0f0-F1)*γ2
        iv=1/vol[i,j]
        SfE=hypot(Six[i+1,j],Siy[i+1,j])
        dnE=i+1<=NI ? hypot(xc[i+1,j]-xc[i,j],yc[i+1,j]-yc[i,j])+1.0f-30 : vol[i,j]/SfE+1.0f-30
        nfE=0.5f0*(nut[ia,ja]+nut[ia+1,ja])
        SfW=hypot(Six[i,j],Siy[i,j])
        dnW=i-1>=1 ? hypot(xc[i-1,j]-xc[i,j],yc[i-1,j]-yc[i,j])+1.0f-30 : vol[i,j]/SfW+1.0f-30
        nfW=0.5f0*(nut[ia,ja]+nut[ia-1,ja])
        SfN=hypot(Sjx[i,j+1],Sjy[i,j+1])
        dnN=j+1<=NJ ? hypot(xc[i,j+1]-xc[i,j],yc[i,j+1]-yc[i,j])+1.0f-30 : vol[i,j]/SfN+1.0f-30
        nfN=0.5f0*(nut[ia,ja]+nut[ia,ja+1])
        SfS=hypot(Sjx[i,j],Sjy[i,j])
        dnS=if j>1
            hypot(xc[i,j-1]-xc[i,j],yc[i,j-1]-yc[i,j])+1.0f-30
        elseif i<=NIW||i>NIW+NIF
            ip=NI+Int32(1)-i
            hypot(xc[ip,1]-xc[i,1],yc[ip,1]-yc[i,1])+1.0f-30
        else
            vol[i,j]/SfS+1.0f-30
        end
        nfS=0.5f0*(nut[ia,ja]+nut[ia,ja-1])
        u0=ux[ia,ja];v0=uy[ia,ja]
        Uci=(u0*0.5f0*(Six[i,j]+Six[i+1,j])+v0*0.5f0*(Siy[i,j]+Siy[i+1,j]))*iv
        Ucj=(u0*0.5f0*(Sjx[i,j]+Sjx[i,j+1])+v0*0.5f0*(Sjy[i,j]+Sjy[i,j+1]))*iv
        cW=max(Uci,zero(Uci));cE=max(-Uci,zero(Uci));cS=max(Ucj,zero(Ucj));cN=max(-Ucj,zero(Ucj))
        akE[i,j]=(nu+σk*nfE)*SfE/dnE*iv+cE;awE[i,j]=(nu+σw*nfE)*SfE/dnE*iv+cE
        akW[i,j]=(nu+σk*nfW)*SfW/dnW*iv+cW;awW[i,j]=(nu+σw*nfW)*SfW/dnW*iv+cW
        akN[i,j]=(nu+σk*nfN)*SfN/dnN*iv+cN;awN[i,j]=(nu+σw*nfN)*SfN/dnN*iv+cN
        akS[i,j]=(nu+σk*nfS)*SfS/dnS*iv+cS;awS[i,j]=(nu+σw*nfS)*SfS/dnS*iv+cS
        dk[i,j]=βs*w0;sk[i,j]=Pk
        cross=2.0f0*(1.0f0-F1)*σw2/w0*gkw
        prodw=γc/max(nut_t,1.0f-10)*Pk
        # Newton form of the destruction beta*w^2 -> (2 beta w0) w - beta w0^2; negative cross diffusion implicit.
        dw[i,j]=2.0f0*βc*w0+(cross<0 ? -cross/w0 : zero(cross))
        sw[i,j]=prodw+βc*w0*w0+(cross>0 ? cross : zero(cross))
        sf2[i,j]=Ssr*F2
    end
end

struct LabSST{A}
    akW::A;akE::A;akS::A;akN::A;awW::A;awE::A;awS::A;awN::A;dk::A;sk::A;dw::A;sw::A;sf2::A
end
lab_sst_init(s::KSol)=LabSST(ntuple(_->similar(s.dtf),13)...)

function _lab_sst_bc!(s::KSol)
    b=s.backend;NI,NJ,g=Int32(s.NI),Int32(s.NJ),Int32(s.g)
    _k_sst_bc!(b)(s.tk,s.tom,s.nut,s.tnl,s.k_inf,s.w_inf,s.keps,NI,NJ,Int32(s.NIW),Int32(s.NIF),g;ndrange=(s.NI,s.g))
    _k_sst_bc_io!(b)(s.tk,s.tom,s.nut,s.tnl,NI,NJ,g;ndrange=(s.NJ+2s.g,s.g))
end

"One implicit SST step with local pseudo-time diagonal invdt (NI,NJ) [1/time]. Returns max relative changes."
function lab_sst_implicit!(s::KSol,c::LabSST,invdt;relax=1.0,nut_relax=1.0,corrected_wall_metric::Bool=true)
    s.sst&&s.keps==0&&s.lag==Int32(0)&&s.earsm==Int32(0)||throw(ArgumentError("implicit SST prototype: plain SST only"))
    NI,NJ,NIW,NIF,g=s.NI,s.NJ,s.NIW,s.NIF,s.g
    _lab_sst_bc!(s)
    _k_lab_sst_coeffs!(s.backend)(c.akW,c.akE,c.akS,c.akN,c.awW,c.awE,c.awS,c.awN,c.dk,c.sk,c.dw,c.sw,c.sf2,
        s.tk,s.tom,s.nut,s.rho,s.T,s.ux,s.uy,s.xc,s.yc,s.Six,s.Siy,s.Sjx,s.Sjy,s.vol,s.wdist,s.gammat,
        s.nu_lam,s.rho_inf,s.suth,s.air_sutherland,Int32(NI),Int32(NJ),Int32(NIW),Int32(NIF),Int32(g),
        Int32(corrected_wall_metric);ndrange=(NI,NJ))
    idx(i,j)=(j-1)*NI+i;n=NI*NJ
    function solve(aW,aE,aS,aN,D,S,phi,far,iswk)
        I=Int[];Jc=Int[];V=Float64[];rhs=zeros(n);sizehint!(I,6n);sizehint!(Jc,6n);sizehint!(V,6n)
        nu=Float64(s.nu_lam)
        @inbounds for j in 1:NJ,i in 1:NI
            p=idx(i,j);p0=Float64(phi[i+g,j+g])
            if !iswk&&j<=2&&NIW<i<=NIW+NIF          # prescribed wall omega rows
                nuc=Float64(_air_nu_local(s.rho[i+g,j+g],s.T[i+g,j+g],s.nu_lam,s.rho_inf,s.suth,s.air_sutherland))
                dd=max(Float64(s.wdist[i,j]),1e-8)
                push!(I,p);push!(Jc,p);push!(V,1.0);rhs[p]=6nuc/(0.075*dd*dd);continue
            end
            diag=Float64(invdt[i,j])+Float64(D[i,j]);r=Float64(invdt[i,j])*p0+Float64(S[i,j])
            if i>1;a=Float64(aW[i,j]);diag+=a;push!(I,p);push!(Jc,idx(i-1,j));push!(V,-a);end
            if i<NI;a=Float64(aE[i,j]);diag+=a;push!(I,p);push!(Jc,idx(i+1,j));push!(V,-a);end
            a=Float64(aN[i,j])
            if j<NJ;diag+=a;push!(I,p);push!(Jc,idx(i,j+1));push!(V,-a)
            else;diag+=a;r+=a*far;end
            a=Float64(aS[i,j])
            if j>1;diag+=a;push!(I,p);push!(Jc,idx(i,j-1));push!(V,-a)
            elseif i<=NIW||i>NIW+NIF;diag+=a;push!(I,p);push!(Jc,idx(NI+1-i,1));push!(V,-a)
            elseif iswk;diag+=2a;end                 # wall ghost k = -k_P; omega ghost = omega_P
            push!(I,p);push!(Jc,p);push!(V,diag);rhs[p]=r
        end
        reshape(lu(sparse(I,Jc,V,n,n))\rhs,NI,NJ)
    end
    ir=g+1:g+NI;jr=g+1:g+NJ
    kold=Array(view(s.tk,ir,jr));wold=Array(view(s.tom,ir,jr))
    knew=solve(c.akW,c.akE,c.akS,c.akN,c.dk,c.sk,s.tk,Float64(s.k_inf),true)
    wnew=solve(c.awW,c.awE,c.awS,c.awN,c.dw,c.sw,s.tom,Float64(s.w_inf),false)
    knew.=clamp.(kold.+relax.*(knew.-kold),1e-12,1.0);wnew.=max.(wold.+relax.*(wnew.-wold),1e-6)
    dkmax=maximum(abs.(knew.-kold)./max.(abs.(kold),Float64(s.k_inf),1e-12))
    dwmax=maximum(abs.(wnew.-wold)./max.(abs.(wold),Float64(s.w_inf),1e-6))
    view(s.tk,ir,jr).=knew;view(s.tom,ir,jr).=wnew
    nutv=view(s.nut,ir,jr)
    @inbounds for j in 1:NJ,i in 1:NI
        wall=j<=2&&NIW<i<=NIW+NIF
        nt=wall ? knew[i,j]/max(wnew[i,j],1e-6) : 0.31*knew[i,j]/max(0.31*wnew[i,j],Float64(c.sf2[i,j]))
        nutv[i,j]+=nut_relax*(min(nt,0.15)-nutv[i,j])
    end
    _lab_sst_bc!(s)
    (;dkmax,dwmax)
end
