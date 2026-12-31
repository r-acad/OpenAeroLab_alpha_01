# Prototype (private): scalar 5-point systems of the implicit SST step, solved by GMRES preconditioned with
# alternating zebra line relaxation (no sparse LU). Included into CMeshSolverKA after sst_implicit.jl.
# Row: cP*phi_P + cW*phi_W + cE*phi_E + cS*phi_S + cN*phi_N = rhs, with phi_S of a wake cell at j=1 its cut partner.

struct LabScalar{A}
    cW::A;cE::A;cS::A;cN::A;cP::A;rhs::A;r::A;work::A
    jcolor::Vector{Int32};njcolor::Int
end
lab_scalar_init(s::KSol,L::LabLines)=LabScalar(ntuple(_->similar(s.dtf),8)...,L.jcolor,L.njcolor)

# Assemble one scalar system from the SST coefficients (same boundary logic as the LU prototype).
@kernel function _k_lab_sst_system!(cW,cE,cS,cN,cP,rhs,@Const(aW),@Const(aE),@Const(aS),@Const(aN),@Const(D),@Const(S),
    @Const(phi),@Const(invdt),@Const(rho),@Const(T),@Const(wdist),far,isk::Int32,
    nu_inf,rho_inf,suth,air_sutherland::Int32,NI::Int32,NJ::Int32,NIW::Int32,NIF::Int32,g::Int32)
    i,j=@index(Global,NTuple)
    @inbounds if i<=NI&&j<=NJ
        z=zero(eltype(cP))
        if isk==Int32(0)&&j<=2&&NIW<i<=NIW+NIF
            nu=_air_nu_local(rho[i+g,j+g],T[i+g,j+g],nu_inf,rho_inf,suth,air_sutherland)
            d=max(wdist[i,j],oftype(nu,1e-8))
            cW[i,j]=z;cE[i,j]=z;cS[i,j]=z;cN[i,j]=z;cP[i,j]=one(z);rhs[i,j]=6*nu/(oftype(nu,0.075)*d*d)
        else
            diag=invdt[i,j]+D[i,j];r=invdt[i,j]*phi[i+g,j+g]+S[i,j]
            w=z;e=z;so=z;no=z
            if i>1;diag+=aW[i,j];w=-aW[i,j];end
            if i<NI;diag+=aE[i,j];e=-aE[i,j];end
            diag+=aN[i,j]
            if j<NJ;no=-aN[i,j];else;r+=aN[i,j]*far;end
            if j>1||i<=NIW||i>NIW+NIF
                diag+=aS[i,j];so=-aS[i,j]
            elseif isk==Int32(1)
                diag+=2*aS[i,j]
            end
            cW[i,j]=w;cE[i,j]=e;cS[i,j]=so;cN[i,j]=no;cP[i,j]=diag;rhs[i,j]=r
        end
    end
end

@inline function _lab_scalar_south(x,i,j,NI,NIW,NIF)
    @inbounds j>1 ? x[i,j-Int32(1)] : ((i<=NIW||i>NIW+NIF) ? x[NI+Int32(1)-i,Int32(1)] : zero(eltype(x)))
end

# r = b - A x
@kernel function _k_lab_scalar_residual!(r,@Const(b),@Const(x),@Const(cW),@Const(cE),@Const(cS),@Const(cN),@Const(cP),
    NI::Int32,NJ::Int32,NIW::Int32,NIF::Int32)
    i,j=@index(Global,NTuple)
    @inbounds if i<=NI&&j<=NJ
        acc=cP[i,j]*x[i,j]+cS[i,j]*_lab_scalar_south(x,i,j,NI,NIW,NIF)
        if i>1;acc+=cW[i,j]*x[i-Int32(1),j];end
        if i<NI;acc+=cE[i,j]*x[i+Int32(1),j];end
        if j<NJ;acc+=cN[i,j]*x[i,j+Int32(1)];end
        r[i,j]=b[i,j]-acc
    end
end

# Cell m of j-line l and its (previous, next) off-diagonal coefficients along the line.
@inline function _lab_scalar_cut_cell(l,m,cS,cN,NI,NJ,NIW,NIF)
    @inbounds if l<=NIF
        i=NIW+l;j=m
        (i,j,j>1 ? cS[i,j] : zero(eltype(cS)),j<NJ ? cN[i,j] : zero(eltype(cS)))
    else
        w=l-NIF;ip=NI+Int32(1)-w
        if m<=NJ
            j=NJ+Int32(1)-m
            (ip,j,j<NJ ? cN[ip,j] : zero(eltype(cS)),cS[ip,j])
        else
            j=m-NJ
            (w,j,cS[w,j],j<NJ ? cN[w,j] : zero(eltype(cS)))
        end
    end
end

# x += T_j^-1 r on the j-lines of one colour (Thomas; r and work are overwritten on those lines).
@kernel function _k_lab_scalar_jline!(x,r,work,@Const(cS),@Const(cN),@Const(cP),@Const(color),c::Int32,
    NI::Int32,NJ::Int32,NIW::Int32,NIF::Int32)
    l=@index(Global,Linear)
    @inbounds if l<=NIW+NIF&&color[l]==c
        count=l<=NIF ? NJ : Int32(2)*NJ
        cp=zero(eltype(x));dp=zero(eltype(x))
        for m in Int32(1):count
            i,j,lo,hi=_lab_scalar_cut_cell(l,m,cS,cN,NI,NJ,NIW,NIF)
            den=cP[i,j]-lo*cp
            cp=hi/den;dp=(r[i,j]-lo*dp)/den
            work[i,j]=cp;r[i,j]=dp
        end
        next=zero(eltype(x))
        for m in count:Int32(-1):Int32(1)
            i,j,_,_=_lab_scalar_cut_cell(l,m,cS,cN,NI,NJ,NIW,NIF)
            next=r[i,j]-work[i,j]*next
            x[i,j]+=next
        end
    end
end

@kernel function _k_lab_scalar_iline!(x,r,work,@Const(cW),@Const(cE),@Const(cP),c::Int32,NI::Int32,NJ::Int32)
    j=@index(Global,Linear)
    @inbounds if j<=NJ&&(j&Int32(1))==c
        cp=zero(eltype(x));dp=zero(eltype(x))
        for i in Int32(1):NI
            lo=i>1 ? cW[i,j] : zero(eltype(x))
            den=cP[i,j]-lo*cp
            cp=(i<NI ? cE[i,j] : zero(eltype(x)))/den;dp=(r[i,j]-lo*dp)/den
            work[i,j]=cp;r[i,j]=dp
        end
        next=zero(eltype(x))
        for i in NI:Int32(-1):Int32(1)
            next=r[i,j]-work[i,j]*next
            x[i,j]+=next
        end
    end
end

function lab_scalar_precond!(x,b,s::KSol,q::LabScalar;sweeps::Int=1)
    bk=s.backend;ni,nj,niw,nif=Int32(s.NI),Int32(s.NJ),Int32(s.NIW),Int32(s.NIF)
    fill!(x,0);first=true
    resid!()=if first
        copyto!(q.r,b);first=false
    else
        _k_lab_scalar_residual!(bk)(q.r,b,x,q.cW,q.cE,q.cS,q.cN,q.cP,ni,nj,niw,nif;ndrange=(s.NI,s.NJ))
    end
    for _ in 1:sweeps
        for c in 0:q.njcolor-1
            resid!()
            _k_lab_scalar_jline!(bk)(x,q.r,q.work,q.cS,q.cN,q.cP,q.jcolor,Int32(c),ni,nj,niw,nif;ndrange=s.NIW+s.NIF)
        end
        for c in 0:1
            resid!()
            _k_lab_scalar_iline!(bk)(x,q.r,q.work,q.cW,q.cE,q.cP,Int32(c),ni,nj;ndrange=s.NJ)
        end
    end
    x
end

"Solve the assembled scalar system from the initial guess phi0 (NI,NJ); returns (solution, iterations, relative residual)."
function lab_scalar_solve!(s::KSol,q::LabScalar,phi0;tol=1e-3,maxit=60,sweeps=1)
    NI,NJ=s.NI,s.NJ;bk=s.backend;ni,nj,niw,nif=Int32(NI),Int32(NJ),Int32(s.NIW),Int32(s.NIF)
    R2(v)=reshape(v,NI,NJ)
    # Solve for the correction e: A e = rhs - A phi0, so the tolerance is relative to the initial defect.
    b0=similar(phi0)
    _k_lab_scalar_residual!(bk)(b0,q.rhs,phi0,q.cW,q.cE,q.cS,q.cN,q.cP,ni,nj,niw,nif;ndrange=(NI,NJ))
    zero0=fill!(similar(phi0),0)
    A!(y,x)=(_k_lab_scalar_residual!(bk)(R2(y),zero0,R2(x),q.cW,q.cE,q.cS,q.cN,q.cP,ni,nj,niw,nif;ndrange=(NI,NJ));y.*=-1;y)
    P!(z,v)=(lab_scalar_precond!(R2(z),R2(v),s,q;sweeps);z)
    e,its,hist=lab_gmres(A!,P!,vec(Array(b0));tol,restart=maxit,maxit)
    phi0.+R2(e),its,hist[end]
end

"Implicit SST step with the line-relaxation solver (same equations as lab_sst_implicit!)."
function lab_sst_implicit_lines!(s::KSol,c::LabSST,q::LabScalar,invdt;relax=1.0,nut_relax=1.0,tol=1e-3,
        corrected_wall_metric::Bool=true)
    s.sst&&s.keps==0&&s.lag==Int32(0)&&s.earsm==Int32(0)||throw(ArgumentError("implicit SST prototype: plain SST only"))
    NI,NJ,NIW,NIF,g=s.NI,s.NJ,s.NIW,s.NIF,s.g;bk=s.backend
    _lab_sst_bc!(s)
    _k_lab_sst_coeffs!(bk)(c.akW,c.akE,c.akS,c.akN,c.awW,c.awE,c.awS,c.awN,c.dk,c.sk,c.dw,c.sw,c.sf2,
        s.tk,s.tom,s.nut,s.rho,s.T,s.ux,s.uy,s.xc,s.yc,s.Six,s.Siy,s.Sjx,s.Sjy,s.vol,s.wdist,s.gammat,
        s.nu_lam,s.rho_inf,s.suth,s.air_sutherland,Int32(NI),Int32(NJ),Int32(NIW),Int32(NIF),Int32(g),
        Int32(corrected_wall_metric);ndrange=(NI,NJ))
    ir=g+1:g+NI;jr=g+1:g+NJ
    kold=Array(view(s.tk,ir,jr));wold=Array(view(s.tom,ir,jr))
    system!(aW,aE,aS,aN,D,S,phi,far,isk)=_k_lab_sst_system!(bk)(q.cW,q.cE,q.cS,q.cN,q.cP,q.rhs,aW,aE,aS,aN,D,S,phi,invdt,
        s.rho,s.T,s.wdist,eltype(q.cP)(far),Int32(isk),s.nu_lam,s.rho_inf,s.suth,s.air_sutherland,
        Int32(NI),Int32(NJ),Int32(NIW),Int32(NIF),Int32(g);ndrange=(NI,NJ))
    system!(c.akW,c.akE,c.akS,c.akN,c.dk,c.sk,s.tk,s.k_inf,1)
    knew,kits,klin=lab_scalar_solve!(s,q,kold;tol)
    system!(c.awW,c.awE,c.awS,c.awN,c.dw,c.sw,s.tom,s.w_inf,0)
    wnew,wits,wlin=lab_scalar_solve!(s,q,wold;tol)
    knew.=clamp.(kold.+relax.*(knew.-kold),1e-12,1.0);wnew.=max.(wold.+relax.*(wnew.-wold),1e-6)
    dkmax=maximum(abs.(knew.-kold)./max.(abs.(kold),Float64(s.k_inf),1e-12))
    dwmax=maximum(abs.(wnew.-wold)./max.(abs.(wold),Float64(s.w_inf),1e-6))
    view(s.tk,ir,jr).=knew;view(s.tom,ir,jr).=wnew
    nutv=view(s.nut,ir,jr);sf2=c.sf2
    @inbounds for j in 1:NJ,i in 1:NI
        wall=j<=2&&NIW<i<=NIW+NIF
        nt=wall ? knew[i,j]/max(wnew[i,j],1e-6) : 0.31*knew[i,j]/max(0.31*wnew[i,j],Float64(sf2[i,j]))
        nutv[i,j]+=nut_relax*(min(nt,0.15)-nutv[i,j])
    end
    _lab_sst_bc!(s)
    (;dkmax,dwmax,kits,wits,klin,wlin)
end
