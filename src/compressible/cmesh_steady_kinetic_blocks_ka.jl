# Compact, flux-consistent 4x4 block matrix of the steady A+/C airfoil, the storage and one of the two builders of the
# Newton march's preconditioner (cmesh_steady_newton_ka.jl, cmesh_steady_newton_linear_ka.jl). The exact nonlinear
# residual and matrix-free Jv remain unchanged.
# The convection blocks are first-order KFVS, the viscous ones thin-layer or (fullvisc_block, which the march asks for) the
# compact part of the full stress.
using StaticArrays

@inline function _airfoil_block4(a,i,j)
    SMatrix{4,4,eltype(a),16}(ntuple(k->a[mod(k-1,4)+1,div(k-1,4)+1,i,j],Val(16)))
end

@inline function _airfoil_block4_store!(a,m,i,j)
    for col in 1:4,row in 1:4
        a[row,col,i,j]=m[row,col]
    end
    nothing
end

@inline function _airfoil_vec4(a,i,j,::Type{B}=Float32) where {B<:AbstractFloat}
    SVector{4,B}(a[1][i,j],a[2][i,j],a[3][i,j],a[4][i,j])
end

@inline function _airfoil_vec4_store!(a,v,i,j)
    for row in 1:4
        a[row][i,j]=v[row]
    end
    nothing
end

const _AIRFOIL_KI4 = SMatrix{4,4,Float32,16}(
    1f0,0f0,0f0,0f0, 0f0,1f0,0f0,0f0,
    0f0,0f0,1f0,0f0, 0f0,0f0,0f0,1f0)
const _AIRFOIL_KV4 = SMatrix{4,4,Float32,16}(
    0f0,0f0,0f0,0f0, 0f0,1f0,0f0,0f0,
    0f0,0f0,1f0,0f0, 0f0,0f0,0f0,1f0)

struct AirfoilKineticBlockWorkspace{A}
    face_i_left::A
    face_i_right::A
    face_j_left::A
    face_j_right::A
    lower_i::A
    upper_i::A
    lower_j::A
    upper_j::A
    diagonal::A
    fullvisc_block::Bool
end

function build_airfoil_kinetic_block_workspace(s::KSol;fullvisc_block::Bool=false,
                                                block_scalar_type::Type{<:AbstractFloat}=Float32)
    block_scalar_type in (Float32,Float64)||throw(ArgumentError("Block preconditioner precision must be Float32 or Float64"))
    b4(ni,nj)=similar(s.dtf,block_scalar_type,4,4,ni,nj)
    AirfoilKineticBlockWorkspace(
        b4(s.NI+1,s.NJ),b4(s.NI+1,s.NJ),
        b4(s.NI,s.NJ+1),b4(s.NI,s.NJ+1),
        b4(s.NI,s.NJ),b4(s.NI,s.NJ),
        b4(s.NI,s.NJ),b4(s.NI,s.NJ),
        b4(s.NI,s.NJ),fullvisc_block)
end

# Differentiate the compact correction of the production full-stress face
# flux with frozen Green-Gauss gradients and transport coefficients. Both
# momentum cross terms and the temperature conduction are kept. The full
# residual/Jv still differentiates every gradient and material property.
@inline function _airfoil_primitive_jacobian(q,eint)
    B=eltype(q)
    r,u,v,_=_airfoil_primitive4(q,eint)
    ir=1f0/r
    h=ir/eint
    hcat(SVector{3,B}(-u*ir,-v*ir,(-q[4]*ir+u*u+v*v)*h),
         SVector{3,B}(ir,0f0,-u*h),
         SVector{3,B}(0f0,ir,-v*h),
         SVector{3,B}(0f0,0f0,h))
end

@inline function _airfoil_fullvisc_face_jacobians(ql,qr,gl,gr,
    dxc,dyc,nxr,nyr,mu,ke,eint)
    B=eltype(ql)
    _,ul,vl,tl=_airfoil_primitive4(ql,eint)
    _,ur,vr,tr=_airfoil_primitive4(qr,eint)
    area=hypot(nxr,nyr);nx=nxr/area;ny=nyr/area
    fvx,fvy,_=_viscous_face_full(gl...,gr...,
        ul,vl,tl,ur,vr,tr,dxc,dyc,nx,ny,area,mu,ke)
    invd=1f0/(dxc*dxc+dyc*dyc+1f-30)
    fac=mu*area*invd
    axu=fac*(1.3333334f0*dxc*nx+dyc*ny)
    ayu=fac*(dyc*nx-0.6666667f0*dxc*ny)
    axv=fac*(-0.6666667f0*dyc*nx+dxc*ny)
    ayv=fac*(dxc*nx+1.3333334f0*dyc*ny)
    at=ke*area*invd*(dxc*nx+dyc*ny)
    uf=0.5f0*(ul+ur);vf=0.5f0*(vl+vr)
    left=hcat(
        SVector{4,B}(0f0, axu, ayu,-0.5f0*fvx+uf*axu+vf*ayu),
        SVector{4,B}(0f0, axv, ayv,-0.5f0*fvy+uf*axv+vf*ayv),
        SVector{4,B}(0f0, 0f0, 0f0, at))
    right=hcat(
        SVector{4,B}(0f0,-axu,-ayu,-0.5f0*fvx-uf*axu-vf*ayu),
        SVector{4,B}(0f0,-axv,-ayv,-0.5f0*fvy-uf*axv-vf*ayv),
        SVector{4,B}(0f0, 0f0, 0f0,-at))
    left*_airfoil_primitive_jacobian(ql,eint),
    right*_airfoil_primitive_jacobian(qr,eint)
end

@inline function _airfoil_face_transport(rhol,rhor,tl,tr,nutl,nutr,
    nu_lam,rho_inf,suth,air_sutherland,sst_on,drot,::Type{B}=Float32) where {B<:AbstractFloat}
    rf=0.5f0*(rhol+rhor)
    nt=sst_on==Int32(1) ? 0.5f0*(nutl+nutr) : 0f0
    fmu=_mufac(0.5f0*(tl+tr),suth)
    cp=0.5f0*(5f0+drot)*_gas_cs2(B)
    if air_sutherland!=Int32(0)
        mu=rho_inf*nu_lam*fmu+rf*nt
        ke=cp*(rho_inf*nu_lam*fmu/0.71f0+rf*nt/0.9f0)
    else
        mu=rf*(nu_lam*fmu+nt)
        ke=rf*cp*(nu_lam*fmu/0.71f0+nt/0.9f0)
    end
    mu,ke
end

@inline function _airfoil_conserved4(r,u,v,t,eint,::Type{B}=Float32) where {B<:AbstractFloat}
    SVector{4,B}(r,r*u,r*v,r*(eint*t+0.5f0*(u*u+v*v)))
end

@inline function _airfoil_primitive4(q,eint)
    r=q[1];u=q[2]/r;v=q[3]/r
    t=(q[4]/r-0.5f0*(u*u+v*v))/eint
    (r,u,v,t)
end

# Repeating each side of the six-state stencil exactly suppresses the
# reconstruction slopes. This preserves the production KFVS quadrature,
# including its moving face frame, instead of substituting Euler/Roe fluxes.
@inline function _airfoil_kinetic_flux2(ql,qr,nxr,nyr,
                                       cxa,cya,cza,wa,drot,eint)
    rl,ul,vl,tl=_airfoil_primitive4(ql,eint)
    rr,ur,vr,tr=_airfoil_primitive4(qr,eint)
    area=hypot(nxr,nyr);nx=nxr/area;ny=nyr/area
    fr,fmx,fmy,fe=_fvflux_normal6(
        rl,ul,vl,tl, rl,ul,vl,tl, rl,ul,vl,tl,
        rr,ur,vr,tr, rr,ur,vr,tr, rr,ur,vr,tr,
        nx,ny,area,cxa,cya,cza,wa,drot,Int32(0))
    SVector{4,eltype(ql)}(fr,fmx,fmy,fe)
end

@inline function _airfoil_kinetic_fd_h(q,k)
    r=q[1]
    u=q[2]/r;v=q[3]/r
    e=q[4]-0.5f0*r*(u*u+v*v)
    scale=k==1 ? r : (k==4 ? max(e,abs(q[4])) : max(abs(q[k]),0.2f0*r))
    h=1.0f-3*max(scale,1.0f-4)
    k==1 && (h=min(h,0.1f0*r))
    k==4 && (h=min(h,0.1f0*e))
    k==2 && (h=min(h,0.1f0*e/max(abs(u),1f-3)))
    k==3 && (h=min(h,0.1f0*e/max(abs(v),1f-3)))
    h
end

@inline function _airfoil_kinetic_face_jacobians(ql,qr,nxr,nyr,
                                                cxa,cya,cza,wa,drot,eint)
    lcols=ntuple(Val(4)) do k
        h=_airfoil_kinetic_fd_h(ql,k)
        qp=setindex(ql,ql[k]+h,k);qm=setindex(ql,ql[k]-h,k)
        (_airfoil_kinetic_flux2(qp,qr,nxr,nyr,cxa,cya,cza,wa,drot,eint)-
         _airfoil_kinetic_flux2(qm,qr,nxr,nyr,cxa,cya,cza,wa,drot,eint))/(2f0*h)
    end
    rcols=ntuple(Val(4)) do k
        h=_airfoil_kinetic_fd_h(qr,k)
        qp=setindex(qr,qr[k]+h,k);qm=setindex(qr,qr[k]-h,k)
        (_airfoil_kinetic_flux2(ql,qp,nxr,nyr,cxa,cya,cza,wa,drot,eint)-
         _airfoil_kinetic_flux2(ql,qm,nxr,nyr,cxa,cya,cza,wa,drot,eint))/(2f0*h)
    end
    hcat(lcols...),hcat(rcols...)
end

# The production analytic wall flux has zero mass/energy convection and
# pressure traction p*S. This is its conservative-variable pressure block.
@inline function _airfoil_wall_pressure_jacobian(u,v,nxr,nyr,eint,::Type{B}=Float32) where {B<:AbstractFloat}
    gm1=_gas_cs2(B)/eint
    dp=SVector{4,B}(0.5f0*gm1*(u*u+v*v),-gm1*u,-gm1*v,gm1)
    hcat(SVector{4,B}(0f0,dp[1]*nxr,dp[1]*nyr,0f0),
         SVector{4,B}(0f0,dp[2]*nxr,dp[2]*nyr,0f0),
         SVector{4,B}(0f0,dp[3]*nxr,dp[3]*nyr,0f0),
         SVector{4,B}(0f0,dp[4]*nxr,dp[4]*nyr,0f0))
end

@kernel function _k_airfoil_kinetic_i_faces!(left,right,
    @Const(rho),@Const(ux),@Const(uy),@Const(T),
    @Const(Six),@Const(Siy),@Const(cxa),@Const(cya),@Const(cza),@Const(wa),
    @Const(xc),@Const(yc),@Const(nut),
    @Const(gux),@Const(guy),@Const(gvx),@Const(gvy),@Const(gTx),@Const(gTy),
    drot,eint,nu_lam,rho_inf,
    suth,air_sutherland::Int32,sst_on::Int32,
    fullvisc_block::Int32,NI::Int32,NJ::Int32,g::Int32)
    i,j=@index(Global,NTuple)
    B=eltype(left)
    @inbounds if i<=NI+1 && j<=NJ
        ia=i+g;ja=j+g
        ql=_airfoil_conserved4(rho[ia-1,ja],ux[ia-1,ja],uy[ia-1,ja],T[ia-1,ja],eint,B)
        qr=_airfoil_conserved4(rho[ia,ja],ux[ia,ja],uy[ia,ja],T[ia,ja],eint,B)
        a,b=_airfoil_kinetic_face_jacobians(ql,qr,Six[i,j],Siy[i,j],
            cxa,cya,cza,wa,drot,eint)
        if fullvisc_block==Int32(1) && 2<=i<=NI && nu_lam>0f0
            gl=SVector{6,B}(gux[i-1,j],guy[i-1,j],gvx[i-1,j],
                                   gvy[i-1,j],gTx[i-1,j],gTy[i-1,j])
            gr=SVector{6,B}(gux[i,j],guy[i,j],gvx[i,j],
                                   gvy[i,j],gTx[i,j],gTy[i,j])
            dxc=xc[i,j]-xc[i-1,j]
            dyc=yc[i,j]-yc[i-1,j]
            mu,ke=_airfoil_face_transport(rho[ia-1,ja],rho[ia,ja],
                T[ia-1,ja],T[ia,ja],nut[ia-1,ja],nut[ia,ja],
                nu_lam,rho_inf,suth,air_sutherland,sst_on,drot,B)
            va,vb=_airfoil_fullvisc_face_jacobians(ql,qr,gl,gr,
                dxc,dyc,Six[i,j],Siy[i,j],mu,ke,eint)
            a+=va;b+=vb
        end
        _airfoil_block4_store!(left,a,i,j)
        _airfoil_block4_store!(right,b,i,j)
    end
end

@kernel function _k_airfoil_kinetic_j_faces!(left,right,
    @Const(rho),@Const(ux),@Const(uy),@Const(T),
    @Const(Sjx),@Const(Sjy),@Const(cxa),@Const(cya),@Const(cza),@Const(wa),
    @Const(xc),@Const(yc),@Const(nut),
    @Const(gux),@Const(guy),@Const(gvx),@Const(gvy),@Const(gTx),@Const(gTy),
    drot,eint,nu_lam,rho_inf,
    suth,air_sutherland::Int32,sst_on::Int32,
    fullvisc_block::Int32,NI::Int32,NJ::Int32,
    NIW::Int32,NIF::Int32,g::Int32)
    i,j=@index(Global,NTuple)
    B=eltype(left)
    @inbounds if i<=NI && j<=NJ+1
        ia=i+g;ja=j+g
        if j==1 && NIW<i<=NIW+NIF
            b=_airfoil_wall_pressure_jacobian(ux[ia,ja],uy[ia,ja],
                Sjx[i,j],Sjy[i,j],eint,B)
            _airfoil_block4_store!(left,zero(SMatrix{4,4,B,16}),i,j)
            _airfoil_block4_store!(right,b,i,j)
        else
            ql=_airfoil_conserved4(rho[ia,ja-1],ux[ia,ja-1],uy[ia,ja-1],T[ia,ja-1],eint,B)
            qr=_airfoil_conserved4(rho[ia,ja],ux[ia,ja],uy[ia,ja],T[ia,ja],eint,B)
            a,b=_airfoil_kinetic_face_jacobians(ql,qr,Sjx[i,j],Sjy[i,j],
                cxa,cya,cza,wa,drot,eint)
            if fullvisc_block==Int32(1) && 2<=j<=NJ && nu_lam>0f0
                gl=SVector{6,B}(gux[i,j-1],guy[i,j-1],gvx[i,j-1],
                                       gvy[i,j-1],gTx[i,j-1],gTy[i,j-1])
                gr=SVector{6,B}(gux[i,j],guy[i,j],gvx[i,j],
                                       gvy[i,j],gTx[i,j],gTy[i,j])
                dxc=xc[i,j]-xc[i,j-1]
                dyc=yc[i,j]-yc[i,j-1]
                mu,ke=_airfoil_face_transport(rho[ia,ja-1],rho[ia,ja],
                    T[ia,ja-1],T[ia,ja],nut[ia,ja-1],nut[ia,ja],
                    nu_lam,rho_inf,suth,air_sutherland,sst_on,drot,B)
                va,vb=_airfoil_fullvisc_face_jacobians(ql,qr,gl,gr,
                    dxc,dyc,Sjx[i,j],Sjy[i,j],mu,ke,eint)
                a+=va;b+=vb
            end
            _airfoil_block4_store!(left,a,i,j)
            _airfoil_block4_store!(right,b,i,j)
        end
    end
end

# A local thin-layer viscous block adds momentum and energy damping. The
# production full Green-Gauss stress is retained only in the nonlinear/Jv path.
@kernel function _k_airfoil_kinetic_coeffs!(lower_i,upper_i,lower_j,upper_j,diagonal,
    @Const(fi_l),@Const(fi_r),@Const(fj_l),@Const(fj_r),
    @Const(d0),@Const(rho),@Const(T),@Const(nut),
    @Const(Six),@Const(Siy),@Const(Sjx),@Const(Sjy),@Const(vol),
    nu_lam,rho_inf,suth,air_sutherland::Int32,
    sst_on::Int32,fullvisc_block::Int32,
    NI::Int32,NJ::Int32,NIW::Int32,NIF::Int32,g::Int32)
    i,j=@index(Global,NTuple)
    @inbounds if i<=NI && j<=NJ
        ia=i+g;ja=j+g
        nu=_air_nu_local(rho[ia,ja],T[ia,ja],nu_lam,rho_inf,suth,air_sutherland)+
            (sst_on==Int32(1) ? nut[ia,ja] : 0f0)
        invv=1f0/max(vol[i,j],1f-30)
        rw=2f0*nu*(Six[i,j]^2+Siy[i,j]^2)*invv
        re=2f0*nu*(Six[i+1,j]^2+Siy[i+1,j]^2)*invv
        rs=2f0*nu*(Sjx[i,j]^2+Sjy[i,j]^2)*invv
        rn=2f0*nu*(Sjx[i,j+1]^2+Sjy[i,j+1]^2)*invv
        if fullvisc_block==Int32(1)
            rw=i==1 ? rw : 0f0
            re=i==NI ? re : 0f0
            rs=j==1 ? rs : 0f0
            rn=j==NJ ? rn : 0f0
        end
        d=d0[i,j]*_AIRFOIL_KI4+
            _airfoil_block4(fi_l,i+1,j)-_airfoil_block4(fi_r,i,j)+
            _airfoil_block4(fj_l,i,j+1)-_airfoil_block4(fj_r,i,j)+
            (rw+re+rs+rn)*_AIRFOIL_KV4
        wake=j==1 && (i<=NIW || i>NIW+NIF)
        lw=i>1 ? -_airfoil_block4(fi_l,i,j)-rw*_AIRFOIL_KV4 : zero(d)
        ue=i<NI ? _airfoil_block4(fi_r,i+1,j)-re*_AIRFOIL_KV4 : zero(d)
        ls=(j>1 || wake) ? -_airfoil_block4(fj_l,i,j)-rs*_AIRFOIL_KV4 : zero(d)
        un=j<NJ ? _airfoil_block4(fj_r,i,j+1)-rn*_AIRFOIL_KV4 : zero(d)
        _airfoil_block4_store!(lower_i,lw,i,j)
        _airfoil_block4_store!(upper_i,ue,i,j)
        _airfoil_block4_store!(lower_j,ls,i,j)
        _airfoil_block4_store!(upper_j,un,i,j)
        _airfoil_block4_store!(diagonal,d,i,j)
    end
end

function _airfoil_kinetic_build!(s::KSol,w::AirfoilKineticBlockWorkspace,d0)
    b=s.backend;ni=Int32(s.NI);nj=Int32(s.NJ);g=Int32(s.g)
    fullvisc_block=Int32(w.fullvisc_block)
    _k_airfoil_kinetic_i_faces!(b)(w.face_i_left,w.face_i_right,
        s.rho,s.ux,s.uy,s.T,s.Six,s.Siy,s.cxa,s.cya,s.cza,s.wa,
        s.xc,s.yc,s.nut,s.gux,s.guy,s.gvx,s.gvy,s.gTx,s.gTy,
        s.drot,s.eint,s.nu_lam,s.rho_inf,s.suth,s.air_sutherland,Int32(s.sst),
        fullvisc_block,ni,nj,g;ndrange=(s.NI+1,s.NJ))
    _k_airfoil_kinetic_j_faces!(b)(w.face_j_left,w.face_j_right,
        s.rho,s.ux,s.uy,s.T,s.Sjx,s.Sjy,s.cxa,s.cya,s.cza,s.wa,
        s.xc,s.yc,s.nut,s.gux,s.guy,s.gvx,s.gvy,s.gTx,s.gTy,
        s.drot,s.eint,s.nu_lam,s.rho_inf,s.suth,s.air_sutherland,Int32(s.sst),
        fullvisc_block,ni,nj,Int32(s.NIW),Int32(s.NIF),g;
        ndrange=(s.NI,s.NJ+1))
    _k_airfoil_kinetic_coeffs!(b)(w.lower_i,w.upper_i,w.lower_j,w.upper_j,w.diagonal,
        w.face_i_left,w.face_i_right,w.face_j_left,w.face_j_right,d0,
        s.rho,s.T,s.nut,s.Six,s.Siy,s.Sjx,s.Sjy,s.vol,
        s.nu_lam,s.rho_inf,s.suth,s.air_sutherland,Int32(s.sst),
        fullvisc_block,ni,nj,Int32(s.NIW),Int32(s.NIF),g;ndrange=(s.NI,s.NJ))
    nothing
end

@inline function _airfoil_block_cut_cell(l,m,lower,upper,NI,NJ,NIW,NIF)
    if l<=NIF
        i=NIW+l;j=m
        lo=m>1 ? _airfoil_block4(lower,i,j) : zero(SMatrix{4,4,eltype(lower),16})
        hi=m<NJ ? _airfoil_block4(upper,i,j) : zero(SMatrix{4,4,eltype(lower),16})
    else
        w=l-NIF;ip=NI+Int32(1)-w
        if m<=NJ
            i=ip;j=NJ+Int32(1)-m
            lo=j<NJ ? _airfoil_block4(upper,i,j) : zero(SMatrix{4,4,eltype(lower),16})
            hi=_airfoil_block4(lower,i,j)
        else
            i=w;j=m-NJ
            lo=_airfoil_block4(lower,i,j)
            hi=j<NJ ? _airfoil_block4(upper,i,j) : zero(SMatrix{4,4,eltype(lower),16})
        end
    end
    (i,j,lo,hi)
end
