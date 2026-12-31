# Prototype (private): first-order ROE (characteristic upwind) face Jacobians for the preconditioner matrix,
# in place of the first-order kinetic (KFVS) ones. The production residual is untouched. KFVS dissipation scales
# with the thermal speed for every wave, so its first-order matrix badly over-damps convective modes where
# u << c (boundary layer); the Roe matrix damps them with |u_n|. Viscous, wall and cut treatment as before.
# Included into CMeshSolverKA after flowlin.jl. Ideal gas: p = cs2*rho*T, e = eint*T, gamma-1 = cs2/eint.

@inline function _lab_euler_jacobian(q,nx,ny,g1)
    B=eltype(q);r=q[1];u=q[2]/r;v=q[3]/r;q2=u*u+v*v
    p=g1*(q[4]-r*q2/2);H=(q[4]+p)/r;un=u*nx+v*ny;phi=g1*q2/2
    SMatrix{4,4,B,16}(
        0,           nx*phi-u*un,        ny*phi-v*un,        (phi-H)*un,
        nx,          un+(1-g1)*u*nx,     v*nx-g1*u*ny,       H*nx-g1*u*un,
        ny,          u*ny-g1*v*nx,       un+(1-g1)*v*ny,     H*ny-g1*v*un,
        0,           g1*nx,              g1*ny,              (1+g1)*un)
end

# |A| (unit normal) at the arithmetic-average state, eigenvalues floored at delta*(|un|+c).
@inline function _lab_roe_abs(ql,qr,nx,ny,g1,delta)
    B=eltype(ql)
    rl=ql[1];ul=ql[2]/rl;vl=ql[3]/rl;Hl=(ql[4]+g1*(ql[4]-rl*(ul*ul+vl*vl)/2))/rl
    rr=qr[1];ur=qr[2]/rr;vr=qr[3]/rr;Hr=(qr[4]+g1*(qr[4]-rr*(ur*ur+vr*vr)/2))/rr
    u=(ul+ur)/2;v=(vl+vr)/2;H=(Hl+Hr)/2;q2=u*u+v*v
    c=sqrt(max(g1*(H-q2/2),B(1e-12)));un=u*nx+v*ny
    floor=delta*(abs(un)+c)
    l1=max(abs(un),floor);l2=max(abs(un+c),floor);l3=max(abs(un-c),floor)
    a=(l2+l3)/2-l1;b=(l2-l3)/2
    R1=SVector{4,B}(1,u,v,H);N=SVector{4,B}(0,nx,ny,un)
    L1=SVector{4,B}(q2/2,-u,-v,1);Mv=SVector{4,B}(-un,nx,ny,0)
    l1*SMatrix{4,4,B,16}(1,0,0,0,0,1,0,0,0,0,1,0,0,0,0,1)+
        R1*(a*g1/(c*c)*L1+b/c*Mv)'+N*(a*Mv+b*g1/c*L1)'
end

@inline function _lab_roe_face_jacobians(ql,qr,nxr,nyr,g1,delta)
    area=hypot(nxr,nyr);nx=nxr/area;ny=nyr/area
    ab=_lab_roe_abs(ql,qr,nx,ny,g1,delta)*area
    (_lab_euler_jacobian(ql,nxr,nyr,g1)+ab)/2,(_lab_euler_jacobian(qr,nxr,nyr,g1)-ab)/2
end

@kernel function _k_lab_roe_i_faces!(left,right,@Const(rho),@Const(ux),@Const(uy),@Const(T),
    @Const(Six),@Const(Siy),@Const(xc),@Const(yc),@Const(nut),
    @Const(gux),@Const(guy),@Const(gvx),@Const(gvy),@Const(gTx),@Const(gTy),
    drot,eint,nu_lam,rho_inf,suth,air_sutherland::Int32,sst_on::Int32,delta,NI::Int32,NJ::Int32,g::Int32)
    i,j=@index(Global,NTuple)
    B=eltype(left)
    @inbounds if i<=NI+1&&j<=NJ
        ia=i+g;ja=j+g;g1=_gas_cs2(B)/eint
        ql=_airfoil_conserved4(rho[ia-1,ja],ux[ia-1,ja],uy[ia-1,ja],T[ia-1,ja],eint,B)
        qr=_airfoil_conserved4(rho[ia,ja],ux[ia,ja],uy[ia,ja],T[ia,ja],eint,B)
        a,b=_lab_roe_face_jacobians(ql,qr,Six[i,j],Siy[i,j],g1,delta)
        if 2<=i<=NI&&nu_lam>0
            gl=SVector{6,B}(gux[i-1,j],guy[i-1,j],gvx[i-1,j],gvy[i-1,j],gTx[i-1,j],gTy[i-1,j])
            gr=SVector{6,B}(gux[i,j],guy[i,j],gvx[i,j],gvy[i,j],gTx[i,j],gTy[i,j])
            mu,ke=_airfoil_face_transport(rho[ia-1,ja],rho[ia,ja],T[ia-1,ja],T[ia,ja],nut[ia-1,ja],nut[ia,ja],
                nu_lam,rho_inf,suth,air_sutherland,sst_on,drot,B)
            va,vb=_airfoil_fullvisc_face_jacobians(ql,qr,gl,gr,xc[i,j]-xc[i-1,j],yc[i,j]-yc[i-1,j],Six[i,j],Siy[i,j],mu,ke,eint)
            a+=va;b+=vb
        end
        _airfoil_block4_store!(left,a,i,j);_airfoil_block4_store!(right,b,i,j)
    end
end

@kernel function _k_lab_roe_j_faces!(left,right,@Const(rho),@Const(ux),@Const(uy),@Const(T),
    @Const(Sjx),@Const(Sjy),@Const(xc),@Const(yc),@Const(nut),
    @Const(gux),@Const(guy),@Const(gvx),@Const(gvy),@Const(gTx),@Const(gTy),
    drot,eint,nu_lam,rho_inf,suth,air_sutherland::Int32,sst_on::Int32,delta,
    NI::Int32,NJ::Int32,NIW::Int32,NIF::Int32,g::Int32)
    i,j=@index(Global,NTuple)
    B=eltype(left)
    @inbounds if i<=NI&&j<=NJ+1
        ia=i+g;ja=j+g;g1=_gas_cs2(B)/eint
        if j==1&&NIW<i<=NIW+NIF
            _airfoil_block4_store!(left,zero(SMatrix{4,4,B,16}),i,j)
            _airfoil_block4_store!(right,_airfoil_wall_pressure_jacobian(ux[ia,ja],uy[ia,ja],Sjx[i,j],Sjy[i,j],eint,B),i,j)
        else
            ql=_airfoil_conserved4(rho[ia,ja-1],ux[ia,ja-1],uy[ia,ja-1],T[ia,ja-1],eint,B)
            qr=_airfoil_conserved4(rho[ia,ja],ux[ia,ja],uy[ia,ja],T[ia,ja],eint,B)
            a,b=_lab_roe_face_jacobians(ql,qr,Sjx[i,j],Sjy[i,j],g1,delta)
            if 2<=j<=NJ&&nu_lam>0
                gl=SVector{6,B}(gux[i,j-1],guy[i,j-1],gvx[i,j-1],gvy[i,j-1],gTx[i,j-1],gTy[i,j-1])
                gr=SVector{6,B}(gux[i,j],guy[i,j],gvx[i,j],gvy[i,j],gTx[i,j],gTy[i,j])
                mu,ke=_airfoil_face_transport(rho[ia,ja-1],rho[ia,ja],T[ia,ja-1],T[ia,ja],nut[ia,ja-1],nut[ia,ja],
                    nu_lam,rho_inf,suth,air_sutherland,sst_on,drot,B)
                va,vb=_airfoil_fullvisc_face_jacobians(ql,qr,gl,gr,xc[i,j]-xc[i,j-1],yc[i,j]-yc[i,j-1],Sjx[i,j],Sjy[i,j],mu,ke,eint)
                a+=va;b+=vb
            end
            _airfoil_block4_store!(left,a,i,j);_airfoil_block4_store!(right,b,i,j)
        end
    end
end

"Assemble the 5-point block matrix with first-order Roe convection (same storage and viscous/boundary assembly as the kinetic build)."
function lab_roe_build!(s::KSol,w,d0;delta=0.1)
    b=s.backend;ni=Int32(s.NI);nj=Int32(s.NJ);g=Int32(s.g);B=eltype(w.diagonal)
    _k_lab_roe_i_faces!(b)(w.face_i_left,w.face_i_right,s.rho,s.ux,s.uy,s.T,s.Six,s.Siy,s.xc,s.yc,s.nut,
        s.gux,s.guy,s.gvx,s.gvy,s.gTx,s.gTy,s.drot,s.eint,s.nu_lam,s.rho_inf,s.suth,s.air_sutherland,Int32(s.sst),
        B(delta),ni,nj,g;ndrange=(s.NI+1,s.NJ))
    _k_lab_roe_j_faces!(b)(w.face_j_left,w.face_j_right,s.rho,s.ux,s.uy,s.T,s.Sjx,s.Sjy,s.xc,s.yc,s.nut,
        s.gux,s.guy,s.gvx,s.gvy,s.gTx,s.gTy,s.drot,s.eint,s.nu_lam,s.rho_inf,s.suth,s.air_sutherland,Int32(s.sst),
        B(delta),ni,nj,Int32(s.NIW),Int32(s.NIF),g;ndrange=(s.NI,s.NJ+1))
    _k_airfoil_kinetic_coeffs!(b)(w.lower_i,w.upper_i,w.lower_j,w.upper_j,w.diagonal,
        w.face_i_left,w.face_i_right,w.face_j_left,w.face_j_right,d0,
        s.rho,s.T,s.nut,s.Six,s.Siy,s.Sjx,s.Sjy,s.vol,
        s.nu_lam,s.rho_inf,s.suth,s.air_sutherland,Int32(s.sst),Int32(1),ni,nj,Int32(s.NIW),Int32(s.NIF),g;ndrange=(s.NI,s.NJ))
    nothing
end
