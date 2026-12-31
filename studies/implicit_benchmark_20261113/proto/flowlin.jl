# Prototype (private): assembled block operator utilities for the steady airfoil flow.
# Included into module CMeshSolverKA. The 5-point 4x4 block matrix is the one the public
# kinetic block workspace already assembles: A = V/dtau + dR/dU (compact model), A*delta = R, U <- U - delta.
using SparseArrays

# Local pseudo-time diagonal V/dtau.
#   mode 0: (lam_i + lam_j)/CFL, the usual two-direction explicit-stability scale (set by the SHORT cell side);
#   mode 1: 2*min(lam_i, lam_j)/CFL, the LONG cell side: identical in isotropic cells, aspect-ratio times larger
#           steps in stretched boundary-layer cells. Admissible because both directions are implicit.
const LAB_D0_MODE=Ref(0)
@kernel function _k_lab_d0!(d0,@Const(ux),@Const(uy),@Const(T),@Const(Six),@Const(Siy),
    @Const(Sjx),@Const(Sjy),cfl,mode::Int32,NI::Int32,NJ::Int32,g::Int32)
    i,j=@index(Global,NTuple)
    @inbounds if i<=NI&&j<=NJ
        ia=i+g;ja=j+g;u=ux[ia,ja];v=uy[ia,ja]
        c=3*sqrt(max(T[ia,ja],oftype(u,1e-3)))
        siw=hypot(Six[i,j],Siy[i,j]);sie=hypot(Six[i+1,j],Siy[i+1,j])
        sjs=hypot(Sjx[i,j],Sjy[i,j]);sjn=hypot(Sjx[i,j+1],Sjy[i,j+1])
        li=(abs(u*Six[i,j]+v*Siy[i,j])+abs(u*Six[i+1,j]+v*Siy[i+1,j])+c*(siw+sie))/2
        lj=(abs(u*Sjx[i,j]+v*Sjy[i,j])+abs(u*Sjx[i,j+1]+v*Sjy[i,j+1])+c*(sjs+sjn))/2
        d0[i,j]=(mode==Int32(1) ? 2*min(li,lj) : li+lj)/cfl
    end
end
function lab_d0!(d0,s::KSol,cfl)
    _k_lab_d0!(s.backend)(d0,s.ux,s.uy,s.T,s.Six,s.Siy,s.Sjx,s.Sjy,eltype(d0)(cfl),Int32(LAB_D0_MODE[]),
        Int32(s.NI),Int32(s.NJ),Int32(s.g);ndrange=(s.NI,s.NJ))
    d0
end

# y = A x on the 5-point block stencil, including the wake-cut coupling at j = 1.
@kernel function _k_lab_matvec!(y1,y2,y3,y4,@Const(x1),@Const(x2),@Const(x3),@Const(x4),
    @Const(li),@Const(ui),@Const(lj),@Const(dg),@Const(uj),
    NI::Int32,NJ::Int32,NIW::Int32,NIF::Int32)
    i,j=@index(Global,NTuple)
    @inbounds if i<=NI&&j<=NJ
        B=eltype(dg);x=(x1,x2,x3,x4)
        acc=_airfoil_block4(dg,i,j)*_airfoil_vec4(x,i,j,B)
        if i>1;acc+=_airfoil_block4(li,i,j)*_airfoil_vec4(x,i-Int32(1),j,B);end
        if i<NI;acc+=_airfoil_block4(ui,i,j)*_airfoil_vec4(x,i+Int32(1),j,B);end
        if j>1
            acc+=_airfoil_block4(lj,i,j)*_airfoil_vec4(x,i,j-Int32(1),B)
        elseif i<=NIW||i>NIW+NIF
            acc+=_airfoil_block4(lj,i,j)*_airfoil_vec4(x,NI+Int32(1)-i,Int32(1),B)
        end
        if j<NJ;acc+=_airfoil_block4(uj,i,j)*_airfoil_vec4(x,i,j+Int32(1),B);end
        y1[i,j]=acc[1];y2[i,j]=acc[2];y3[i,j]=acc[3];y4[i,j]=acc[4]
    end
end
function lab_matvec!(y,x,s::KSol,kw)
    _k_lab_matvec!(s.backend)(y...,x...,kw.lower_i,kw.upper_i,kw.lower_j,kw.diagonal,kw.upper_j,
        Int32(s.NI),Int32(s.NJ),Int32(s.NIW),Int32(s.NIF);ndrange=(s.NI,s.NJ))
    y
end

# Host sparse copy of the block matrix (diagnostic exact solves; CPU arrays only).
function lab_sparse(kw,NI::Int,NJ::Int,NIW::Int,NIF::Int)
    n=4*NI*NJ;idx(i,j,c)=((j-1)*NI+(i-1))*4+c
    I=Int[];J=Int[];V=Float64[];cap=20*n÷4*4;sizehint!(I,cap);sizehint!(J,cap);sizehint!(V,cap)
    add!(blk,i,j,i2,j2)=for c2 in 1:4,c1 in 1:4
        push!(I,idx(i,j,c1));push!(J,idx(i2,j2,c2));push!(V,blk[c1,c2,i,j])
    end
    for j in 1:NJ,i in 1:NI
        add!(kw.diagonal,i,j,i,j)
        i>1&&add!(kw.lower_i,i,j,i-1,j)
        i<NI&&add!(kw.upper_i,i,j,i+1,j)
        if j>1
            add!(kw.lower_j,i,j,i,j-1)
        elseif i<=NIW||i>NIW+NIF
            add!(kw.lower_j,i,j,NI+1-i,1)
        end
        j<NJ&&add!(kw.upper_j,i,j,i,j+1)
    end
    sparse(I,J,V,n,n)
end
lab_pack(x)=vec(permutedims(cat(x...;dims=3),(3,1,2)))
function lab_unpack!(x,v,NI,NJ)
    a=reshape(v,4,NI,NJ)
    for c in 1:4;x[c].=@view a[c,:,:];end
    x
end

# Conservative trial U = U0 - alpha*delta (primitive arrays written; ghosts untouched).
function lab_trial!(s::KSol,backup,delta,alpha)
    _k_implicit_line_trial!(s.backend)(s.rho,s.ux,s.uy,s.T,backup...,delta...,
        s.eint,eltype(s.rho)(alpha),Int32(s.NI),Int32(s.NJ),Int32(s.g);ndrange=(s.NI,s.NJ))
end

# Largest alpha <= 1 keeping the density and total-energy change below `fraction` in every cell.
function lab_physical_alpha(s::KSol,backup,delta,fraction)
    g=s.g;ir=g+1:g+s.NI;jr=g+1:g+s.NJ;eint=s.eint;f=eltype(s.rho)(fraction)
    mapreduce((r,u,v,t,dr,de)->min(one(r),f*r/max(abs(dr),oftype(r,1e-30)),
            f*r*(eint*t+(u*u+v*v)/2)/max(abs(de),oftype(r,1e-30))),
        min,view(backup[1],ir,jr),view(backup[2],ir,jr),view(backup[3],ir,jr),
        view(backup[4],ir,jr),delta[1],delta[4])
end

# Scaled steady residual RMS per equation (same scaling as the public diagnostics).
function lab_flow_l2(s::KSol)
    r=max(Float64(s.rho_inf),1e-12);u=max(hypot(Float64(s.uxi),Float64(s.uyi)),1e-3)
    e=max(Float64(s.eint*s.T_inf),u*u);scales=(r,r*u,r*u,r*e);n=length(s.vol)
    raw=(s.dc_r,s.dc_mx,s.dc_my,s.dc_e)
    ntuple(k->sqrt(mapreduce((a,v)->abs2(Float64(a)/v),+,raw[k],s.vol)/n)/scales[k],4)
end
