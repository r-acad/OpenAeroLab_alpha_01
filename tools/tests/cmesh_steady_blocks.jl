# The parts the Newton march shares with nothing else to test them (src/compressible): the steady diagnostics' outer mass
# budget and state preservation (cmesh_steady_diagnostics_ka.jl), the physical-state check, the conservative trial update
# (cmesh_steady_newton_linear_ka.jl) and the face blocks of the kinetic preconditioner matrix
# (cmesh_steady_kinetic_blocks_ka.jl). The march itself: cmesh_steady_newton.jl, cmesh_steady_newton_pair.jl.
#   julia --startup-file=no --project=src tools/tests/cmesh_steady_blocks.jl
using Test, KernelAbstractions, LinearAlgebra, StaticArrays

const LBM_F=Float32
include(joinpath(@__DIR__,"..","..","src","collision","lattice.jl"))
include(joinpath(@__DIR__,"..","..","src","cmesh","cmesh_gen.jl"))
include(joinpath(@__DIR__,"..","..","src","cmesh","cmesh_metrics.jl"))
include(joinpath(@__DIR__,"..","..","src","compressible","cmesh_solver_ka.jl"))
const M=CMeshSolverKA

@testset "oriented outer mass flux budget" begin
    # Inward flux has opposite signs on the i-min and i-max/j-max faces.
    fi=Float32[2 0; 0 0; 4 0]
    fi[:,2]=Float32[-3,0,-5]
    fj=zeros(Float32,2,3);fj[:,3]=Float32[6,-7]
    budget=M._airfoil_outer_mass_fluxes(fi,fj)
    @test budget.net == -1
    @test budget.throughput == 27
    @test budget.incoming == 14
    zero_budget=M._airfoil_outer_mass_fluxes(zero(fi),zero(fj))
    @test zero_budget.net == zero_budget.throughput == zero_budget.incoming == 0
    # Do not lose a small imbalance when cancelling large Float32 fluxes.
    large=Float32[1e8 1; 1e8 0]
    @test M._airfoil_outer_mass_fluxes(large,zeros(Float32,1,2)).net == -1
end

@testset "physical-state reduction" begin
    rho=ones(Float32,2,2);ux=zeros(Float32,2,2)
    uy=zeros(Float32,2,2);T=ones(Float32,2,2)
    @test M._airfoil_physical_state(rho,ux,uy,T)
    rho[1]=1.0f-5
    @test !M._airfoil_physical_state(rho,ux,uy,T)
    rho[1]=1.0f0;ux[2]=NaN32
    @test !M._airfoil_physical_state(rho,ux,uy,T)
    ux[2]=0.0f0;T[3]=Inf32
    @test !M._airfoil_physical_state(rho,ux,uy,T)
end

function small_airfoil(backend,T=Float32)
    xs=[.5*(1-cospi(k/24)) for k in 0:24]
    yt(x)=x==1.0 ? 0.0 : 5*.12*(.2969*sqrt(x)-.126x-.3516x^2+.2843x^3-.1036x^4)
    foil=CMeshGen.AirfoilPts(vcat(reverse(xs),xs[2:end]),
                             vcat(-reverse(yt.(xs)),yt.(xs[2:end])))
    mesh=CMeshGen.generate_cmesh(foil;n_foil=48,n_wake=12,n_normal=20,
        dn1=.003,growth_max=1.8,R_ff=20.0,L_wake=20.0,
        smooth_iters=60,bl_freeze=5)
    met=CMeshMetrics.build_metrics(mesh;scalar_type=T)
    cx,cy,cz,w,_,_=build_d3q39_static(T)
    s=M.build_sol_ka(backend,met;drot=T(2),cxv=cx,cyv=cy,czv=cz,wv=w,scalar_type=T)
    s.wall_flux=true
    M.set_freestream_ka!(s,.2,2.0)
    s.nu_lam=T(1e-4)
    M.set_sst_ka!(s)
    s
end

@testset "conservative trial update of the Newton step" begin
    s=small_airfoil(CPU(),Float64);g=s.g;ir=g+1:g+s.NI;jr=g+1:g+s.NJ;eint=s.eint
    backup=map(copy,(s.rho,s.ux,s.uy,s.T))
    U(r,u,v,t)=(r,r*u,r*v,r*(eint*t+(u*u+v*v)/2))
    old=[U(backup[1][i,j],backup[2][i,j],backup[3][i,j],backup[4][i,j]) for i in ir,j in jr]
    delta=ntuple(k->[1e-3*sin(.3i+.2j+k) for i in 1:s.NI,j in 1:s.NJ],4)
    M.newton_trial!(s,backup,delta,.5)
    new=[U(s.rho[i,j],s.ux[i,j],s.uy[i,j],s.T[i,j]) for i in ir,j in jr]
    @test maximum(abs(new[i,j][k]-(old[i,j][k]-.5*delta[k][i,j])) for i in 1:s.NI,j in 1:s.NJ,k in 1:4)<1e-14
    # the ghosts are left alone, and a cell driven to a negative density is reported as nonphysical
    @test s.rho[1:g,:]==backup[1][1:g,:]&&s.T[:,1:g]==backup[4][:,1:g]
    delta[1][7,5]=10.
    M.newton_trial!(s,backup,delta,1.)
    @test isnan(s.rho[7+g,5+g])&&!M._airfoil_physical_state(s.rho,s.ux,s.uy,s.T)
end

@testset "the dissipation matrix of the Newton preconditioner" begin
    g1=0.4;conserved(r,u,v,p)=SVector(r,r*u,r*v,p/g1+r*(u*u+v*v)/2)
    for (k,(delta,theta)) in enumerate(((0.0,0.3),(0.3,0.3),(0.3,1.9),(0.05,4.0)))
        r,u,v,p=0.7+0.1k,0.3k-0.8,0.5-0.2k,0.6+0.2k;q=conserved(r,u,v,p);nx,ny=cos(theta),sin(theta);c=sqrt(1.4p/r);un=u*nx+v*ny
        values,vectors=eigen(Matrix(CMeshSolverKA._newton_euler_jacobian(q,nx,ny,g1)))
        exact=real(vectors*Diagonal(max.(abs.(real(values)),delta*(abs(un)+c)))/vectors)
        @test isapprox(Matrix(CMeshSolverKA._newton_roe_abs(q,q,nx,ny,g1,delta)),exact;rtol=1e-9)
    end
end

@testset "steady diagnostics close the mass budget and leave the state alone" begin
    s=small_airfoil(CPU())
    for _ in 1:20;M.step_ka!(s,.45f0);M.sst_step_ka!(s);end
    names=(:rho,:ux,:uy,:T,:tk,:tom,:nut,:tnl,:pvort,:exx,:exy,:eyy,:dtf)
    saved=map(name->Array(getproperty(s,name)),names)
    report=M.steady_airfoil_diagnostics_ka(s)
    @test all(isfinite,report.flow_l2) && all(>=(0),report.flow_l2)
    @test isfinite(report.normalized_mass_imbalance)
    @test isfinite(report.mass_outer_net)
    @test report.mass_outer_abs_flux >= abs(report.mass_outer_net)
    @test isfinite(report.mass_outer_net_fraction)
    @test isfinite(report.mass_outer_net_incoming_fraction)
    residual_sum=sum(Float64,Array(s.dc_r))
    inner_sum=sum(Float64,Array(@view s.Fj_r[:,1]))
    @test isapprox(residual_sum,report.mass_outer_net-inner_sum;
                   atol=1e-5*max(1,report.mass_outer_abs_flux))
    @test isfinite(report.turb_k_update_defect) && isfinite(report.turb_omega_update_defect)
    @test report.all_six_equation_residuals_available
    @test all(isfinite,(report.turb_k_equation_l2,report.turb_omega_equation_l2,
                       report.turb_k_equation_linf,report.turb_omega_equation_linf))
    @test M._airfoil_residual(s)===(s.dc_r,s.dc_mx,s.dc_my,s.dc_e)
    for (name,copy) in zip(names,saved)
        @test Array(getproperty(s,name))==copy
    end
end

@testset "two-state kinetic face block directional action" begin
    cx,cy,cz,w,_,_=build_d3q39_static()
    eint=2.0f0;drot=2.0f0
    ql=M._airfoil_conserved4(1.08f0,0.19f0,-0.04f0,1.02f0,eint)
    qr=M._airfoil_conserved4(0.97f0,0.15f0,0.03f0,0.95f0,eint)
    nxr=0.7f0;nyr=-0.4f0
    jl,jr=M._airfoil_kinetic_face_jacobians(ql,qr,nxr,nyr,
        cx,cy,cz,w,drot,eint)
    dl=SVector{4,Float32}(0.15f0,-0.09f0,0.07f0,0.12f0)
    dr=SVector{4,Float32}(-0.08f0,0.04f0,0.11f0,-0.05f0)
    h=0.002f0
    fp=M._airfoil_kinetic_flux2(ql+h*dl,qr+h*dr,nxr,nyr,cx,cy,cz,w,drot,eint)
    fm=M._airfoil_kinetic_flux2(ql-h*dl,qr-h*dr,nxr,nyr,cx,cy,cz,w,drot,eint)
    actual=(fp-fm)/(2h)
    predicted=jl*dl+jr*dr
    @test all(isfinite,predicted)
    @test norm(predicted-actual)/norm(actual)<0.02
    wall=M._airfoil_wall_pressure_jacobian(0.19f0,-0.04f0,nxr,nyr,eint)
    @test wall[1,:]==zeros(Float32,4) && wall[4,:]==zeros(Float32,4)
    @test wall[2,4]==nxr*M.CS2/eint
end

@testset "frozen-gradient full-viscous face block directional action" begin
    eint=2f0
    ql=M._airfoil_conserved4(1.08f0,0.19f0,-0.04f0,1.02f0,eint)
    qr=M._airfoil_conserved4(0.97f0,0.15f0,0.03f0,0.95f0,eint)
    gl=SVector{6,Float32}(0.7f0,-0.5f0,0.4f0,0.6f0,-0.2f0,0.3f0)
    gr=SVector{6,Float32}(0.5f0,-0.3f0,0.2f0,0.4f0,-0.1f0,0.2f0)
    dx=0.018f0;dy=0.009f0;nxr=0.02f0;nyr=0.012f0
    mu=0.004f0;ke=0.006f0
    jl,jr=M._airfoil_fullvisc_face_jacobians(ql,qr,gl,gr,
        dx,dy,nxr,nyr,mu,ke,eint)
    dl=SVector{4,Float32}(0.15f0,-0.09f0,0.07f0,0.12f0)
    dr=SVector{4,Float32}(-0.08f0,0.04f0,0.11f0,-0.05f0)
    function flux(q1,q2)
        _,u1,v1,t1=M._airfoil_primitive4(q1,eint)
        _,u2,v2,t2=M._airfoil_primitive4(q2,eint)
        area=hypot(nxr,nyr)
        fx,fy,fe=M._viscous_face_full(gl...,gr...,
            u1,v1,t1,u2,v2,t2,dx,dy,nxr/area,nyr/area,area,mu,ke)
        SVector{4,Float32}(0f0,-fx,-fy,-fe)
    end
    h=0.001f0
    actual=(flux(ql+h*dl,qr+h*dr)-flux(ql-h*dl,qr-h*dr))/(2h)
    predicted=jl*dl+jr*dr
    @test all(isfinite,predicted)
    @test norm(predicted-actual)/norm(actual)<0.01
end

@testset "assembled kinetic block matrix" begin
    s=small_airfoil(CPU(),Float64);M.applyBC_ka!(s,Int32(2));M._raw_residual_ka!(s,Int32(2),Int32(1))
    w=M.build_airfoil_kinetic_block_workspace(s;fullvisc_block=true,block_scalar_type=Float64)
    d0=fill(.7,s.NI,s.NJ);before=map(copy,M._airfoil_residual(s))
    M._airfoil_kinetic_build!(s,w,d0)
    @test all(all(isfinite,getproperty(w,k)) for k in (:face_i_left,:face_i_right,:face_j_left,:face_j_right,:lower_i,:upper_i,:lower_j,:upper_j,:diagonal))
    @test all(before.==M._airfoil_residual(s))
    # the pseudo-time term is on the diagonal only
    diagonal=copy(w.diagonal);lower=copy(w.lower_j)
    M._airfoil_kinetic_build!(s,w,d0.+1.)
    @test w.lower_j==lower
    @test all(isapprox(M._airfoil_block4(w.diagonal,i,j),M._airfoil_block4(diagonal,i,j)+I;rtol=1e-12) for i in 1:s.NI,j in 1:s.NJ)
    # on the wall the j face is the analytic pressure traction, with no coupling to the ghost
    i=s.NIW+div(s.NIF,2);g=s.g
    @test M._airfoil_block4(w.face_j_right,i,1)==
        M._airfoil_wall_pressure_jacobian(s.ux[i+g,g+1],s.uy[i+g,g+1],s.Sjx[i,1],s.Sjy[i,1],s.eint,Float64)
    @test iszero(M._airfoil_block4(w.face_j_left,i,1))
    @test_throws ArgumentError M.build_airfoil_kinetic_block_workspace(s;block_scalar_type=Float16)
end

if get(ENV,"OPENLUDWIG_TEST_CUDA", "0")=="1"
    using CUDA
    @test CUDA.functional()
    @testset "physical-state reduction CUDA" begin
        good=CUDA.fill(1.0f0,4,4)
        zero_velocity=CUDA.zeros(Float32,4,4)
        bad=CUDA.fill(NaN32,4,4)
        @test M._airfoil_physical_state(good,zero_velocity,zero_velocity,good)
        @test !M._airfoil_physical_state(good,bad,zero_velocity,good)
    end
end
